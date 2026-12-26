"""Local npe-muon GR poles on the fixed RKTE13 entropy profile."""
import argparse
import math
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, write_json
from compose_modes import same_star as ss
from compose_modes.cowling_cli import _runtime
from compose_modes.npemu import prepare_reactive_npemu
from validation.reference import radiative_reactions as gr

_WINDOWS = {"g2": (39.9, 1.), "g1": (64.65, 1.)}
_FRACTIONS = (0., .5, 1.)


def _level(bg, gap, profile, meta, j):
    # Preserve the physical energy spline breaks. Pairs of auxiliary
    # samples used for the Cowling interpolator are not new phase joins.
    eos = ss._SFHo(bg, gap, meta["star"])
    eos.kind = "sfho_npemu"
    eos.identity = ss.digest(dict(thermodynamics=eos.identity, kind=eos.kind, gap=gap))
    eos.breaks = tuple(float(h) for h in bg.eos.knots if h < bg.h_c)
    star = ss.solve_background(eos, central_h=bg.h_c, rtol=1e-10/(j+1),
                               max_step_h=.003/(j+1), r0_km=.001/(j+1))
    ss._require(abs(star.mass_geom_km/bg.mass_geom_km-1) < 2e-7 and
                abs(star.radius_km/bg.radius_km-1) < 2e-7, "inconsistent TOV solutions")
    controls = dict(ss._CONTROLS[j], chart="V")
    gl = gr._ReactiveDisk(star, profile, controls)
    branches = {}
    for label, window in _WINDOWS.items():
        rows = []
        for f in _FRACTIONS:
            row = gl.sample(f, label, window=window)
            print(j, label, f, row["frequency_hz"], row["omega_imag_rad_s"],
                  row["stage_bound"], row["moment_spread_hz"], flush=True)
            rows.append(dict(fraction=f, **row))
        branches[label] = rows
    return dict(controls=controls, gr_mass_km=star.mass_geom_km, gr_radius_km=star.radius_km,
                gr_identity=star.identity, branches=branches), star


def _frozen(bg, gap, star):
    ref = ss.identify_stratified(bg, [32., 76.], inverse_gap=gap, step_hz=1.,
                                 keep_profiles=True, base_intervals=4096)
    ss._require(ref["status"]=="SIGNED_WINDOW_CHECKED", "unresolved Cowling seeds")
    modes = {m["label"]: m for m in ref["modes"]}
    ss._require(modes.keys()==_WINDOWS.keys(), "unexpected Cowling seed set")
    profiles = {k: m.pop("profile") for k,m in modes.items()}
    disk = ss._Disk(star, "frozen_composition", **dict(ss._CONTROLS[2], chart="V"))
    poles = {k: disk.locate(*spec, profiles) for k,spec in _WINDOWS.items()}
    return dict(cowling=modes, poles=poles)


def _prepare(points):
    bg, profile, meta = prepare_reactive_npemu(.55, response_points=points)
    gap = [[h, d1+d2] for h,d1,d2,_,_ in profile]
    return bg, gap, profile, meta


def assess(levels, reference, label):
    """Evaluate each local branch and the held-out response refinement."""
    check = ss._require
    check(len(levels)==4, "need three integrations and the refined response")
    anchor = reference["poles"][label]
    ov = anchor["kinetic_overlap"]
    check(anchor["count"]==1 and anchor["outgoing_mismatch"]<2e-6 and
          anchor["svd_relative"]<1e-7 and set(ov)==set(_WINDOWS)
          and .99<ov[label]<=1+1e-13 and all(0<=v<.2 for k,v in ov.items() if k!=label),
          "ambiguous frozen pole")
    frequencies, imaginary, errors = [], [], []
    for j,level in enumerate(levels):
        check(level["controls"]==dict(ss._CONTROLS[min(j,2)],chart="V"),
              "wrong integration controls")
        branch = level["branches"][label]
        check(tuple(r["fraction"] for r in branch)==_FRACTIONS, "incomplete continuation")
        for r in branch:
            check((r["disk_center_hz"],r["radius_hz"])==_WINDOWS[label] and r["count"]==1
                  and 0<=r["stage_bound"]<1 and 0<=r["outgoing_mismatch"]<2e-6
                  and 0<=r["svd_relative"]<1e-7 and 0<=r["moment_rank_ratio"]<=1e-4,
                  "failed pole diagnostic")
            errors.extend(r[k] for k in ("moment_spread_hz","correction_hz","roundoff_indicator_hz"))
        zero, half, full = branch
        z,h,y = (r["omega_imag_rad_s"] for r in branch)
        check(y<h<0 and abs(z)<.001*abs(y) and abs(2*h-z-y)<.001*abs(y),
              "unresolved zero floor or rate dependence")
        check(abs(zero["frequency_hz"]-anchor["frequency_hz"])<.001
              and max(abs(r["frequency_hz"]-zero["frequency_hz"]) for r in branch)<.01,
              "local frozen frequency disagreement")
        frequencies.append(full["frequency_hz"])
        imaginary.append(y)
    check(np.isfinite(frequencies+imaginary+errors).all() and min(errors)>=0,
          "invalid frequency or sensitivity")
    sf = max(frequencies)-min(frequencies)+sum(errors)
    si = max(imaginary)-min(imaginary)+math.tau*sum(errors)
    check(sf<.001 and si<.001*abs(imaginary[-1]),"sensitivity target exceeded")
    return dict(real_hz=frequencies[-1], imag_rad_s=imaginary[-1],
                amplitude_time_s=-1/imaginary[-1], sensitivity_hz=sf,
                imag_sensitivity_rad_s=si, frozen_gr_damping="UNRESOLVED",
                frozen_overlap=ov[label])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    target = parser.parse_args().output
    if target.is_symlink() or target.exists():
        parser.error("choose a fresh path")
    runtime = _runtime()
    hashes = {Path(p).name:digest(p) for p in (__file__,gr.__file__)}
    result = dict(schema="ns_cowling.npemu_gr.v1",seed=None,status="UNRESOLVED",
                  reason=None,levels=[],modes={},ell=2,m=0,sources_sha256=runtime["sources_sha256"],
                  scripts=hashes,python=runtime["python"],completeness="NOT_CERTIFIED")
    try:
        bg, gap, profile, meta = _prepare(257)
        result["model"] = meta
        for j in range(3):
            data, star = _level(bg,gap,profile,meta,j)
            result["levels"].append(data)
        baseline = result["frozen"] = _frozen(bg,gap,star)
        bg, gap, profile, held = _prepare(513)
        result["refined_model"] = held
        ss._require(held["star"]["inputs_sha256"]==meta["star"]["inputs_sha256"]
                    and held["profile_sha256"]!=meta["profile_sha256"]
                    and held["star"]["response_points"]==513
                    and meta["star"]["response_points"]==257, "incorrect refinement")
        data, _ = _level(bg,gap,profile,held,2)
        result["levels"].append(data)
        result["modes"] = {k:assess(result["levels"],baseline,k) for k in _WINDOWS}
        result["status"] = "LOCAL_NPEMU_POLES_CHECKED"
    except (RuntimeError, ArithmeticError, ValueError, np.linalg.LinAlgError) as exc:
        result["reason"] = str(exc)
    if runtime!=_runtime() or any(digest(Path(__file__).with_name(k))!=v for k,v in hashes.items()):
        raise RuntimeError("sources changed during calculation")
    write_json(target,result)
    print(result["status"],result["reason"],result["modes"])
    return int(result["status"]=="UNRESOLVED")


if __name__=="__main__":
    raise SystemExit(main())
