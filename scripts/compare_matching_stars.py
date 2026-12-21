#!/usr/bin/env python3
"""Fixed-mass propagation of two smooth joins through native stellar solvers.

Each solver gets the same P,epsilon knots, a common finite pressure cutoff,
and independently solves for the target mass. These are sensitivities of the
tabulated, truncated models. There is no zero-pressure exterior completion.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from benchmark_causal_moment import ROOT, CATALOG_SHA, digest, dump, require, sources

sys.path.insert(0, str(ROOT / "python_frontend"))
from compose_eos import EOSData, match_crust_core, normalize_compose, read_compose, write_compose
from compose_eos.native import ensure_native, executable, run_native

# These are public catalog entries with one retained label per side in the
# frozen restricted replay. Fix its indices before either stellar calculation.
REPLAY = ROOT / "data/causal_moment_20261212/restricted/replay.json"
PAIRS = (
    ("public_original:GPPVA_FSU2:crust", "public_original:GM_GM1:core"),
    ("native_reconstructed:SPG_M1:crust", "native_reconstructed:RG_SLY4:core"),
    ("public_original:GPPVA_FSU2:crust", "native_reconstructed:GPPVA_FSU2:core"),
)
METHODS = ("causal_moment", "capped_moment")
TARGET = 1.4
TOV_SOURCE = ROOT / "fortran_eos/src/compose_eos_tov.f90"
SI_SOURCE = ROOT / "oscillation_source/support/src/ns_physical_constants.f90"
G, C, GM_SUN = 6.67430e-11, 299792458., 1.3271244e20
MASS_KG = TARGET * GM_SUN / G
PA = 1.602176634e32
KAPPA_SI = G * PA * 1.e6 / C**4
SUN_KM = GM_SUN / C**2 / 1000
KAPPA_NATIVE, SUN_NATIVE_KM = 1.3243117038949245e-6, 1.47662504
# Only the layered branch uses the legacy conversion. At fixed numerical P
# and epsilon in MeV/fm^3, changing their geometric conversion kappa leaves
# m/r and y invariant while r and m_geom scale as kappa**(-1/2). Request
# the corresponding native mass BEFORE shooting. Preserve the unmodified
# Love receipt and transform its radius exactly once. Cowling uses SI.
LENGTH_RATIO = math.sqrt(KAPPA_NATIVE / KAPPA_SI)
NATIVE_TARGET = TARGET * SUN_KM / (SUN_NATIVE_KM * LENGTH_RATIO)
OBS = ("R_km", "Lambda", "k2", "cowling_R_km", "f_hz")
TRIALS = (("n40", 40, False, False), ("n80", 80, False, False),
          ("n160", 160, False, False), ("tight", 160, True, False),
          ("raised_cutoff", 160, True, True))


def sign_check(path):
    """Check each shot separately. Their independent normalizations differ."""
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    require(len(rows) >= 2, "missing shot profile")
    for column in ("w_over_r3", "v_over_r2"):
        values = np.asarray([float(row[column]) for row in rows])
        require(np.all(np.isfinite(values)) and np.all(values != 0)
                and np.all(np.signbit(values) == np.signbit(values[0])),
                "Cowling mode is not nodeless on the stored profile")
    return len(rows)


def cowling(solver, folder, table, first_core, pc, pcut, tight):
    """Use nmode=1 to avoid imposing an independent p1 bracket on the f mode."""
    tol, step, r0 = (1.e-10, .025, 5.) if tight else (1.e-8, .05, 10.)
    nml = folder / "input.nml"
    # The native match index is one-based. At constant n_bridge this knot
    # remains the same original core row under a shift of the low-density cut.
    nml.write_text(f"""&precision
 table_path='{table.name}'
 task='spectrum' method='dopri' shooting='matched' nmode=1
 match_index={first_core+1} alpha=0.0
 pc_pa={pc*PA:.17e} p_cut_pa={pcut:.17e}
 target_mass_kg={MASS_KG:.17e} mass_rtol=1.0e-10
 pc_lo_pa={0.8*pc*PA:.17e} pc_hi_pa={1.2*pc*PA:.17e}
 r0_m={r0} r_limit_m=1.0e6
 rtol={tol} mode_rtol={tol} step_cap={step}
 frequency_lo=1000.0,6500.0 frequency_hi=4000.0,8000.0
 root_atol_hz=1.0e-8 residual_tol=1.0e-6
/
""")
    run = subprocess.run([solver, nml.name, "shot"], cwd=folder, text=True, capture_output=True,
                         timeout=180)
    require(run.returncode == 0, ("cell_solve", run.returncode, run.stdout[-280:], run.stderr[-160:]))
    v = json.loads((folder / "shot.json").read_bytes())
    require(v["status"] == "ok" and v["task"] == "spectrum" and v["alpha"] == 0
            and v["match_index"] == first_core+1 and v["shooting"] == "matched"
            and abs(v["mass_kg"]/MASS_KG-1) <= 1.e-10 and v["radius_m"] > 0
            and abs(v["p_cut_pa"]/pcut-1) < 1.e-12 and abs(v["surface_pressure_rel_error"]) < 1.e-9
            and 1000 < v["f_hz"] < 4000 and abs(v["f_residual"]) <= 1.e-6
            and abs(v["f_surface_residual"]) < 1.e-6 and 0 <= v["f_bracket_hz"] < 1.e-6
            and abs(v["f_match_radius_mismatch_m"]/v["radius_m"]) < 1.e-5
            and abs(v["f_match_mass_mismatch_kg"]/MASS_KG) < 1.e-5,
            "Cowling shooting or mass closure failed")
    v["nodeless_samples"] = [sign_check(folder/f"shot_mode1_{side}.csv")
                              for side in ("inner", "outer")]
    return {k: x for k, x in v.items() if not k.startswith("p1_")}


def cutoff_view(table, offset):
    if not offset:
        return table
    require(table.nT == table.nYq == 1 and not table.composition_available,
            "expected a thermodynamic single-slice table")
    shortened = table.copy()
    for key, field in vars(table).items():
        if isinstance(field, np.ndarray) and field.ndim and field.shape[-1] == table.n:
            setattr(shortened, key, field[..., offset:].copy())
    shortened.inb_start = 1
    return shortened


def measure(solver, table, core_start, tight, raised):
    offset = int(np.searchsorted(table.nb, 1.5*table.nb[0])) if raised else 0
    eos = cutoff_view(table, offset)
    first_core = core_start-offset
    require(1 < first_core < eos.n-2 and np.all(np.diff(eos.p) > 0), "invalid retained table")
    with tempfile.TemporaryDirectory() as td:
        folder = Path(td)
        path = folder / "compose"
        write_compose(path, eos)
        readback = read_compose(path)
        for key in ("nb", "p", "eps", "Iphase"):
            require(np.array_equal(getattr(readback, key), getattr(eos, key)), ("round trip", key))
        step = .005 if tight else .01
        love = run_native("tov-love", "layered-target", path, NATIVE_TARGET, 5., 300., step)
        pc = love["central_pressure_MeV_fm3"]
        radius = love["R_km"] * LENGTH_RATIO
        mass = love["M_msun"] * SUN_NATIVE_KM * LENGTH_RATIO / SUN_KM
        require(love["converged"] and love["transition_count"] == 0
                and abs(love["M_msun"]-NATIVE_TARGET) <= 1.e-8
                and abs(mass-TARGET) <= LENGTH_RATIO*SUN_NATIVE_KM/SUN_KM*1.01e-8
                and math.isclose(mass*SUN_KM/radius, love["compactness"], rel_tol=1.e-12)
                and eos.p[first_core] < .8*pc < 1.2*pc < eos.p[-1]
                and abs(love["surface_pressure_MeV_fm3"]/eos.p[0]-1) < 1.e-12
                and 0 < love["compactness"] < .5 and love["k2"] > 0
                and math.isclose(love["Lambda"], 2*love["k2"]/3/love["compactness"]**5,
                                 rel_tol=1.e-10), "finite-cutoff TOV/Love closure")
        data = normalize_compose(path, folder/"table.csv")
        with data.open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        for column, expected in (("pressure_pa", eos.p*PA), ("energy_j_m3", eos.eps*PA)):
            require(np.allclose([float(r[column]) for r in rows], expected, rtol=1.e-12, atol=0),
                    ("normalized table mismatch", column))
        shot = cowling(solver, folder, data, first_core, pc, float(rows[0]["pressure_pa"]), tight)
        require(shot["admitted_eos_intervals"] == eos.n-1, "Cowling interval coverage")
        return dict(R_km=radius, M_msun=mass, Lambda=love["Lambda"], k2=love["k2"],
                    cowling_R_km=shot["radius_m"]/1000, f_hz=shot["f_hz"],
                    surface_offset=offset, n_cut_fm3=float(eos.nb[0]), max_dlogp=step,
                    normalized_sha256=digest(data), love=love, cowling=shot)


def calculate(pair, fixture, inputs, solver, trials, results):
    crust, core = (inputs[k] for k in pair)
    i, j = fixture["i1"], fixture["i2"]
    require(len(set(crust.Iphase[:i+1])) == len(set(core.Iphase[j:])) == 1,
            "inherited phase boundary")
    profiles = {}
    for label, count, tight, raised in trials:
        rows = results[label] = {}
        for method in METHODS:
            matched, info = match_crust_core(
                crust, core, method=method, density_window_fm3=(.04, .12), n_bridge=count,
                drop_composition=True, require_causal_cells=True)
            require(not info["diagnostic_only"] and (info["i1"], info["i2"]) == (i, j),
                    ("diagnostic table or changed endpoints", method, label, info["i1"], info["i2"]))
            profile = info["native_report"]["moment_profile"]
            require(profiles.setdefault(method, profile) == profile, "profile changed across resolutions")
            rows[method] = measure(solver, matched, i+count+1, tight, raised)
            rows[method]["profile"] = profile
            rows[method]["n_bridge"] = count
            rows[method]["joins_fm3"] = [info["n1"], info["n2"]]
        a, b = (rows[m] for m in METHODS)
        require(a["joins_fm3"] == b["joins_fm3"] and a["n_cut_fm3"] == b["n_cut_fm3"]
                and a["love"]["surface_pressure_MeV_fm3"] == b["love"]["surface_pressure_MeV_fm3"],
                "unpaired endpoint or cutoff")
        rows["delta"] = {key: b[key]-a[key] for key in OBS}
    if len(trials) > 1:
        def shift(before, after):
            return {k: results[after]["delta"][k]-results[before]["delta"][k] for k in OBS}
        results["delta_changes"] = dict(
            bridge_40_to_80=shift("n40", "n80"), bridge_80_to_160=shift("n80", "n160"),
            integrator=shift("n160", "tight"), surface=shift("tight", "raised_cutoff"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--quick", action="store_true", help="one pair at 40 points only")
    args = parser.parse_args()
    # Fail closed if either kernel changes its convention.
    require("mevfm3_to_km2 = 1.3243117038949245e-6_wp" in TOV_SOURCE.read_text()
            and "msun_geom_km = 1.47662504_wp" in TOV_SOURCE.read_text()
            and all(s in SI_SOURCE.read_text() for s in ("c_si = 299792458.0_wp",
                "g_si = 6.67430e-11_wp", "gm_sun_nominal = 1.3271244e20_wp")), "unit drift")
    args.output.mkdir(parents=True, exist_ok=False)
    groups, identities = sources()
    replay = json.loads(REPLAY.read_bytes())
    frozen = {(row["crust"], row["core"]): row for row in replay["cases"]}
    inputs = {s.name: EOSData.from_internal_directory(s.path, source_dir=str(s.path))
              for group in groups.values() for s in group}
    solver = (ensure_native("solver") / "cell_solve").resolve()
    records = []
    for pair in PAIRS[:1] if args.quick else PAIRS:
        fixture = frozen[pair]
        item = dict(crust=pair[0], core=pair[1], i1=fixture["i1"], i2=fixture["i2"],
                    inputs=[identities[k] for k in pair], trials={})
        records.append(item)
        try:
            calculate(pair, fixture, inputs, solver, TRIALS[:1] if args.quick else TRIALS, item["trials"])
        except (RuntimeError, ValueError, subprocess.TimeoutExpired) as exc:
            item["error"] = str(exc)
            print(pair, item["error"], flush=True)
        else:
            print(pair, item["trials"]["n40" if args.quick else "tight"]["delta"], flush=True)
    require(sources()[1] == identities, "input drift")
    dump(args.output/"stars.json", dict(
        scope="Finite pressure cutoff. Sensitivity only. No outer completion or vacuum correction.",
        target_Msun=TARGET, target_kg=MASS_KG, quick=args.quick,
        conventions=dict(G_SI=G, c_SI=C, nominal_GM_sun_SI=GM_SUN, Pa_per_MeV_fm3=PA,
                         kappa_SI_km=KAPPA_SI, kappa_native_km=KAPPA_NATIVE,
                         solar_length_km=SUN_KM, native_solar_length_km=SUN_NATIVE_KM,
                         native_mass_request=NATIVE_TARGET, radius_scale=LENGTH_RATIO,
                         love_receipt="raw native units, only top-level R_km and M_msun rescaled",
                         tov_source_sha256=digest(TOV_SOURCE), si_source_sha256=digest(SI_SOURCE)),
        difference="capped_moment minus causal_moment at fixed joins and mass",
        love="native layered-target, log-linear energy versus pressure, first ascending crossing",
        cowling="native cell_solve, PCHIP of epsilon-P in log P, l=2 matched nodeless root",
        catalog_sha256=CATALOG_SHA, replay_sha256=digest(REPLAY), script_sha256=digest(Path(__file__)),
        eos_sha256=digest(executable()), solver_sha256=digest(solver), records=records))
    if any("error" in r for r in records):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
