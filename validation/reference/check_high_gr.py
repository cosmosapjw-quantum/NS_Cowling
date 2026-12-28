"""Identify the signed g4 and g5 branches and replay the archived pair in GR."""
import argparse
import math
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, digest_obj, read_json
from compose_modes import same_star as ss
from validation.reference import check_joined_gr as gr, check_modal_kernel as study
from validation.reference.kernel_experiment import DOC, bumps, load_star, require

BASE = DOC/"mode_kernel_20261228"
PRIOR = DOC/"joined_gr_20261227.json"
CASES = (("ref", 2), ("fine", 1), ("fine", 2), ("finer", 2))
HIGH = {"g4": (40.7, .7), "g5": (33.4, .7)}
WINDOWS = {**gr.WINDOWS, **HIGH}
LABELS = tuple(f"g{i}" for i in range(1, 6))


def identity():
    model = study.identity()
    parent = read_json(BASE/"experiment.json")
    prior = read_json(PRIOR)
    files = [Path(__file__), Path(gr.__file__), Path(gr.gr.__file__), PRIOR, BASE/"audit.json"]
    sources = {p.name: digest(p) for p in files}
    hashes = read_json(BASE/"audit.json")["files"]
    require(all(digest(BASE/name) == hashes[name]
                for name in ("experiment.json", "holdout.json", "gr.json"))
            and parent["status"] == "LOCAL_COWLING_COMPARISON"
            and all(parent[k] == v for k, v in model.items())
            and prior["status"] == "LOCAL_JOINED_POLES_CHECKED"
            and all(sources[k] == v for k, v in prior["scripts"].items())
            and prior["sources_sha256"] == model["runtime"]["sources_sha256"],
            "different material, solver or experiment")
    return dict(files=sources, parents=hashes, **model)


def background(index):
    key, j = CASES[index]
    bg, table, meta, ref = load_star(key)
    level = read_json(PRIOR)["levels"][index]
    gap = [[h, a+b] for h, a, b, _, _ in table]
    eos = ss._SFHo(bg, gap, dict(meta["star"], response_sha256=ss.digest(gap)))
    eos.kind = "sfho_joined"
    eos.identity = ss.digest(dict(thermodynamics=eos.identity, kind=eos.kind, gap=gap))
    eos.breaks = tuple(float(h) for h in bg.eos.knots if h < bg.h_c)
    star = ss.solve_background(eos, central_h=bg.h_c, rtol=1e-10/(j+1),
                               max_step_h=.003/(j+1), r0_km=.001/(j+1))
    controls = dict(ss._CONTROLS[j], chart="V")
    require(star.identity == level["gr_identity"] and controls == level["controls"]
            and meta["profile_sha256"] == level["profile_sha256"]
            and ref["matrix_sha256"] == level["matrix_sha256"]
            and abs(star.mass_geom_km/bg.mass_geom_km-1) < 2e-7
            and abs(star.radius_km/bg.radius_km-1) < 2e-7, "background drift")
    return bg, np.asarray(table), np.r_[0., meta["density_grid_fm3"]], star, controls


def check_pole(r, label):
    require((r["disk_center_hz"], r["radius_hz"]) == WINDOWS[label]
            and abs(complex(r["frequency_hz"]-r["disk_center_hz"],
                            r["omega_imag_rad_s"]/math.tau)) < r["radius_hz"]
            and r["count"] == 1 and 0 <= r["outgoing_mismatch"] < 2e-6
            and 0 <= r["svd_relative"] < 1e-7 and 0 <= r["moment_rank_ratio"] < 1e-4
            and all(0 <= r[k] < 1e-4 for k in
                    ("moment_spread_hz", "correction_hz", "roundoff_indicator_hz")),
            f"unresolved local pole {label}")


def sample(disk, label, fraction):
    row = disk.sample(fraction, label, window=WINDOWS[label])
    check_pole(row, label)
    require(0 <= row["stage_bound"] < 1 and (fraction == 0 or row["omega_imag_rad_s"] < 0),
            "implicit stage or sign")
    return dict(fraction=fraction, **row)


def identify(bg, table, star, controls, index):
    gap = [[h, a+b] for h, a, b, _, _ in table.tolist()]
    survey = ss.identify_stratified(bg, [30., 44.], inverse_gap=gap, step_hz=.5,
                                    keep_profiles=True, base_intervals=2048)
    require(survey["status"] == "SIGNED_WINDOW_CHECKED"
            and [m["signed_order"] for m in survey["modes"]] == [-5, -4], "mode orders")
    profiles = {m["label"]: m.pop("profile") for m in survey["modes"]}
    modes = {m["label"]: m for m in survey["modes"]}
    if index:
        anchor = read_json(BASE/"holdout.json")["levels"][2 if index == 3 else 0]
        require(all(modes[k] == anchor["modes"][k]["frozen"] for k in HIGH), "seed drift")
    disk = ss._Disk(star, "frozen_composition", **controls)
    for label in HIGH:
        r = disk.locate(*HIGH[label], profiles)
        check_pole(r, label)
        ov = r["kinetic_overlap"]
        require(ov.keys() == HIGH.keys() and .99 < ov[label] <= 1+1e-13
                and all(0 <= v < .2 for k, v in ov.items() if k != label), "ambiguous overlap")
        modes[label] = dict(seed=modes[label], frozen=r)
    return modes


def scaled(table, multiplier):
    require(multiplier.shape == (len(table),) and np.all(multiplier > 0)
            and np.isfinite(multiplier).all(), "invalid multiplier")
    out = table.copy()
    out[:, 3:] *= multiplier[:, None]
    return out.tolist()


def level(index):
    bg, table, n, star, controls = background(index)
    modes = identify(bg, table, star, controls, index)
    dx = bumps(n)@np.asarray(read_json(BASE/"experiment.json")["coefficients"])
    hashes = {}
    for name, sign in (("baseline", 0), ("minus", -1), ("plus", 1)):
        profile = scaled(table, 1+sign*dx)
        hashes[name] = digest_obj(profile)
        disk = gr.JoinedDisk(star, profile, controls)
        for label in HIGH:
            fractions = (0., .5, 1.) if not sign else (.5, 1.)
            rows = [sample(disk, label, a) for a in fractions]
            modes[label][name] = rows
            print(index, name, label, rows[-1]["frequency_hz"], rows[-1]["omega_imag_rad_s"],
                  flush=True)
    return dict(index=index, controls=controls, gr_identity=star.identity,
                profile_hashes=hashes, modes=modes)


def generate():
    before = identity()
    levels = [level(i) for i in range(len(CASES))]
    require(before == identity(), "source drift")
    return dict(schema="ns_cowling.signed_gr.v1", seed=None, inputs=before, levels=levels,
                ell=2, m=0, completeness="NOT_CERTIFIED", frozen_damping="UNRESOLVED")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    study.publish(parser.parse_args().output, generate)
