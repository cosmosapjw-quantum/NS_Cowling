"""Transfer one fixed Cowling pair and the budget-matched ramp to outgoing GR."""
import argparse
import math
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, digest_obj, read_json
from compose_modes import same_star as ss
from validation.reference import check_joined_gr as gr, check_modal_kernel as study
from validation.reference.kernel_experiment import (
    DOC, LABELS, WEIGHTS, bumps, gate, load_star, require,
)

PRIOR = DOC/"joined_gr_20261227.json"


def comparison(key, j, v, report, previous):
    bg, table, meta, ref = load_star(key)
    level = previous["levels"][j]
    require(meta["profile_sha256"] == level["profile_sha256"] == report["profile_sha256"]
            and level["matrix_sha256"] == ref["matrix_sha256"], "GR material mismatch")
    gap = [[h, a+b] for h, a, b, _, _ in table]
    eos = ss._SFHo(bg, gap, dict(meta["star"], response_sha256=ss.digest(gap)))
    eos.kind = "sfho_joined"
    eos.identity = ss.digest(dict(thermodynamics=eos.identity, kind=eos.kind, gap=gap))
    eos.breaks = tuple(float(h) for h in bg.eos.knots if h < bg.h_c)
    star = ss.solve_background(eos, central_h=bg.h_c, rtol=1e-10/3,
                               max_step_h=.001, r0_km=.001/3)
    controls = dict(ss._CONTROLS[2], chart="V")
    require(star.identity == level["gr_identity"] and controls == level["controls"]
            and abs(star.mass_geom_km/bg.mass_geom_km-1) < 2e-7
            and abs(star.radius_km/bg.radius_km-1) < 2e-7, "background or integrator drift")
    n = np.r_[0., meta["density_grid_fm3"]]
    perturb = bumps(n)@v
    anchor = [level["branches"][label][-1] for label in LABELS]
    require(all(a["fraction"] == 1 and a["count"] == 1 for a in anchor), "reference")
    records = {}
    for name, scale in (("minus", 1-perturb), ("plus", 1+perturb),
                        ("fixed_budget", gate(n)/report["budget_ratio_before"])):
        require(np.all(scale > 0), "nonpositive mobility")
        profile = np.asarray(table).copy()
        profile[:, 3:] *= scale[:, None]
        disk = gr.JoinedDisk(star, profile.tolist(), controls)
        rows = []
        for label, base in zip(LABELS, anchor, strict=True):
            a = disk.sample(1., label, window=gr.WINDOWS[label])
            require(a["count"] == 1 and 0 <= a["stage_bound"] < 1
                    and 0 <= a["outgoing_mismatch"] < 2e-6
                    and 0 <= a["svd_relative"] < 1e-7
                    and 0 <= a["moment_rank_ratio"] <= 1e-4
                    and abs(a["frequency_hz"]-base["frequency_hz"]) < .01
                    and a["omega_imag_rad_s"] < 0, "local GR disk")
            rows.append(a)
            print(key, name, label, a["frequency_hz"], a["omega_imag_rad_s"], flush=True)
        records[name] = dict(rows=rows, profile_sha256=digest_obj(profile.tolist()))
    weights = np.asarray(read_json(WEIGHTS)["weights"])

    def delta(left, right):
        z = [math.log(y["omega_imag_rad_s"]/x["omega_imag_rad_s"])
             for x, y in zip(left, right, strict=True)]
        return dict(log_decay=z, contrast=float(weights@z))

    return dict(records=records, pair=delta(records["minus"]["rows"], records["plus"]["rows"]),
                fixed_budget=delta(anchor, records["fixed_budget"]["rows"]),
                reference_level=j, controls=controls, gr_identity=star.identity)


def evaluate(source):
    def identity():
        files = [Path(__file__), Path(gr.__file__), Path(gr.gr.__file__), PRIOR]
        return dict(cowling_sha256=digest(source), gr_sources={p.name: digest(p) for p in files},
                    model=study.identity())
    before = identity()
    parent, previous = read_json(source), read_json(PRIOR)
    require(parent["status"] == "LOCAL_COWLING_COMPARISON" and parent["labels"] == list(LABELS)
            and parent["scripts"] == before["model"]["scripts"]
            and parent["runtime"] == before["model"]["runtime"]
            and previous["sources_sha256"] == parent["runtime"]["sources_sha256"]
            and previous["status"] == "LOCAL_JOINED_POLES_CHECKED"
            and all(before["gr_sources"][p] == v for p, v in previous["scripts"].items()),
            "different solver or controls")
    v = np.array(parent["coefficients"])
    levels = {key:comparison(key, j, v, parent["cases"][case], previous)
              for key, j, case in (("fine", 2, "fine"), ("finer", 3, "material"))}
    for key in levels:
        require(levels[key]["fixed_budget"]["contrast"] > .05, "ramp transfer")
    require(before == identity(), "inputs changed")
    return dict(schema="ns_cowling.modal_kernel_gr.v1", labels=list(LABELS), seed=None,
                status="LOCAL_GR_TRANSFER", levels=levels, **before)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cowling", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    study.publish(args.output, lambda: evaluate(args.cowling))
