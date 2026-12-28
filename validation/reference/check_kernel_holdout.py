"""Two further signed modes and a one-rate control for mode-weighted variance."""
import argparse
import math
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, read_json
from compose_modes.buoyancy import identify_stratified
from compose_modes.reactive import _circle, _solve
from validation.reference import check_matched_rates as matched, check_modal_kernel as study
from validation.reference.kernel_experiment import (
    Model, bumps, finite, load_star, mode_stats, require,
)


def level(key, v, cells, match):
    bg, table, meta, ref = load_star(key)
    model = Model(bg, table, cells, match=match)
    n = np.r_[0., meta["density_grid_fm3"]]
    dx = bumps(n)@v
    gap = [[h, a+b] for h, a, b, _, _ in table]
    survey = identify_stratified(bg, [30., 44.], inverse_gap=gap, step_hz=.5,
                                 base_intervals=2048, keep_profiles=True)
    require(survey["status"] == "SIGNED_WINDOW_CHECKED"
            and [m["label"] for m in survey["modes"]] == ["g5", "g4"],
            "unresolved additional modes")
    modes = {}
    for m in survey["modes"]:
        f = m["frequency_hz"]
        # Check an intermediate half-rate root before using the full-rate seed.
        half = _solve(model.p, complex(f), .5)
        z = _solve(model.p, half, 1.)
        a = model.solve(z, np.ones_like(n))
        contour = _circle(model.p, a.omega/math.tau)
        overlap = float(abs(np.vdot(a.vector, m.pop("profile"))))
        require(overlap > .97 and abs(z-f) < .05*f and 0 > half.imag > z.imag
                and abs(half-f) < .03*f and abs(z-half) < .03*f, "mode drift")
        left, right = [model.solve(z, 1+s*dx, a) for s in (-1., 1.)]
        delta, _ = finite(left, right, n)
        modes[m["label"]] = dict(frozen=m, overlap=overlap, contour=contour,
                                  baseline=mode_stats(a, n), half_hz=[half.real, half.imag],
                                  minus=mode_stats(left, n), plus=mode_stats(right, n),
                                  pair=delta)
        print(key, cells, m["label"], a.omega/math.tau, delta["log_decay"], flush=True)
    result = dict(profile_sha256=ref["profile_sha256"], nominal_cells=cells,
                  match=match, modes=modes, window_hz=[30., 44.], step_hz=.5)
    if key == "fine" and cells == 4096:
        reduced = Model(bg, matched.moment_control(table), cells)
        controls = []
        for seed in ref["modes"][::-1]:
            a = reduced.solve(complex(*seed), np.ones_like(n))
            stats = mode_stats(a, n)
            var = stats["variance"]
            require(var["intrinsic"] < 1e-27 and var["interpolation"] > 0
                    and var["radial"] > 0, "spurious intrinsic width")
            controls.append(stats)
        result["one_rate"] = controls
    return result


def evaluate(source):
    def identity():
        return dict(cowling_sha256=digest(source), model=study.identity(),
                    script=digest(__file__), control_script=digest(matched.__file__))
    before = identity()
    parent = read_json(source)
    require(parent["status"] == "LOCAL_COWLING_COMPARISON"
            and parent["scripts"] == before["model"]["scripts"]
            and parent["runtime"] == before["model"]["runtime"], "parent drift")
    v = np.array(parent["coefficients"])
    levels = [level(k, v, c, r) for k, c, r in (
        ("fine", 4096, .68), ("fine", 8192, .53), ("finer", 4096, .68))]
    require(before == identity(), "source drift")
    return dict(schema="ns_cowling.mode_holdout.v1", seed=None, **before, levels=levels,
                status="LOCAL_SIGNED_COMPARISON", ell=2, m=0, completeness="NOT_CERTIFIED")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cowling", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    study.publish(args.output, lambda: evaluate(args.cowling))
