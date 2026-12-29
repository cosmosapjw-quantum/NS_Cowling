"""Test dependence on the tolerance for the four real frequency shifts."""
import argparse
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from compose_cowling._run_io import digest, read_json
from validation.reference import audit_gr_conditional as audit
from validation.reference import conditional_decay as lp, check_gr_refinement as extra
from validation.reference.kernel_experiment import require
from validation.reference.check_high_gr import LABELS, PRIOR
from validation.reference.check_modal_kernel import publish

EPS = .05
LIMITS = (1e-14, 1e-13, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5)


def problem(projection, limit):
    # Exact budget and log decay, bilateral frequency limits on the pair.
    a, t = lp.constraints(projection)
    scales = np.linalg.norm(a, axis=1)
    require(np.all(scales > 0) and np.linalg.norm(t) > 0 and limit >= 0, "invalid rows")
    a = a/scales[:, None]
    return a[:5], a[5:], limit/(2*EPS*scales[5:]), t


def verify(projection, limit, w):
    a, b, d, t = problem(projection, limit)
    u, y, z = [np.asarray(w[k]) for k in ("u", "equality", "frequency")]
    require(u.shape == t.shape and y.shape == (5,) and z.shape == (4,)
            and max(abs(u)) <= 1+1e-9 and max(abs(a@u)) < 1e-9
            and max(abs(b@u)-d) < 1e-9, "infeasible relaxed direction")
    lo = 2*EPS*(t@u)
    hi = 2*EPS*(sum(abs(t-y@a-z@b))+d@abs(z))
    require(abs(lo-w["split"]) < 1e-12 and abs(hi-w["upper"]) < 1e-12
            and abs(hi-lo) < 1e-9, "relaxed dual gap")


def solve(projection, limit):
    a, b, d, t = problem(projection, limit)
    norm = np.linalg.norm(t)
    r = linprog(-t/norm, A_eq=a, b_eq=np.zeros(len(a)), A_ub=np.vstack([b, -b]),
                b_ub=np.r_[d, d], bounds=(-1., 1.), method="highs-ds",
                options={"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10})
    require(r.success, "frequency tolerance optimization")
    y = -norm*r.eqlin.marginals
    top, bottom = np.split(-norm*r.ineqlin.marginals, 2)
    z = top-bottom
    w = dict(limit=limit, u=r.x.tolist(), equality=y.tolist(), frequency=z.tolist(),
             split=float(2*EPS*(t@r.x)), upper=float(2*EPS*(sum(abs(t-y@a-z@b))+d@abs(z))))
    verify(projection, limit, w)
    return w


def linear(directory):
    def identity():
        files = [directory/f for f in ("audit.json", "tangent.json", "pairs.json")]
        return {p.name: digest(p) for p in [*files, Path(__file__), Path(lp.__file__)]}
    before = identity()
    report = read_json(directory/"audit.json")
    require(report["script"] == digest(audit.__file__) and
            all(before[k] == report["files"][k] for k in ("pairs.json", "tangent.json")),
            "audit mismatch")
    jet = read_json(directory/"tangent.json")["levels"][0]["projections"]
    fits = read_json(directory/"pairs.json")["certificates"]
    audit.check_design(jet, fits)
    rows = {}
    for count, p in jet.items():
        curve = [solve(p, limit) for limit in LIMITS]
        low, high = [2*EPS*fits[count][name]["maximum"] for name in ("full", "decay_only")]
        values = [low, *[r["split"] for r in curve], high]
        require(np.min(np.diff(values)) > -1e-9 and abs(values[-2]-high) < 1e-9,
                "tolerance or relaxed endpoint drift")
        print(count, values, flush=True)
        rows[count] = dict(exact=low, decay_only=high, curve=curve)
    require(identity() == before, "source drift")
    return dict(schema="ns_cowling.gr_frequency_tolerance.v1", inputs=before, seed=None,
                amplitude=EPS, status="LINEARIZED_ONLY", rows=rows)


def lower_agreement(log_frequency, log_decay, limit):
    """Apply the same relative tolerance to both observables, plus over minus."""
    rows = np.asarray([log_frequency, log_decay], float)
    require(rows.shape == (2, 5) and np.isfinite(rows).all()
            and 0 < limit < 1, "invalid comparison")
    return bool(np.max(np.abs(np.expm1(rows[:, :4]))) <= limit)


def endpoint(trial, reference, w):
    roots = np.array([[audit.pole(trial[side]["rows"][label], label, 1.) for label in LABELS]
                      for side in audit.SIGNS])
    require(np.max(abs(roots-reference)) < .01, "endpoint mode drift")
    freq, decay = [np.log(x[1]/x[0]) for x in (roots.real, roots.imag)]
    require(lower_agreement(freq, decay, w["limit"])
            and abs(decay[-1]/w["split"]-1) < .01, "finite endpoint mismatch")
    return dict(log_frequency=freq.tolist(), log_decay=decay.tolist())


def generate(directory):
    before = extra.identity(directory)
    out = linear(directory)
    w = next(r for r in out["rows"]["16"]["curve"] if r["limit"] == 1e-6)
    levels = []
    for i in (2, 3):
        level = extra.replay(i, np.asarray(w["u"]))
        previous = read_json(PRIOR)["levels"][i]["branches"]
        modes = read_json(directory/"high.json")["levels"][i]["modes"]
        previous.update({k: m["baseline"] for k, m in modes.items()})
        ref = np.array([audit.pole(previous[k][-1], k, 1.) for k in LABELS])
        level["comparison"] = endpoint(level["trials"]["design"], ref, w)
        levels.append(level)
    require(before == extra.identity(directory) and out == linear(directory), "source drift")
    return dict(linear=out, inputs=before, levels=levels, selected_shells=16, limit=1e-6,
                schema="ns_cowling.gr_endpoint.v1", seed=None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    publish(args.output, lambda: generate(args.directory))
