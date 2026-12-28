"""A finite-mode inverse problem on the archived SFHo star.

All variants use a common background and fixed measure weights. Only the
two rates of each knot are multiplied. The reference input is never written.
"""
from pathlib import Path
import math

import numpy as np

from compose_cowling._run_io import digest, digest_obj, read_json
from compose_modes.cowling_cli import _runtime
from compose_modes.joined import _blend, prepare_joined
from validation.reference import modal_kernel as mk
from validation.reference.modal_kernel import require, work, shift, Model

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT/"docs/production"
SEEDS = DOC/"joined_controls_20261227.json"
WEIGHTS = DOC/"damping_contrast_20261227.json"
LABELS = ("g1", "g2", "g3")
EDGES = np.linspace(.16, .55, 9)
BANDS = [0., .16, .19, .205, .22, .30, .40, .56]
AMPLITUDE = .25


def fingerprints():
    return {Path(p).name: digest(p) for p in (SEEDS, WEIGHTS, mk.__file__, __file__)}


def bumps(n):
    """Eight nonoverlapping C1 bumps of unit sup norm on the reference star."""
    t = (np.asarray(n)[:, None]-EDGES[:-1])/np.diff(EDGES)
    return np.where((t > 0) & (t < 1), np.sin(math.pi*t)**2, 0.)


def tangent(jets, budget, basis):
    """Null vector for the budget and the three complex first variations."""
    matrix = np.vstack([budget, jets.imag, jets.real])@basis
    require(matrix.shape == (7, 8) and np.all(matrix[0] > 0), "unsupported shell")
    norms = np.linalg.norm(matrix, axis=1)
    require(np.all(norms > 0), "empty constraints")
    normalized = matrix/norms[:, None]
    _, sv, vh = np.linalg.svd(normalized, full_matrices=True)
    require(sv[-1] > 1e-5 and np.max(abs(normalized@vh[-1])) < 2e-14,
            "rank or null residual")
    v = vh[-1].copy()
    if v[np.argmax(abs(v))] < 0:
        v *= -1
    return v*AMPLITUDE, dict(matrix=matrix.tolist(), singular_values=sv.tolist(),
                             row_norms=norms.tolist())


def gate(n):
    return np.array([_blend(x, .16, .205)[0]/_blend(x, .16, .22)[0]
                     if x > .16 else 1. for x in n])


def bands(n, values):
    # Parent knots, with the right endpoint of each band included.
    return [float(values[(n > l) & (n <= h)].sum()) for l, h in zip(BANDS, BANDS[1:])]


def mode_stats(a, n):
    loss, var = work(a)
    frac = loss/loss.sum()
    delta = float(loss.sum()/(-a.omega.imag)-1)
    require(abs(delta) < 2e-6, "integrated decay")
    hz = a.omega/math.tau
    return dict(hz=[hz.real, hz.imag], decay_s_inv=-a.omega.imag, work_relative=delta,
                matching=a.residual, overlap=a.overlap, variance=var,
                band_fraction=bands(n, frac), mean_parent_density_fm3=float(n@frac))


def finite(a, b, n):
    delta, ratio = shift(a, b)
    observed = b.omega-a.omega
    defect = abs(delta.sum()-observed)/math.tau
    require(defect < 3e-9, "finite cross-work identity")
    x = observed.imag/a.omega.imag
    k = math.log1p(x)/x if x else 1.
    dl = delta.imag/a.omega.imag*k
    return dict(difference_hz=[observed.real/math.tau, observed.imag/math.tau],
                defect_hz=float(defect), denominator_ratio=ratio,
                log_decay=math.log1p(x), band_log_decay=bands(n, dl),
                absolute_log_sum=float(abs(dl).sum())), dl


def load_star(key):
    records = read_json(SEEDS)
    require(records["sources_sha256"] == _runtime()["sources_sha256"]
            and records["labels"] == list(reversed(LABELS))
            and records["status"] == "LOCAL_JOINED_COMPARISONS_CHECKED",
            "inconsistent archived solver or mode order")
    ref = records["cases"][key]
    points, core, native, join, end, density, intervals, steps = ref["settings"]
    require((core, native, join, end) == (129, 8193, .115, .22), "incompatible parent")
    bg, table, meta = prepare_joined(density, response_points=points)
    require(meta["profile_sha256"] == ref["profile_sha256"]
            and meta["matrix_sha256"] == ref["matrix_sha256"], "material mismatch")
    return bg, table, meta, ref


def comparison(key, coefficients=None, intervals=None, match=.68):
    bg, table, meta, ref = load_star(key)
    n = np.r_[0., meta["density_grid_fm3"]]
    cells = intervals or 2*ref["settings"][6]
    g = Model(bg, table, cells, match=match)
    one = np.ones_like(n)
    saved = read_json(WEIGHTS)
    w = np.array(saved["weights"])
    require(saved["labels"] == list(LABELS) and saved["parents"]["fine"] ==
            read_json(SEEDS)["cases"]["fine"]["sha256"] and abs(w.sum()) < 1e-14,
            "contrast parent")
    base = [g.solve(complex(*s), one) for s in ref["modes"][::-1]]
    replay = max(abs(a.omega/math.tau-complex(*s))
                 for a, s in zip(base, ref["modes"][::-1], strict=True))
    require(replay < (2e-9 if not intervals else 1e-4), "different baseline root")
    jets = np.stack([shift(a, a, tangent=True)[0] for a in base])
    basis = bumps(n)
    report = dict(parent=key, nominal_cells=cells, match=match, settings=ref["settings"],
                  input_sha256=meta["star"]["inputs_sha256"],
                  profile_sha256=ref["profile_sha256"], matrix_sha256=ref["matrix_sha256"],
                  native=meta["star"]["tov"], max_replay_hz=replay,
                  baseline=[mode_stats(a, n) for a in base])
    if coefficients is None:
        require(key == "fine" and not intervals, "calibrate only once")
        coefficients, info = tangent(jets, g.budget, basis)
        report["calibration"] = info
    perturb = basis@coefficients
    earlier = gate(n)
    amount = float(g.budget@earlier)
    report.update(budget_ratio_before=amount, max_perturbation=float(max(abs(perturb))),
                  budget_projection=float(g.budget@perturb))
    print(key, cells, "budget", amount, "pair", g.budget@perturb, flush=True)

    def roots(scale):
        return [g.solve(a.omega/math.tau, scale, a) for a in base]

    def compare(left, right):
        shifts, logs = zip(*(finite(a, b, n) for a, b in zip(left, right, strict=True)))
        observed = float(w@np.array([s["log_decay"] for s in shifts]))
        aggregate = w@np.stack(logs)
        return dict(shifts=shifts, contrast=observed, band_contrast=bands(n, aggregate),
                    contrast_defect=float(abs(aggregate.sum()-observed)))

    def variant(name, scale):
        modes = roots(scale)
        result = compare(base, modes)
        result.update(modes=[mode_stats(a, n) for a in modes],
                      scale_sha256=digest_obj(scale.tolist()), budget=float(g.budget@scale))
        report[name] = result
        print(name, result["contrast"], result["contrast_defect"], flush=True)
        return modes

    if "calibration" in report:
        raw = variant("earlier", earlier)
        require(abs(report["earlier"]["budget"]-amount) < 1e-13, "first moment")
        for a, b in zip(base, raw, strict=True):
            nodal = shift(a, b)[0]
            require(np.all(nodal[earlier == 1.] == 0.), "leakage outside changed support")
        variant("uniform", one*amount)
        require(abs(report["uniform"]["contrast"]) < 1e-4, "common scale leakage")
        # Differentiate independently along a sign-changing log-rate perturbation.
        direction = np.sin(8*math.pi*(n-.16)/.39)
        step = .002
        minus, plus = roots(np.exp(-step*direction)), roots(np.exp(step*direction))
        fd = np.array([b.omega-a.omega for a, b in zip(minus, plus, strict=True)])/(2*step)
        pred = jets@direction
        err = np.abs(fd-pred)/np.maximum(abs(pred), 1e-12)
        require(max(err) < 1e-5, "directional derivative")
        report["derivative"] = dict(step=step, relative=err.tolist(),
                                    real_error_rad_s=abs(fd.real-pred.real).tolist(),
                                    imag_error_rad_s=abs(fd.imag-pred.imag).tolist())
    variant("fixed_budget", earlier/amount)
    require(abs(report["fixed_budget"]["budget"]-1.) < 1e-13, "normalization")
    minus, plus = roots(one-perturb), roots(one+perturb)
    pair = compare(minus, plus)
    pair.update(minus=[mode_stats(a, n) for a in minus], plus=[mode_stats(a, n) for a in plus],
                max_difference_hz=max(abs(a.omega-b.omega)/math.tau
                                      for a, b in zip(minus, plus, strict=True)),
                max_relative_decay=max(abs(a.omega.imag/b.omega.imag-1)
                                       for a, b in zip(minus, plus, strict=True)))
    print("pair", pair["contrast"], pair["max_difference_hz"], flush=True)
    report["pair"] = pair
    return report, coefficients
