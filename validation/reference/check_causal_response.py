"""Independent proper-time IVP, dissipation and interpolation checks."""
from __future__ import annotations

import argparse
import math
from pathlib import Path
import platform

import numpy as np
import scipy
from scipy.linalg import expm

from compose_cowling._run_io import digest, read_json, write_json
from compose_modes import matrix_response as mr
from compose_modes import measure

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "docs/production/npemu_20261226.json"
PIN = "8da0d2569a761f676fe1b3bd5b15d0a440f8fa8d3f997048e08c5e1c53d8e23f"
I = np.eye(2)
# Proper seconds and signed pressure divided by (energy + pressure).
TIMES = np.array([0., .0005, .017, .033, .2, .57, 1., 2., 3.])
LOAD = np.array([.5, -.75, 0., 1., 1., -.3, .15, 0.])


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def state(ce, mu, H, d, L):
    """Use pressure control with the original fractions as the states."""
    v = H @ d
    cf = ce + d @ v / mu
    K = H - np.outer(v, v) / (mu * cf)
    u = v / cf
    return K, u, L @ K, L @ u, u / mu


def integrated_work(K, L, a, dt):
    # At constant pressure, a'=-K L a. Propagate a tensor square
    # independently of the fractional displacement trajectory.
    gen = -K @ L
    op = np.zeros((5, 5))
    op[:4, :4] = np.kron(gen, I) + np.kron(I, gen)
    op[4, :4] = L.ravel()
    return expm(op * dt)[4, :4] @ np.kron(a, a)


def finite_history(material, D, b):
    L = material[-1]
    K, u, R, r, q = state(*material)
    op = np.zeros((3, 3))
    op[:2, :2], op[:2, 2] = -R, r

    def prefix(t):
        return q @ expm(op * t)[:2, 2]

    F = np.array([prefix(t) for t in TIMES])
    expected = (-np.expm1(-TIMES[:, None] * b)) @ D
    require(min(np.diff(F)) >= -2e-11, "decreasing pressure-step kernel")
    e_step = max(abs(F - expected))
    e_window = 0.
    # All windows share the same causal step function, including old ages.
    for i, t in enumerate(TIMES[:-1]):
        ref = (-np.expm1(-(TIMES[i+1:] - t)[:, None] * b)) @ (D * np.exp(-t * b))
        e_window = max(e_window, max(abs(F[i+1:] - F[i] - ref)))

    y = np.zeros(2)
    prev = work = jumps = e_history = e_balance = 0.
    for k, p in enumerate(LOAD):
        dt = TIMES[k+1] - TIMES[k]
        jumps -= (p - prev) * (u @ y)
        a = K @ y - u * p
        amount = integrated_work(K, L, a, dt)
        require(amount >= -2e-11, "negative integrated heat")
        work += amount
        y = (expm(op * dt) @ np.r_[y, p])[:2]
        energy = y @ K @ y / 2 - p * (u @ y)
        e_balance = max(e_balance, abs(energy + work - jumps))
        ages = TIMES[k+1] - TIMES[:k+2]
        predicted = -np.diff([prefix(t) for t in ages]) @ LOAD[:k+1]
        e_history = max(e_history, abs(q @ y - predicted))
        prev = p
    require(max(e_window, e_history, e_step) < 2e-10, "time response")
    require(e_balance < 2e-9 * max(1., work), "dissipation balance")
    return dict(step=float(e_step), window=float(e_window), memory=float(e_history),
                work_mev=float(work), balance_mev=float(e_balance))


def transform(material, freq, lapse, D, b):
    """Integrate the real impulse in cosine and sine quadratures."""
    K, _, R, r, q = state(*material)
    z = -1j * math.tau * freq / lapse
    # A pressure impulse leaves y(0+) = r. Carry both quadratures
    # and integrate their projections with two extra accumulators.
    op = np.zeros((6, 6))
    op[:2, :2] = op[2:4, 2:4] = -R - z.real * I
    op[:2, 2:4], op[2:4, :2] = z.imag * I, -z.imag * I
    op[4, :2], op[5, 2:4] = q, q
    # R=L K generates a contraction in the K-norm. For damped
    # modes use the Euclidean logarithmic norm instead.
    factor = np.linalg.norm(q) * np.linalg.norm(r)
    if z.real > 0:
        alpha = z.real
        factor *= math.sqrt(np.linalg.cond(K))
    else:
        alpha = z.real + np.linalg.eigvalsh(.5 * (R + R.T))[0]
    require(alpha > 0., "transform outside guaranteed convergence domain")
    duration = 48 / alpha
    tail = factor * math.exp(-48) / alpha
    cs = expm(op * duration)[4:, :2] @ r
    reference = mr.inverse_change(freq, D, b, lapse)
    err = abs(complex(*cs) - reference)
    require(tail < 1e-14 and err < 2e-9, "impulse transform")
    return float(err), float(tail)


def cross(t):
    return .2, 1., I, np.array([.2, 0.]), np.diag([1.2*(1+t), 1-t])


def row(t):
    D, b = mr.inverse_poles(*cross(t))
    return np.r_[1+t, D, b]


def interpolation():
    # A mode with constant weight crosses an invisible mode at t=0.
    # An asymmetric bracket exposes the loss of first-moment accuracy.
    studies = []
    hz = 1 / math.tau
    T = .4
    for k in range(3, 11):
        h = 2.**(-k)
        a = np.array([row(-h), row(2*h)])
        sorted_pair = ((2*a[0]+a[1])/3)[1:].reshape(2, 2)
        atoms = measure.interpolate_measure(1., a)
        actual = (5/6)/(1-1j)
        old = abs(mr.inverse_change(hz, *sorted_pair) - actual)
        new = abs(mr.inverse_change(hz, *atoms) - actual)
        step = abs(atoms[0] @ (-np.expm1(-T*atoms[1])) + (5/6)*math.expm1(-T))
        studies.append(dict(spacing=h, sorted_error=float(old), measure_error=float(new),
                            step_error=float(step)))
    orders = {}
    for field in ("sorted_error", "measure_error", "step_error"):
        orders[field] = math.log2(studies[-2][field] / studies[-1][field])
    require(.97 < orders["sorted_error"] < 1.03 and
            all(1.97 < orders[k] < 2.03 for k in ("measure_error","step_error")),
            "unexpected order at crossing")

    # The same atomic measure can be represented with a different
    # degeneracy split or a different order on just one side.
    table = np.array([row(-.3), row(0.), row(.5)])
    table[1, 1:] = [5/6, 0., 1., 1.]
    remap = table.copy()
    remap[1, 1:3] = [1/6, 4/6]
    remap[2] = table[2, [0, 2, 1, 4, 3]]
    x = np.linspace(.7, 1.5, 21).reshape(3, 7)
    w, b = measure.interpolate_measure(x, table)
    require(w.shape == b.shape == (3, 7, 4) and np.all(w >= 0.) and
            np.max(abs(w.sum(axis=-1)-5/6)) < 2e-15, "mass or shape")
    err = np.max(abs(mr.inverse_change(hz, w, b) -
                     mr.inverse_change(hz, *measure.interpolate_measure(x, remap))))
    require(err < 2e-15, "permutation or degeneracy split")
    for entry in table:
        direct = mr.inverse_change(hz, entry[1:3], entry[3:])
        interpolated = mr.inverse_change(hz, *measure.interpolate_measure(entry[0], table))
        require(abs(direct-interpolated) < 2e-15, "knot mismatch")
    for x, a in ((0., table), (1., table[::-1]), (np.nan, table),
                 (1., table[:, :-1]), (1., [[0., 1., 1., 0., 0.], [1., 1., -1., 0., 0.]])):
        try:
            measure.interpolate_measure(x, a)
        except ValueError:
            continue
        raise ArithmeticError("invalid material accepted")
    return dict(levels=studies, final_orders=orders, permutation_error=float(err))


def run():
    paths = (SOURCE, Path(__file__), Path(mr.__file__), Path(measure.__file__))
    sources = {p.name: digest(p) for p in paths}
    require(sources[SOURCE.name] == PIN, "unrecognized stellar reference")
    ref = read_json(SOURCE)
    c = ref["model"]["central"]
    star = ref["model"]["star"]
    lapse = math.sqrt(1 - 2 * star["mass_geom_km"]/star["radius_km"])
    lapse *= math.exp(star["surface_h"]-c["h"])
    physical = (c["chi_eq"], c["mu_b"], np.array(c["H"]),
                np.array(c["yprime"]), np.array(c["mobility"]))
    common = (.2, 1.7, np.array([[2., .75], [.75, 1.5]]), np.array([.2, -.3]))
    cases = {"sfho_center": physical,
             "noncommuting": (*common, np.array([[8., -2.], [-2., 2.]])),
             "exchange": (*common, np.array([[1., -1.], [-1., 1.]])),
             "conserved": (*common, np.diag([2., 0.])),
             "no_current": (*common, np.zeros((2, 2))),
             "stiff": (*common, np.diag([1.e4, .01])),
             "left": cross(-.5), "double": cross(0.), "right": cross(.5)}
    rows = {}
    for key, material in cases.items():
        D, b = mr.inverse_poles(*material)
        result = finite_history(material, D, b)
        tests = [.01+.2j, 2.+.2j]
        if key == "sfho_center":
            tests.extend(complex(m["real_hz"], m["imag_hz"]) for m in ref["levels"][0]["modes"])
            tests.extend([1., 38., 61.])
        comparisons = [transform(material, f, lapse, D, b) for f in tests]
        result["max_transform_error"] = max(a for a, _ in comparisons)
        result["max_tail_estimate"] = max(b for _, b in comparisons)
        rows[key] = result
    crossing = interpolation()
    require(sources == {p.name: digest(p) for p in paths}, "source changed")
    return dict(schema="ns_cowling.causal_response.v1", seed=None,
                sources_sha256=sources, python=platform.python_version(),
                numpy=np.__version__, scipy=scipy.__version__, lapse=lapse,
                proper_seconds=TIMES.tolist(), pressure=LOAD.tolist(), cases=rows,
                crossing=crossing, passed=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.is_symlink() or args.output.exists():
        parser.error("choose a fresh output path")
    report = run()
    write_json(args.output, report)
    print("verified", len(report["cases"]), "local response cases")
