"""R18 read-only 2x2 pressure-fit / primitive quadrature ablation.

Transcribe the smooth first-law pressure kernel in the retained v3.3 matcher,
using v3.2 archive boundary data. This is numerical reproduction, not proof
that the retained implementation is the exact historical generating binary.
No output of this diagnostic is a replacement EOS.
"""
import csv
from decimal import Decimal, localcontext

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq

GL = {i: np.polynomial.legendre.leggauss(i) for i in (16, 64)}
BREAKS = (.22, .78)


def flags(pressure, mu):
    if not all(np.all(np.isfinite(a)) and np.all(np.diff(a) > 0) for a in (pressure, mu)):
        raise ValueError("nonmonotone or nonfinite pressure/potential")
    sec = np.diff(pressure) / np.diff(mu)
    return (np.flatnonzero(sec[1:] / sec[:-1] < 1 - 1e-12) + 1).tolist()


def analytic_primitive(spline, x1, dx, end):
    """Integrate dx*P(u)*exp(-x1-dx*u) piece by piece in Decimal arithmetic."""
    scale, origin, stop = map(lambda x: Decimal(float(x)), (dx, x1, end))
    total = Decimal(0)
    for j, (lo, hi) in enumerate(zip(spline.x, spline.x[1:])):
        if lo >= end:
            break
        a, b, c, d = [Decimal(float(x)) for x in spline.c[:, j]]
        start = Decimal(float(lo))

        def negative_primitive(x):
            v = x - start
            p = ((a*v + b)*v + c)*v + d
            dp = (3*a*v + 2*b)*v + c
            factor = p + dp/scale + (6*a*v + 2*b)/scale**2 + 6*a/scale**3
            return (-origin - scale*x).exp() * factor

        total += negative_primitive(start) - negative_primitive(min(stop, Decimal(float(hi))))
    return total


def replay(path, meta):
    if (meta["is_exact_maxwell"] is not False or meta["matching_parameters"]["n_bridge"] != 40
            or meta["construction_kind"] != "smooth_near_pressure_plateau_no_phase_jump"):
        raise ValueError("unexpected bridge contract")
    with path.open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    n, p, mu = [np.array([float(r[k]) for r in rows])
                for k in ("n_b_fm3", "pressure_mev_fm3", "mu_b_mev")]
    n1, n2, p1, p2, m1, m2, c1, c2 = [meta[k] for k in (
        "nb_transition_left_fm3", "nb_transition_right_fm3",
        "P_transition_left_MeV_fm3", "P_transition_right_MeV_fm3",
        "mu_transition_left_MeV", "mu_transition_right_MeV",
        "endpoint_cs2_left", "endpoint_cs2_right")]
    left, right = [n.tolist().index(x) for x in (n1, n2)]
    if right - left != 41:
        raise ValueError("wrong bridge size")
    sl = slice(left, right + 1)
    x1, x2 = np.log(n1), np.log(n2)
    dx = x2 - x1
    u = np.linspace(0., 1., 42)
    if not np.allclose(n[sl], np.exp(x1 + u * dx), rtol=2e-14, atol=0):
        raise ValueError("logarithmic density grid mismatch")
    f1, f2 = m1 - p1/n1, m2 - p2/n2
    ua, ub = BREAKS
    half = .015 * (p2 - p1)

    def pressure(pt):
        pa, pb = pt - half, pt + half
        l, r = (pa-p1)/ua, (p2-pb)/(1-ub)
        mid = (pb-pa)/(ub-ua)
        slopes = [min(np.exp(x1)*m1*c1*dx, 2.2*max(1e-12, l)),
                  min(1.5*mid, 1.5*max(1e-12, l)),
                  min(1.5*mid, 1.5*max(1e-12, r)),
                  min(np.exp(x2)*m2*c2*dx, 2.2*max(1e-12, r))]
        return CubicHermiteSpline([0., ua, ub, 1.], [p1, pa, pb, p2], slopes)

    def integral(fun, end, order, split):
        x, w = GL[order]
        cuts = [0., *(a for a in BREAKS if split and a < end), end]
        total = 0.
        for lo, hi in zip(cuts, cuts[1:]):
            t = lo + .5*(hi-lo)*(1+x)
            total += .5*(hi-lo)*dx*np.sum(w*fun(t)/np.exp(x1 + dx*t))
        return float(total)

    def fit(split):
        def err(pt):
            return integral(pressure(pt), 1., 64, split) - (f2-f1)

        return pressure(brentq(err, p1 + 1.05*half, p2 - 1.05*half, xtol=1e-14))

    def potential(fun, split):
        m = f1 + np.array([integral(fun, t, 16, split) for t in u]) + fun(u)/n[sl]
        # Only the 40 interior values are reconstructed. Keep the input endpoints.
        m[0], m[-1] = m1, m2
        return m

    original, split_fit = fit(False), fit(True)
    pm = original(u)
    mm = potential(original, False)
    split_f = potential(original, True)
    pdelta, mdelta = max(abs(p[sl]-pm)), max(abs(mu[sl]-mm))
    if pdelta > 1e-11 or mdelta > 1e-10:
        raise ValueError("archived knot replay failed")
    with localcontext() as ctx:
        ctx.prec = 80
        ref = [analytic_primitive(original, x1, dx, t) for t in u[1:-1]]

        def max_error(split):
            return float(max(abs(Decimal(integral(original, t, 16, split)) - target)
                             for t, target in zip(u[1:-1], ref, strict=True)))

        unsplit_error, split_error = max_error(False), max_error(True)
        ctx.prec = 60
        if any(abs(a - analytic_primitive(original, x1, dx, t)) > Decimal("1e-43")
               for t, a in zip(u[1:-1], ref, strict=True)):
            raise ValueError("analytic reference failed precision check")
    if split_error > 1e-12:
        raise ValueError("split primitive disagrees with analytic reference")
    variants = {"stored": flags(p[sl], mu[sl]), "unsplit": flags(pm, mm),
                "split_fit_only": flags(split_fit(u), potential(split_fit, False)),
                "split_primitive_only": flags(pm, split_f),
                "split_both": flags(split_fit(u), potential(split_fit, True))}
    if variants["stored"] != variants["unsplit"]:
        raise ValueError("replay flag locations differ")
    return dict(eos_id=path.stem, left_source_row=int(rows[left]["source_row"]),
                max_abs_gl16_unsplit_error_mev=unsplit_error,
                max_abs_gl16_split_error_mev=split_error,
                offsets_from_left=variants, max_abs_pressure_replay_error=float(pdelta),
                max_abs_mu_replay_error=float(mdelta),
                max_abs_interior_mu_shift_split_primitive=float(max(abs(mm-split_f))),
                abs_closure_defect_original_fit=float(abs(integral(original, 1., 64, True)-(f2-f1))),
                abs_closure_defect_split_fit=float(abs(integral(split_fit, 1., 64, True)-(f2-f1))))
