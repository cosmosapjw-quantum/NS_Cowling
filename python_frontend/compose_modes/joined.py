"""Off-equilibrium composition on an unchanged SFHo RKTE13 equilibrium.

The quadratic completion is an explicit model, not a crust composition
measurement. The original sfho-npemu calculation remains reproducible.
"""
import math

import numpy as np

from compose_eos.artifact import digest
from compose_eos.rkte_multilepton import BaryonFit
from .matrix_response import continue_matrix, inverse_poles
from .muon_rates import _mobility
from .muon_star import _S, _constrained, _equilibria, _inputs, prepare_npemu


def _blend(n, lo, hi):
    """Return a quintic partition and its derivative with respect to log n."""
    if n <= lo:
        return 0., 0.
    if n >= hi:
        return 1., 0.
    span = math.log(hi/lo)
    t = math.log(n/lo)/span
    return t**3*(10-15*t+6*t*t), 30*t*t*(1-t)**2/span


def _tangent(base, fit, row, end):
    n = row["n"]
    H, d = _constrained(fit, row)
    y = np.array([row["Ye"], row["Ymu"]])
    if n >= end:
        return y, H, d
    _, _, _, y0, d0, _, _, a, _ = base.props(n)
    w, wx = _blend(n, .10, end)
    anchor = np.array([y0, 0.])
    # The derivative of the partition matters for a moving minimum.
    return ((1-w)*anchor + w*y, (1-w)*np.diag([a, 0.]) + w*H,
            (1-w)*np.array([d0, 0.]) + w*d + wx*(y-anchor))


def _grid(base, nc, points, end, rate_end):
    if type(points) is not int or not 129 <= points <= 2049:
        raise ValueError("require 129..2049 material points before adding anchors")
    # Include the electron interpolant's knots, then the two partitions.
    n = base.rawcold[:, 1]
    anchors = np.unique(np.r_[.08, n[(n > .08) & (n < end)], .10, end, .16, rate_end, nc])
    interior = np.geomspace(.08, nc, points)[1:-1]
    # The homogeneous fixed-Y derivative needs a symmetric log step of 1e-5.
    keep = np.min(abs(np.log(interior[:, None]/anchors)), axis=1) > 1.1e-5
    return np.sort(np.r_[anchors, interior[keep]])


def prepare_joined(density_fm3, *, core_points=129, native_samples=8193,
                   surface_h=3e-8, response_points=513, join_end=.115, rate_end=.22):
    """Return background, inverse-response rows and a reproducible model record.

    n in fm^-3. Join the composition at .10..join_end and turn on both
    neutron-spectator mobilities at .16..rate_end. The upstream equilibrium
    energy, its derivative, and the native TOV solution remain unchanged.
    """
    for name, val, lo, hi in (("central density", density_fm3, .25, .55),
                              ("composition end", join_end, .105, .125),
                              ("rate end", rate_end, .17, .22)):
        if type(val) not in (float, int) or not lo <= val <= hi:
            raise ValueError(f"unsupported {name} in the joined model")
    bg, _, star = prepare_npemu(density_fm3, core_points=core_points,
                                native_samples=native_samples, surface_h=surface_h)
    beta, raw, core, pins = _inputs(core_points)
    if pins != star["inputs_sha256"]:
        raise RuntimeError("background and tangent input mismatch")
    for key in ("taper_fm3", "response_points", "knots", "response_sha256"):
        del star[key]
    base = bg.eos.base
    fit = BaryonFit(beta, raw)
    ns = _grid(base, density_fm3, response_points, join_end, rate_end)
    h = np.array([bg.eos.enthalpy_at_density(float(n)) for n in ns])
    if not (surface_h < h[0] and np.all(np.diff(h) > 0.) and h[-1] >= bg.h_start):
        raise ValueError("incomplete joined response")
    mu = base.evac*np.exp(h)
    ce = bg.eos.sound_speed2_grid(h)
    # Below the fit domain the only active thermodynamic coordinate is Ye.
    # Both mobilities vanish. Avoid inverting a singular padded Hessian.
    start = np.searchsorted(ns, .10, side="right")
    kinetic = np.searchsorted(ns, .16)
    _, _, _, y0, d0, _, _, a, _ = base.props(ns[:start])
    strength = a*d0**2/mu[:start]
    if np.any(strength < 0.) or np.any(ce[:start]+strength > 1.):
        raise ValueError("unphysical projected electron derivative")
    D = np.zeros((len(ns), 2))
    b = np.zeros_like(D)
    D[:start, 0] = strength/(ce[:start]*(ce[:start]+strength))
    seeds = [fit.isentrope(n, _S) for n in (.10, .12, .14)] + core
    rows = list(_equilibria(fit, seeds, ns[start:]).values())
    Y, H, d = map(np.asarray, zip(*(_tangent(base, fit, r, join_end) for r in rows)))
    if not (np.all(Y > 0.) and np.all(Y.sum(axis=1) < 1.)):
        raise ValueError("invalid composition along joined curve")
    L = np.zeros_like(H)
    rates, source = _mobility(rows[kinetic-start:], .16)
    gate = np.array([_blend(n, .16, rate_end)[0] for n in ns[kinetic:]])
    L[kinetic-start:] = gate[:, None, None]*rates
    D[start:], b[start:] = inverse_poles(ce[start:], mu[start:], H, d, L)
    profile = [[surface_h, 0., 0., 0., 0.]] + np.column_stack((h, D, b)).tolist()
    material = dict(Ye=y0.tolist(), dYe=d0.tolist(), Hee=a.tolist(), Y=Y.tolist(),
                    H=H.tolist(), d=d.tolist(), L=L.tolist(), h=h.tolist(),
                    mu_b=mu.tolist(), chi_e=ce.tolist())
    return bg, profile, dict(
        schema="ns_cowling.sfho_joined.v1", star=star, response_points=response_points,
        model="quadratic_extension_at_fixed_equilibrium", density_grid_fm3=ns.tolist(),
        composition_partition_fm3=[.10, join_end], mobility_partition_fm3=[.16, rate_end],
        projected_rows=int(start), ungated_kinetics=source, matrix_sha256=digest(material),
        profile_sha256=digest(profile), min_chi_e=float(ce.min()),
        max_chi_f=float((1/(1/ce-D.sum(axis=1))).max()),
        nonuniform_crust_microphysics="UNRESOLVED", rates_below_support="FROZEN")


def joined_spectrum(density_fm3, window_hz, *, ell=2, m=0, step_hz=2.,
                    base_intervals=2048, steps=2, **material):
    """Local Cowling continuation with a positive mixture between material knots."""
    bg, profile, meta = prepare_joined(density_fm3, **material)
    result = continue_matrix(bg, window_hz, profile=profile, interpolation="measure",
                             ell=ell, m=m, step_hz=step_hz, base_intervals=base_intervals,
                             steps=steps)
    result.update(source_model=meta, seed=None)
    return result
