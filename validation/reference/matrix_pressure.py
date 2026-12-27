"""Independent pressure-variable check of local two-channel Cowling poles.

Only the equilibrium star and the proper-time spectral table are shared
with the displacement calculation. Integrate in log radius with DOP853.
Frequency is in cyclic Hz at infinity, using exp(-i omega t).
"""
import cmath
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator, PPoly


def _profile(bg, rows):
    a = np.asarray(rows)
    if (a.ndim != 2 or a.shape[1] != 5 or not 2 <= len(a) <= 8192
            or (not isinstance(rows, np.ndarray)
                and any(isinstance(x, (bool, np.bool_)) for row in rows for x in row))
            or a.dtype.kind not in "iuf" or not np.all(np.isfinite(a))
            or np.any(a[:, 1:] < 0) or np.any(a[:, 3] > a[:, 4])
            or not np.all(a[1:, 0] > a[:-1, 0])
            or a[0, 0] > bg.surface_h or a[-1, 0] < bg.h_start):
        raise ValueError("expected increasing finite [h,D1,D2,b1,b2] over the star")
    h, values = a[:, 0].astype(float), a[:, 1:].astype(float)
    delta = np.diff(h)
    if np.any(delta <= 0):
        raise ValueError("profile knots below grid resolution")
    slopes = np.diff(values, axis=0)/delta[:, None]
    if not np.isfinite(slopes).all():
        raise ValueError("unrepresentable profile slopes")
    return PPoly(np.stack([slopes, values[:-1]]), h, extrapolate=False)


def _geometry(bg, profile, samples):
    if not (0 < bg.surface_h < bg.h_start and 0 < 2*bg.mass_geom_km < bg.radius_km
            and not getattr(bg, "interfaces", [])):
        raise ValueError("expected a smooth TOV background with finite cutoff")
    # Independent grid. The cubic exponent adds points near the regular
    # centre, while logarithmic enthalpy resolves the surface.
    h0, hs = bg.h_start, bg.surface_h
    h = h0*np.exp(math.log(hs/h0)*np.linspace(0., 1., samples)**3)
    h[0], h[-1] = h0, hs
    unshifted = getattr(bg.eos, "knots", getattr(bg.eos, "hnodes", []))
    knots = np.unique(np.r_[unshifted, bg.break_h])
    knots = knots[(knots > hs) & (knots < h0)]
    rates = profile.x[(profile.x > hs) & (profile.x < h0)]
    extra = np.r_[bg.break_h*(1-1e-8), bg.break_h*(1+1e-8)]
    h = np.unique(np.r_[h, knots, rates, extra[(extra > hs) & (extra < h0)]])[::-1]
    r, phi, lam, g, ce = bg.coefficients_on_s(np.sqrt(h0-h)).T
    if hasattr(bg.eos, "sound_speed2_grid"):
        ce = bg.eos.sound_speed2_grid(h)
    if not np.all((ce > 0) & (ce <= 1) & (1/ce-profile(h)[:, :2].sum(axis=1) >= 1)):
        raise ValueError("nonphysical equilibrium or frozen derivative")
    t = np.log(r)
    if not np.all(np.diff(t) > 0):
        raise ValueError("unresolved radius grid")
    data = np.column_stack((np.exp(lam), np.exp(phi), g, 1/ce, h))
    # Restart at thermodynamic joins and their neighbouring cells, as
    # well as every kinetic knot. This prevents skipping narrow shells.
    k = np.searchsorted(-h, -knots)
    idx = np.unique(np.r_[k-1, k, k+1, np.searchsorted(-h, -rates)])
    cuts = t[idx[(idx > 0) & (idx < len(h)-1)]]
    return PchipInterpolator(t, data, extrapolate=False), cuts


def _match(geometry, profile, t_match, ell, hz, rtol, atoms=None):
    data, cuts = geometry
    s = -1j*math.tau*hz
    k2 = -(s/299792.458)**2

    def rhs(t, z):
        E, lapse, g, inv, h = data(t)
        # Clamp only endpoint roundoff. The profile has already been
        # required to cover the whole hydrostatic domain.
        h = min(profile.x[-1], max(profile.x[0], h))
        if atoms is None:
            d1, d2, b1, b2 = profile(h)
            gap = d1*s/(s+b1*lapse) + d2*s/(s+b2*lapse)
        else:
            # Independently interpolate the complex endpoint responses at
            # the same local lapse. No pole matching between neighbours.
            j = max(1, int(np.searchsorted(profile.x, h)))
            a, u, v, p, q = atoms[j-1]
            b, U, V, P, Q = atoms[j]
            t_cell = (h-a)/(b-a)
            gap = ((1-t_cell)*(u*s/(s+p*lapse)+v*s/(s+q*lapse)) +
                   t_cell*(U*s/(s+P*lapse)+V*s/(s+Q*lapse)))
        a = inv-gap
        r, u = math.exp(t), lapse*lapse
        # x = exp(Lambda) xi^r/r^(ell-1)
        # y = delta P/[(epsilon+P) k^2 r^ell]
        x, y = z
        return [(r*g*a-ell-1)*x + E*(ell*(ell+1)*u-r*r*a*k2)*y,
                (E/u-gap*g*g/(E*k2))*x + (r*g*gap-ell)*y]

    def shoot(start, y):
        points = cuts[cuts < t_match] if start < t_match else cuts[cuts > t_match][::-1]
        z = (1.+0j, y)
        for end in np.r_[points, t_match]:
            sol = solve_ivp(rhs, (start, end), z, method="DOP853",
                            rtol=rtol, atol=rtol*1e-3, first_step=abs(end-start))
            if not sol.success:
                raise ArithmeticError(sol.message)
            z = sol.y[:, -1]
            start = end
        norm = np.linalg.norm(z)
        if not 0 < norm < math.inf:
            raise ArithmeticError("singular pressure solution")
        return z, norm

    t0, t1 = data.x[0], data.x[-1]
    inner, a = shoot(t0, 1/(ell*data(t0)[1]**2))
    E, _, g = data(t1)[:3]
    outer, b = shoot(t1, g/(E*math.exp(t1)*k2))
    det = complex(np.linalg.det([inner, outer]))
    return det, abs(det)/a/b


def pressure_root(bg, seed_hz, profile, *, ell=2, samples=32769, match=.44, rtol=2e-11,
                  interpolation="columns"):
    """Refine a local seed with [h, D1, D2, b1, b2] rows, linear in h.

    Order the rates b1 <= b2 throughout the table.
    D denotes an inverse-sound-speed residue and b a proper rate in 1/s.
    Only the positive-real-half-plane is supported. No order classification.
    """
    if (type(ell) is not int or not 2 <= ell <= 20 or type(samples) is not int
            or not 4097 <= samples <= 131073 or not .2 <= match <= .8
            or not 1e-12 <= rtol <= 1e-8):
        raise ValueError("invalid pressure integration controls")
    if (type(seed_hz) not in (float, int, complex) or not cmath.isfinite(seed_hz)
            or seed_hz.real <= 0):
        raise ValueError("expected a positive-real-part seed")
    if interpolation not in ("columns", "measure"):
        raise ValueError("unknown interpolation")
    rate = _profile(bg, profile)
    atoms = np.asarray(profile, dtype=float) if interpolation == "measure" else None
    material = _geometry(bg, rate, samples)
    t = math.log(match*bg.radius_km)
    if not material[0].x[0] < t < material[0].x[-1]:
        raise ValueError("match outside the star")

    def residual(hz):
        return _match(material, rate, t, ell, hz, rtol, atoms)

    # Secant on the unnormalized determinant. Use relative line mismatch
    # for acceptance only, since complex normalization changes the slope.
    x = complex(seed_hz)
    y = x+1e-4*x.real
    a, _ = residual(x)
    for _ in range(16):
        b, mismatch = residual(y)
        if b == a:
            raise ArithmeticError("singular pressure secant")
        step = b*(y-x)/(b-a)
        if abs(step) < max(1e-7, 1e-9*y.real) and mismatch < 1e-7:
            return y
        x, a, y = y, b, y-step
        if not cmath.isfinite(y) or abs(y-seed_hz) > .05*seed_hz.real:
            raise ArithmeticError("pressure root left seed neighbourhood")
    raise ArithmeticError("unconverged pressure match")
