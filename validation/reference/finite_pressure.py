"""Independent finite-rate SFHo check in Eulerian pressure and log radius.

Use the supplied equilibrium and SFHo thermodynamics. No production response
table, mode integrator or root finder. Frequencies are cyclic Hz at infinity,
with exp(-i*omega*t). This is a local cross-check, without mode labelling.
"""
import cmath
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator


def _material(bg, samples):
    eos = bg.eos
    top = math.log(eos.state_at_enthalpy(bg.h_start)["n"])
    tail = math.log(eos.state_at_enthalpy(bg.surface_h)["n"])
    # Cluster samples at the centre. Preserve SFHo knots and bracket the
    # one-sided derivatives where the analytic crust joins the table.
    knots = np.r_[eos.base.q.x, eos.base.xmin - 1e-7, eos.base.xmin + 1e-7]
    x = top + (tail - top)*np.linspace(0., 1., samples)**2
    knots = knots[(tail < knots) & (knots < top)]
    grid = np.unique(np.r_[x, knots])
    n = np.exp(grid[::-1])
    e, q, qd, _, yd, _, _, hessian, _ = eos.base.props(n)
    h = np.log((e + q)/eos.base.evac)
    h[0], h[-1] = bg.h_start, bg.surface_h
    r, phi, lam, g, _ = bg.coefficients_on_s(np.sqrt(bg.h_start - h)).T
    ce = (q + qd)/(e + q)
    cf = ce + hessian*yd**2/(e + q)
    if not np.all((0 < ce) & (ce <= cf) & (cf <= 1)):
        raise ValueError("unphysical material derivative")
    data = np.column_stack((np.exp(lam), np.exp(2*phi), g,
                            1/ce, 1/ce - 1/cf, np.exp(phi)*ce/cf))
    t = np.log(r)
    # Include the adjacent interpolant cells. PCHIP smooths sharp changes
    # across these cells and a long step can skip them entirely.
    k = len(t) - 1 - np.searchsorted(grid, knots)
    idx = np.unique(np.r_[k - 1, k, k + 1])
    edges = t[idx[(idx > 0) & (idx < len(t) - 1)]]
    return PchipInterpolator(t, data, extrapolate=False), edges


def _proper_rate(bg, rate):
    if type(rate) in (float, int):
        if math.isfinite(rate) and rate >= 0:
            return lambda U: rate, np.empty(0)
        raise ValueError("nonnegative finite proper rate required")
    a = np.asarray(rate)
    if (a.ndim != 2 or a.shape[1] != 2 or not 2 <= len(a) <= 8192
            or a.dtype.kind not in "iuf" or not np.isfinite(a).all()
            or not np.all(a[1:, 0] > a[:-1, 0]) or np.any(a[:, 1] < 0)
            or a[0, 0] > bg.surface_h or a[-1, 0] < bg.h_start):
        raise ValueError("invalid (h, proper rate) profile")
    h, values = np.ascontiguousarray(a.T, dtype=float)
    hs = h[(h > bg.surface_h) & (h < bg.h_start)]
    radii = bg.coefficients_on_s(np.sqrt(bg.h_start - hs))[:, 0]
    # Hydrostatic balance fixes h + Phi. Interpolate in h, not in r.
    constant = bg.surface_h + .5*math.log1p(-2*bg.mass_geom_km/bg.radius_km)

    def local(U):
        return np.interp(constant - .5*math.log(U), h, values)

    return local, np.log(radii)


def _pressure_match(material, t_match, ell, rate, hz, rtol):
    # X = exp(Lambda) xi^r/r^(ell-1), Y = delta p/[(e+p) k^2 r^ell].
    # For s=-i*omega and lapse exp(Phi), chi=(cf*s+ce*nu*exp(Phi)) /
    # (s+nu*exp(Phi)). Evaluate 1/ce-1/chi directly in inverse form.
    data, edges = material
    s = -1j*math.tau*hz
    k2 = -(s/299792.458)**2

    def rhs(t, z):
        E, U, g, inv, frozen, lapse_ratio = data(t)
        gap = frozen*s/(s + rate(U)*lapse_ratio)
        a = inv - gap
        r = math.exp(t)
        x, y = z
        return [(r*g*a - ell - 1)*x + E*(ell*(ell + 1)*U - r*r*a*k2)*y,
                (E/U - gap*g*g/(E*k2))*x + (r*g*gap - ell)*y]

    def shoot(start, y):
        # Restart at every thermodynamic knot. Adaptive steps spanning
        # derivative jumps can produce a noisy determinant near a g root.
        points = edges[edges < t_match] if start < t_match else edges[edges > t_match][::-1]
        z = (1.+0j, y)
        for end in np.r_[points, t_match]:
            sol = solve_ivp(rhs, (start, end), z, method="DOP853",
                            rtol=rtol, atol=rtol*1e-3)
            if not sol.success:
                raise ArithmeticError(sol.message)
            z = sol.y[:, -1]
            start = end
        norm = np.linalg.norm(z)
        if not math.isfinite(norm) or norm == 0:
            raise ArithmeticError("degenerate pressure solution")
        return z, norm

    t0, t1 = data.x[0], data.x[-1]
    inner, a = shoot(t0, 1/(ell*data(t0)[1]))
    E, _, g = data(t1)[:3]
    outer, b = shoot(t1, g/(E*math.exp(t1)*k2))
    det = complex(np.linalg.det([inner, outer]))
    return det, abs(det)/a/b


def pressure_root(bg, seed_hz, rate_s_inv, *, ell=2, samples=32769, match=.44, rtol=2e-11):
    """Refine a positive-real-part frequency for a specified proper rate.

    Supply a scalar or increasing [enthalpy, rate_s_inv] rows.

    Complex secant in a 5% neighbourhood, checking both the normalized
    pressure mismatch and the final frequency correction. The secant uses
    the raw determinant so that trial-dependent norms do not shift its slope.
    """
    rate, knots = _proper_rate(bg, rate_s_inv)
    if (type(ell) is not int or not 2 <= ell <= 20 or type(samples) is not int
            or not 4097 <= samples <= 131073 or not 0.2 <= match <= 0.8
            or not 1e-12 <= rtol <= 1e-8):
        raise ValueError("invalid pressure integration controls")
    if (type(seed_hz) not in (float, int, complex) or not cmath.isfinite(seed_hz)
            or seed_hz.real <= 0):
        raise ValueError("finite positive-real-part seed required")
    interpolator, edges = _material(bg, samples)
    data = interpolator, np.unique(np.r_[edges, knots])
    t = math.log(match*bg.radius_km)
    if not data[0].x[0] < t < data[0].x[-1]:
        raise ValueError("match outside stellar model")

    def residual(hz):
        return _pressure_match(data, t, ell, rate, hz, rtol)

    x = complex(seed_hz)
    y = x + 1e-4*x.real
    a, _ = residual(x)
    for _ in range(16):
        b, mismatch = residual(y)
        if b == a:
            raise ArithmeticError("singular pressure secant")
        step = b*(y - x)/(b - a)
        if abs(step) < max(1e-7, 1e-9*y.real) and mismatch < 1e-7:
            return y
        x, a, y = y, b, y - step
        if not cmath.isfinite(y) or abs(y - seed_hz) > .05*seed_hz.real:
            raise ArithmeticError("pressure root left seed neighbourhood")
    raise ArithmeticError("unconverged pressure match")
