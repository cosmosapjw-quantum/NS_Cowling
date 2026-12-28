"""Cowling work, complex rate sensitivity and finite frequency differences.

Restricted to a smooth background, one fixed material grid, and the
positive measure interpolation of [h,D1,D2,b1,b2]. Frequencies passed to
the solver are cyclic Hz. All response formulas below use rad/s at infinity.
"""
from copy import copy
from dataclasses import dataclass
import math

import numpy as np

from compose_modes.matrix_response import _Spectrum, inverse_change
from compose_modes.reactive import _Problem, _solve, _triples
from compose_modes.stratified import _C, _advance


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def variance(weight, rates, omega):
    """Decompose the complex variance over radius, parent knot and pole."""
    q, rates = np.asarray(weight, float), np.asarray(rates, float)
    if (q.ndim != 2 or q.shape != rates.shape or q.shape[1] != 4
            or not np.isfinite(omega) or omega.real <= 0 or omega.imag > 0
            or not np.isfinite(q).all() or not np.isfinite(rates).all()
            or np.any(q < 0) or np.any(rates < 0) or not 0 < q.sum() < math.inf):
        raise ValueError("expected a positive finite measure and a damped frequency")
    p = q.reshape(-1, 2, 2)/q.sum()
    t = (rates/(rates-1j*omega)).reshape(p.shape)
    parents = p.sum(axis=2)
    radius = parents.sum(axis=1)
    means = np.zeros_like(parents, complex)
    shell = np.zeros_like(radius, complex)
    np.divide((p*t).sum(axis=2), parents, out=means, where=parents > 0)
    np.divide((parents*means).sum(axis=1), radius, out=shell, where=radius > 0)
    mean = (p*t).sum()
    intrinsic = np.sum(p*abs(t-means[..., None])**2)
    interpolation = np.sum(parents*abs(means-shell[:, None])**2)
    radial = np.sum(radius*abs(shell-mean)**2)
    correction = -omega.imag/omega.real*mean.imag
    total = intrinsic+interpolation+radial
    require(abs(total-(mean.real+correction-abs(mean)**2)) < 2e-14,
            "complex variance identity")
    return dict(intrinsic=float(intrinsic), interpolation=float(interpolation),
                radial=float(radial), total=float(total), correction=float(correction),
                mean=[float(mean.real), float(mean.imag)])


@dataclass
class Mode:
    model: object
    omega: complex
    w: np.ndarray
    v: np.ndarray
    X: np.ndarray
    rates: np.ndarray
    residual: float
    overlap: float
    vector: np.ndarray


def inertia(a, b):
    """Unconjugated inertia in the two-solution identity."""
    g = a.model
    require(b.model is g, "different background or frozen response")
    return (np.sum(g.Q*g.M*(a.w*b.w+g.ell*(g.ell+1)*a.v*b.v))
            + g.F[0]*a.w[0]*b.w[0]/g.ell)


def _midpoints(grid, k2, ends):
    # Cubic Hermite at the RK midpoint. Slopes already include the cell width.
    def slopes(rows, pair):
        a, b, c, d, e, f = rows.T
        w, v = pair.T
        return np.column_stack((a*w+(b+c*k2)*v, (d+e/k2)*w+f*v))

    first = slopes(grid[::3], ends[:-1])
    last = slopes(grid[2::3], ends[1:])
    full = np.empty((2*len(ends)-1, 2), complex)
    full[::2] = ends
    full[1::2] = (ends[:-1]+ends[1:])/2+(first-last)/8
    return full.T


class Model:
    """Cache geometry once. Vary the two proper rates together at each knot."""
    def __init__(self, bg, table, intervals, *, ell=2, match=.68):
        spectrum = _Spectrum(bg, table, "measure")
        p = _Problem(bg, ell, spectrum.gap, None, intervals, match, spectrum)
        self.ell, self.p = ell, p
        h = p.data["h"]
        j = np.clip(np.searchsorted(spectrum.knots, h, side="right"), 1, len(table)-1)
        self.parent = np.column_stack((j-1, j-1, j, j))
        self.size = len(table)
        d = p.data
        r, lam, phi, u = (d[k] for k in ("r", "lam", "phi", "u"))
        dr = d["slopes"][:, 2]/u
        dt = d["steps"]
        Q = np.zeros_like(r)
        Q[:-1:2] += dt/6
        Q[1::2] = dt*(2/3)
        Q[2::2] += dt/6
        self.Q = Q*dr
        # Rebuild the same enthalpy density weight including midpoints.
        a, b, c = _triples(-(1+1/d["chi"])*d["g"]*dr).T
        log_ep = np.zeros_like(r)
        log_ep[2::2] = np.cumsum(dt*(a+4*b+c)/6)
        log_ep[1::2] = log_ep[:-1:2]+dt*(5*a+8*b-c)/24
        weight2 = np.exp(log_ep+lam-phi)
        self.M = weight2*(r/bg.radius_km)**(2*ell)
        self.F = self.M*r*np.exp(-lam)
        self.U = u
        require(np.allclose(self.M[::2], (p.weight*p.x**ell)**2, rtol=1e-12, atol=0.)
                and np.all(self.Q >= 0), "quadrature geometry mismatch")
        self.D = p.weights
        self.B = p.poles*p.lapse[:, None]
        self.A = self.Q*self.F*u
        # Proportional to dV (epsilon+P) exp(2 Phi) D b_proper, not a count.
        mass = self.Q*weight2*np.exp(2*phi)*r*r
        budget = self.gather(mass[:, None]*self.D*self.B)
        require(np.isfinite(budget).all() and budget.sum() > 0, "empty kinetic support")
        self.budget = budget/budget.sum()

    def gather(self, array):
        """Assign the four atoms to their two parent knots at every radius."""
        out = np.zeros(self.size, dtype=array.dtype)
        np.add.at(out, self.parent.ravel(), array.ravel())
        return out

    def solve(self, seed_hz, scale, reference=None):
        if reference is not None and reference.model is not self:
            raise ValueError("incompatible branch reference")
        scale = np.asarray(scale, float)
        if (scale.shape != (self.size,) or not np.isfinite(scale).all()
                or np.any(scale <= 0)):
            raise ValueError("expected one positive multiplier per material knot")
        p = copy(self.p)
        p.poles = p.poles*scale[self.parent]
        hz = _solve(p, seed_hz, 1.)
        require(hz.imag < 0 and abs(hz-seed_hz) < .002*seed_hz.real, "local mode lost")
        det, vec, predicted = p.shoot(hz, 1., profile=True)
        overlap = 1. if reference is None else float(abs(np.vdot(reference.vector, vec)))
        require(abs(det) < 1e-9 and overlap > .999 and abs(predicted/hz.imag-1) < .001,
                "matching, overlap or endpoint work failed")
        # Recover the original matched displacement before resampling for overlap.
        om = math.tau*hz
        k2 = (om/_C)**2
        da = inverse_change(hz, p.weights, p.poles, p.lapse)
        grid = p.base+p.slopes*_triples(da).reshape(-1, 1)
        rows = grid.tolist()
        left, right = [], []
        _advance((1., -1./self.ell), rows[:p.i], k2, 1, trace=left)
        _advance((1., p.bc/k2), rows[:p.i-1:-1], k2, -1, trace=right)
        factor = np.vdot(right[-1], left[-1])/np.vdot(right[-1], right[-1])
        ends = np.vstack((left, factor*np.asarray(right[-2::-1])))
        w, v = _midpoints(grid, k2, ends)
        X = k2*v+p.data["g"]/self.U*w
        return Mode(self, om, w, v, X, p.poles*p.lapse[:, None], float(abs(det)), overlap, vec)


def work(a):
    g = a.model
    q = (g.A*abs(a.X)**2)[:, None]*g.D
    B, om = a.rates, a.omega
    kinetic = _norm(a)
    loss = g.gather(q*B/abs(B-1j*om)**2)*(_C**2/(2*kinetic))
    require(np.all(loss >= 0) and np.isfinite(loss).all() and loss.sum() > 0,
            "invalid work measure")
    return loss, variance(q, B, om)


def shift(a, b, *, tangent=False):
    """Return additive complex angular frequency shifts at the parent knots.

    With tangent=True return the derivative per knot wrt common log rate.
    Otherwise attribute the finite shift from a to b, including mode changes.
    """
    g = a.model
    I = inertia(a, b)
    if tangent and a is not b:
        raise ValueError("the differential requires a single state")
    om = (a.omega+b.omega)/2
    cross = ((g.A*a.X*b.X)[:, None]*g.D /
             ((a.rates-1j*a.omega)*(b.rates-1j*b.omega)))
    dispersive = 1j*cross*((a.rates+b.rates)/2)
    den = 2*om*I/_C**2+dispersive.sum()
    scale = (2*abs(om)/_C**2*math.sqrt(abs(_norm(a)*_norm(b)))
             + np.sum(abs(dispersive)))
    require(np.isfinite(den) and abs(den) > 1e-8*scale, "ill-conditioned response")
    diff = a.rates if tangent else b.rates-a.rates
    value = (1j*om/den)*g.gather(cross*diff)
    require(np.isfinite(value).all(), "nonfinite pole shift")
    return value, float(abs(den)/scale)


def _norm(a):
    g = a.model
    return (np.sum(g.Q*g.M*(abs(a.w)**2+g.ell*(g.ell+1)*abs(a.v)**2))
            + g.F[0]*abs(a.w[0])**2/g.ell)
