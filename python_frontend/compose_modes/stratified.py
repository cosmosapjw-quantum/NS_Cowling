"""Real finite-frequency Cowling modes with frozen composition.

A positive inverse_gap = c²/c_eq² - c²/c_ad² specifies stable stratification.
The supplied response is a constitutive input, never inferred from P(epsilon).
The equations and convergence checks are described in MODE_SUPPORT_20261226.md.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

from compose_eos.stellar_cowling import CowlingSettings
from compose_eos.stellar_cowling_native import NativeCowlingDVODE
from compose_eos.artifact import digest

_C = 299792.458


def _coefficients(bg, ell, gap, n, match, *, diagnostics=False, rate_knots=None):
    geometry = NativeCowlingDVODE(bg, CowlingSettings(ell=ell, surface_h=bg.surface_h),
                                 samples=4*n+1)
    end = geometry.surface_s
    # Uniform in log((s+a)/(s_end-s+b)), s²=h_start-h. Keep both singular
    # layers resolved. Canonical variables are W/r^(l+1), V/r^l.
    a = end * min(.001, geometry._values[0,0]/bg.radius_km)
    b = bg.surface_h/(2*end)
    edges = np.linspace(math.log(a/(end+b)), math.log((end+a)/b), n+1)
    cap = 1./geometry._values[4]
    if isinstance(gap, list):
        h, values = np.array(gap).T
        inside = (h > bg.surface_h) & (h < bg.h_start)
        knots = np.sqrt(bg.h_start-h[inside])
        # PCHIP is monotone within a geometry interval. Piecewise-linear
        # response extrema also occur at endpoints of the common partition.
        # Bound both independently, including unresolved narrow spikes.
        u = np.unique(np.r_[geometry.s,knots])
        cap = 1./geometry._pchip(u)[:,4]
        hu = bg.h_start-u**2
        hu[0],hu[-1] = bg.h_start,bg.surface_h
        hu[np.searchsorted(u,knots)] = h[inside]
        d = np.interp(hu,h,values)
        if (np.any(np.minimum(cap[1:],cap[:-1])-np.maximum(d[1:],d[:-1]) < 1)
                or np.any(1./geometry._pchip(knots)[:,4]-values[inside] < 1)):
            raise ValueError("causal bound unresolved on response interval")
        # End steps exactly at response knots. Reject unrepresentable steps.
        extra = np.log((knots+a)/(end-knots+b))
        edges = np.unique(np.r_[edges,extra])
        if np.any(np.diff(edges) < 1e-13):
            raise ValueError("response interval below grid precision")
    elif np.min(cap-gap) < 1:
        raise ValueError("acausal frozen response")
    if rate_knots is not None:
        # Union with composition knots. Integrate a complete step on each
        # side of a rate knot even when the rate is zero in a narrow shell.
        hr = np.asarray(rate_knots, dtype=float)
        hr = hr[(hr > bg.surface_h) & (hr < bg.h_start)]
        sr = np.sqrt(bg.h_start-hr)
        tr = np.log((sr+a)/(end-sr+b))
        edges = np.unique(np.r_[edges,tr])
        if len(np.unique(tr)) != len(hr) or np.any(np.diff(edges)<1e-13):
            raise ValueError("rate interval below grid precision")
    direct = getattr(bg.eos,"sound_speed2_grid",None)
    if direct is not None:
        # Resolve the original thermodynamic knots and both sides of the
        # gamma-law tail. Retain exact response edges if the two sets coincide.
        h0 = bg.eos.hnodes[0]
        hs = np.r_[bg.eos.hnodes,h0*(1-1e-7),h0*(1+1e-7)]
        sk = np.sqrt(bg.h_start-hs[(hs>bg.surface_h)&(hs<bg.h_start)])
        ts = np.log((sk+a)/(end-sk+b))
        j = np.clip(np.searchsorted(edges,ts),1,len(edges)-1)
        distinct = np.minimum(abs(ts-edges[j]),abs(ts-edges[j-1])) > 1e-10
        edges = np.unique(np.r_[edges,ts[distinct]])
    t = np.empty(2*len(edges)-1)
    t[::2] = edges
    t[1::2] = .5*(edges[1:]+edges[:-1])
    z = np.exp(t)
    s = ((end+b)*z-a)/(1+z)
    s[0],s[-1] = 0.,end
    if rate_knots is not None:
        ir = 2*np.searchsorted(edges,tr)
        s[ir] = sr
    if isinstance(gap, list):
        idx = 2*np.searchsorted(edges, extra)
        s[idx] = knots
        gap = np.interp(bg.h_start-s**2,h,values)
        gap[idx] = values[inside]
    r, phi, lam, g, chi = geometry._pchip(s).T
    if direct is not None:
        heval = bg.h_start-s*s
        heval[-1] = bg.surface_h
        chi = direct(heval)
    inv = 1./chi-gap
    if not (np.all(np.isfinite(inv)) and np.all(inv >= 1) and np.all(geometry._values[4] > 0)):
        raise ValueError("frozen sound speed must be positive and causal")
    if not (np.isfinite(r+phi+lam+g).all() and np.min(g)>0 and np.min(r)>0):
        raise ValueError("invalid geometry")
    dr = 2*s*(end+a+b)*z/(1+z)**2/g
    e = np.exp(lam)
    u = np.exp(lam-2*phi)*r
    coef = (dr*(inv*g-(ell+1)/r), -dr*ell*(ell+1)*e/r, dr*inv*u,
            -dr*e/r, dr*gap*g*g/u, dr*((2+gap)*g-ell/r))
    peak = np.max(np.exp(phi-lam)*g*np.sqrt(gap))*_C/(2*math.pi)
    i = int(np.argmin(np.abs(r[::2]/bg.radius_km-match)))
    if not 0 < i < len(edges)-1:
        raise ValueError("matching point")
    # Per-cell RK4 triples allow distinct step lengths on either side of a knot.
    rows = np.column_stack(coef)
    triples = np.stack([rows[:-1:2],rows[1::2],rows[2::2]],axis=1)
    triples *= np.diff(edges)[:,None,None]
    result = triples.reshape(-1,6).tolist(), 3*i, float(-g[-1]/u[-1]), float(peak)
    if not diagnostics:
        return result
    # Hydrostatic balance fixes (epsilon + P) up to an arbitrary constant
    # which cancels in a normalized kinetic product. Integrate in t using
    # the same cell endpoints and midpoints as the propagation.
    dlog = -(1+1/chi)*g*dr
    delta = np.diff(edges)*(dlog[:-1:2]+4*dlog[1::2]+dlog[2::2])/6
    log_weight = np.r_[0.,np.cumsum(delta)] + lam[::2]-phi[::2]
    fields = result, r[::2]/bg.radius_km, np.exp(.5*log_weight)
    if rate_knots is None:
        return fields
    # Linear perturbation of the coefficient matrix w.r.t. 1/chi_ad,
    # holding the equilibrium geometry and equilibrium chi fixed.
    zero = np.zeros_like(g)
    slopes = np.column_stack((dr*g,zero,dr*u,zero,-dr*g*g/u,-dr*g))
    enthalpy = bg.h_start-s*s
    enthalpy[0],enthalpy[-1] = bg.h_start,bg.surface_h
    enthalpy[ir] = hr
    return fields, dict(steps=np.diff(edges),slopes=slopes,h=enthalpy,r=r,
                        phi=phi,lam=lam,g=g,u=u,chi=chi,gap=np.broadcast_to(gap,r.shape))



def _advance(y, grid, k2, direction, *, trace=None):
    w, v = y
    sign = direction
    if trace is not None:
        trace.append((w,v))
    for i in range(0, len(grid), 3):
        a,b,c,d,e,f = grid[i]
        k = sign*(a*w+(b+c*k2)*v)
        l = sign*((d+e/k2)*w+f*v)
        a,b,c,d,e,f = grid[i+1]
        B, D = b+c*k2, d+e/k2
        w1, v1 = w+.5*k, v+.5*l
        k1 = sign*(a*w1+B*v1)
        l1 = sign*(D*w1+f*v1)
        w2, v2 = w+.5*k1, v+.5*l1
        k2w = sign*(a*w2+B*v2)
        l2 = sign*(D*w2+f*v2)
        a,b,c,d,e,f = grid[i+2]
        w3, v3 = w+k2w, v+l2
        w += (k+2*(k1+k2w)+sign*(a*w3+(b+c*k2)*v3))/6
        v += (l+2*(l1+l2)+sign*((d+e/k2)*w3+f*v3))/6
        if trace is not None:
            trace.append((w,v))
    return w,v


def _shoot(bg, ell, gap, n, match):
    grid,i,bc,peak = _coefficients(bg, ell, gap, n, match)
    left, right = grid[:i], grid[:i-1:-1]

    def determinant(hz):
        k2 = (2*math.pi*hz/_C)**2
        with np.errstate(all="raise", under="ignore"):
            w,v = _advance((1.,-1./ell), left, k2, 1)
            x,y = _advance((1.,bc/k2), right, k2, -1)
            result = (w*y-x*v)/(np.hypot(w,v)*np.hypot(x,y))
        if not np.isfinite(result).all():
            raise ArithmeticError("nonfinite determinant")
        return result

    return determinant, peak, len(grid)//3


def _response(bg, gap):
    if type(gap) in (int, float):
        if math.isfinite(gap) and gap >= 0:
            return float(gap)
    else:
        table = np.asarray(gap)
        if (table.ndim == 2 and table.shape[1] == 2 and 2 <= len(table) <= 8192 and
                table.dtype.kind in "iuf" and np.isfinite(table).all() and
                np.all(table[1:,0] > table[:-1,0]) and np.min(table[:,1]) >= 0 and
                table[0,0] <= bg.surface_h and table[-1,0] >= bg.h_start):
            return table.astype(float).tolist()
    raise ValueError("inverse_gap requires a nonnegative constant or an increasing (h, gap) table")


def _scan(bg, ell, gap, n, match, frequencies):
    det, peak, cells = _shoot(bg, ell, gap, n, match)
    y = det(frequencies)
    indices = np.flatnonzero(np.signbit(y[1:]) != np.signbit(y[:-1]))
    if np.any(y == 0):
        raise ArithmeticError("root on a grid point, offset the scan window")
    if len(indices) > 64:
        raise ArithmeticError("too many brackets, subdivide the window")
    roots = []
    for i in indices:
        lo,hi = frequencies[i:i+2].tolist()
        f = brentq(det, lo, hi, xtol=1e-10)
        residual = float(abs(det(f)))
        if residual > 1e-7:
            raise ArithmeticError("matching residual")
        roots.append(dict(bracket_hz=[lo,hi], frequency_hz=f, matching=residual))
    return dict(intervals=cells, match_radius_fraction=match, sample_count=len(frequencies),
                determinant_sha256=digest(y.tolist()), peak_buoyancy_hz=float(peak), trials=roots)


def survey_stratified(background, window_hz, *, inverse_gap, ell=2, m=0, step_hz=5.,
                      base_intervals=2048):
    """Find local candidates on a smooth, spherical, stably stratified star.

    inverse_gap is a constant or a piecewise-linear table of (enthalpy, gap).
    Frequency is cyclic Hz at infinity. Sub-buoyancy frequencies alone do
    not determine g order. Numerical failures keep only diagnostic trials.
    """
    bg = background
    if (type(ell) is not int or not 2 <= ell <= 20 or type(m) is not int or abs(m)>ell):
        raise ValueError("require integer ell=2..20 and |m|<=ell")
    if (getattr(bg,"interfaces",[]) or not 0 < bg.surface_h < bg.h_start or
            not 0 < 2*bg.mass_geom_km < bg.radius_km):
        raise ValueError("require a smooth TOV background")
    if type(base_intervals) is not int or base_intervals not in (2048,4096,8192,16384):
        raise ValueError("base_intervals must be 2048, 4096, 8192 or 16384")
    gap = _response(bg,inverse_gap)
    lo,hi = window_hz
    if (not all(type(x) in (int,float) and math.isfinite(x) and x>0 for x in (lo,hi,step_hz))
            or lo >= hi or (hi-lo)/step_hz > 1024):
        raise ValueError("require a positive Hz window and step, at most 1024 initial intervals")
    count = max(4, math.ceil((hi-lo)/step_hz))
    scans = []
    out = dict(schema="ns_cowling.frozen_composition.v1", frequency_unit="Hz", ell=ell, m=m,
               status="UNRESOLVED", reason=None, completeness="NOT_CERTIFIED", modes=[], scans=scans,
               response_sha256=digest(gap), inverse_gap=gap, initial_step_hz=step_hz, seed=None,
               base_intervals=base_intervals,
               window_hz=[lo,hi], azimuthal_degeneracy=2*ell+1, background=dict(
                   surface_h=bg.surface_h, h_start=bg.h_start, mass_geom_km=bg.mass_geom_km,
                   radius_km=bg.radius_km))
    try:
        for n,match,points in [(base_intervals,.53,count+1),(2*base_intervals,.68,2*count+1)]:
            scans.append(_scan(bg,ell,gap,n,match,np.linspace(lo,hi,points)))
        coarse,fine = [s["trials"] for s in scans]
        if len(coarse) != len(fine):
            raise ArithmeticError("bracket count changed under refinement")
        modes = []
        for trial in fine:
            f = trial["frequency_hz"]
            tol = max(.0001,1e-5*f)
            near = [q for q in coarse if abs(q["frequency_hz"]-f) <= tol]
            if len(near) != 1 or any(abs(row["frequency_hz"]-f) <= 2*tol for row in modes):
                raise ArithmeticError("ambiguous or unconverged roots")
            below = all(f < q["peak_buoyancy_hz"] for q in scans)
            modes.append(dict(**trial, refinement_shift_hz=abs(near[0]["frequency_hz"]-f),
                              identity="BUOYANCY_CANDIDATE" if below else "UNASSIGNED",
                              order=None, label=None))
        out.update(modes=modes, status="FINITE_WINDOW_EVALUATED")
    except (RuntimeError, ArithmeticError) as exc:
        out.update(reason=str(exc))
    return out
