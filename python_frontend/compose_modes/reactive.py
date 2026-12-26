"""Single-channel reactions in the relativistic Cowling approximation.

Continue positive-frequency frozen roots locally with exp(-2 pi i f t).
All frequencies are cyclic Hz at infinity. nu is a proper-time rate in /s.
See docs/production/FINITE_REACTIONS.md for the independent work integral.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import root

from compose_eos.artifact import digest
from .buoyancy import _check, _transport, identify_stratified
from .stratified import _C, _advance, _coefficients, _response


def _inverse_change(hz, gap, ratio, lapse, rate):
    """1/chi_eff - 1/chi_frozen, with ratio = chi_eq / chi_frozen."""
    b = rate*lapse*ratio
    return gap*(b/(b-1j*math.tau*hz))


def _triples(a):
    return np.stack((a[:-1:2],a[1::2],a[2::2]),axis=1)


def _work(data, weight, x, ell, profile, k2, da):
    """Return Im(k^2) from the exact flux identity, finite inner BC included."""
    w,v = profile.T
    r,u,g,lam = (data[key][::2] for key in ("r","u","g","lam"))
    measure = (weight*x**ell)**2
    compression = k2*v+g/u*w
    work = measure*r*np.exp(-lam)*u*da[::2].imag*abs(compression)**2
    kinetic = measure*(abs(w)**2+ell*(ell+1)*abs(v)**2)
    inner = measure[0]*r[0]*math.exp(-lam[0])*abs(w[0])**2/ell

    def integral(a):
        return np.sum(.5*np.diff(r)*(a[:-1]+a[1:]))

    return float(-integral(work)/(integral(kinetic)+inner))


class _Problem:
    def __init__(self, bg, ell, gap, rate, n, match, response=None):
        knots,values = np.asarray(rate).T if isinstance(rate,list) else ([],None)
        if response is not None:
            knots = response.knots
        fields,data = _coefficients(bg,ell,gap,n,match,diagnostics=True,rate_knots=knots)
        (grid,self.i,self.bc,_),self.x,self.weight = fields
        self.data,self.ell = data,ell
        self.base = np.asarray(grid)
        self.slopes = (_triples(data["slopes"])*data["steps"][:,None,None]).reshape(-1,6)
        self.lapse = np.exp(data["phi"])
        self.ratio = 1-data["gap"]*data["chi"]
        self.matrix = response is not None
        if self.matrix:
            self.weights,self.poles = response.stages(data)
        else:
            self.rate = np.interp(data["h"],knots,values) if len(knots) else rate
        _check(np.all(self.ratio>0),"nonpositive sound-speed ratio")

    def shoot(self, hz, fraction, *, profile=False):
        _check(np.isfinite(hz) and hz.real>0,"left the positive-frequency domain")
        k2 = (math.tau*hz/_C)**2
        if self.matrix:
            from .matrix_response import inverse_change
            da = inverse_change(hz,self.weights,self.poles,self.lapse,fraction)
        else:
            da = _inverse_change(hz,self.data["gap"],self.ratio,self.lapse,fraction*self.rate)
        grid = (self.base+self.slopes*_triples(da).reshape(-1,1)).tolist()
        left,right = ([],[]) if profile else (None,None)
        w,v = _advance((1.,-1./self.ell),grid[:self.i],k2,1,trace=left)
        a,b = _advance((1.,self.bc/k2),grid[:self.i-1:-1],k2,-1,trace=right)
        lnorm,rnorm = math.hypot(abs(w),abs(v)),math.hypot(abs(a),abs(b))
        _check(math.isfinite(lnorm+rnorm) and min(lnorm,rnorm)>0,"singular displacement")
        residual = (w/lnorm)*(b/rnorm)-(v/lnorm)*(a/rnorm)
        _check(np.isfinite(residual),"nonfinite matching determinant")
        if not profile:
            return residual
        factor = np.vdot(right[-1],left[-1])/np.vdot(right[-1],right[-1])
        joined = np.vstack((left,factor*np.asarray(right[-2::-1])))
        vec = _transport(self.x,self.weight,joined,self.ell,2049)
        predicted = _work(self.data,self.weight,self.x,self.ell,joined,k2,da)
        return residual,vec,predicted/(2*(math.tau/_C)**2*hz.real)


def _solve(problem, seed, fraction):
    def residual(z):
        value = problem.shoot(complex(*z),fraction)
        return value.real,value.imag
    solution = root(residual,[seed.real,seed.imag],tol=2e-11,options={"maxfev":40})
    hz = complex(*solution.x)
    _check(solution.success,"complex root correction failed")
    _check(abs(hz-seed)<.20*seed.real,"reaction step too large")
    return hz


def _circle(problem,hz):
    # Positive real normalizations preserve the argument. Do not differentiate
    # the normalized determinant as a holomorphic function.
    radius = hz.real*.002
    values = np.array([problem.shoot(hz+radius*np.exp(1j*t),1.)
                       for t in math.tau*np.arange(24)/24])
    _check(np.min(abs(values))>1e-11,"near-zero contour sample")
    reports = []
    for stride in (2,1):
        a = values[::stride]
        steps = np.angle(np.roll(a,-1)/a)
        count = float(np.sum(steps)/math.tau)
        peak = float(max(abs(steps)))
        _check(peak<math.pi/2 and abs(count-1)<1e-6,"ambiguous local winding")
        reports.append(dict(samples=len(a),turns=count,max_step_rad=peak))
    return dict(radius_hz=radius,min_abs=float(np.min(abs(values))),checks=reports)


def _one(problem, seed, fraction, reference, audit):
    hz = _solve(problem,seed,fraction)
    det,vec,predicted = problem.shoot(hz,fraction,profile=True)
    overlap = float(abs(np.vdot(reference,vec)))
    scale = max(abs(hz.imag),abs(predicted))
    defect = abs(hz.imag-predicted)/scale if scale else 0.
    audit.update(real_hz=hz.real,imag_hz=hz.imag,matching=float(abs(det)),
                 overlap=overlap,work_imag_hz=predicted,work_relative_error=defect)
    _check(abs(det)<1e-9,"complex match")
    _check(overlap>.97,"kinetic continuation ambiguous")
    _check(hz.imag<=0 and predicted<=0 and defect<.001,"damping work balance")
    return hz,vec


def _path(problem, modes, steps, ledger):
    current = [(complex(m["frequency_hz"]),np.asarray(m["profile"])) for m in modes]
    for j in range(1,steps+1):
        fraction = j/steps
        rows = []
        ledger.append(dict(fraction=fraction,branches=rows))
        nxt = []
        for mode,(seed,ref) in zip(modes,current,strict=True):
            row = dict(frozen_label=mode["label"])
            rows.append(row)
            hz,vec = _one(problem,seed,fraction,ref,row)
            if j==steps:
                row["contour"] = _circle(problem,hz)
            nxt.append((hz,vec))
        for i,(val,vec) in enumerate(nxt):
            for k,(other,prev) in enumerate(current):
                if i!=k:
                    _check(abs(val-nxt[k][0])>.004*val.real,"overlapping root neighborhoods")
                    _check(abs(np.vdot(prev,vec))<rows[i]["overlap"]-.06,
                           "competing branch overlap")
        current = nxt
    return current


def continue_reactive(background, window_hz, *, inverse_gap, rate_s_inv, ell=2,
                      m=0, step_hz=2., base_intervals=2048, steps=2):
    """Trace 1..12 frozen roots in a window to a finite proper rate.

    A scalar or a piecewise-linear list of [h,nu] may be supplied. Output
    labels refer to frozen ancestors only. Any unresolved branch withholds
    the entire window. No continuation through the imaginary axis.
    """
    try:
        if isinstance(rate_s_inv,(list,tuple)) and any(
                isinstance(x,(bool,np.bool_)) for row in rate_s_inv for x in row):
            raise ValueError("boolean rate table entry")
        rate = _response(background,rate_s_inv)
    except (TypeError,ValueError) as ex:
        raise ValueError("invalid proper rate or (h,rate) table") from ex
    return _continue(background,window_hz,inverse_gap,rate,ell,m,step_hz,base_intervals,steps)


def _continue(background,window_hz,inverse_gap,rate,ell,m,step_hz,base_intervals,steps,
              response=None):
    if type(steps) is not int or not 1<=steps<=32:
        raise ValueError("require 1..32 coarse rate increments")
    seed = identify_stratified(background,window_hz,inverse_gap=inverse_gap,ell=ell,m=m,
                              step_hz=step_hz,base_intervals=base_intervals,keep_profiles=True)
    receipt = dict(schema="ns_cowling.reactive.v1",status="UNRESOLVED",reason=None,
                   convention="exp(-2pi i f t)",frequency_unit="Hz at infinity",
                   rate_s_inv=rate,rate_sha256=digest(rate),seed_window=seed,steps=steps,
                   paths=[],modes=[],completeness="NOT_CERTIFIED")
    if response is not None:
        del receipt["rate_s_inv"],receipt["rate_sha256"]
        receipt.update(schema="ns_cowling.matrix_reactions.v1",response=response.meta)
    modes = seed["modes"]
    try:
        _check(seed["status"]=="SIGNED_WINDOW_CHECKED",seed["reason"])
        _check(1<=len(modes)<=12,"require 1..12 resolved frozen seeds")
        results = []
        with np.errstate(over="raise",invalid="raise",divide="raise"):
            for multiplier,radius in ((1,.53),(2,.68)):
                n = multiplier*base_intervals
                p = _Problem(background,ell,seed["survey"]["inverse_gap"],rate,n,radius,response)
                ledger = []
                receipt["paths"].append(dict(intervals=len(p.base)//3,
                    match_radius_fraction=radius,samples=ledger))
                results.append(_path(p,modes,multiplier*steps,ledger))
        coarse,fine = [level["samples"] for level in receipt["paths"]]
        for lo,hi in zip(coarse,fine[1::2],strict=True):
            for left,right in zip(lo["branches"],hi["branches"],strict=True):
                a,b = [complex(z["real_hz"],z["imag_hz"]) for z in (left,right)]
                _check(abs(a-b)<=max(.0001,1e-5*b.real),"complex mesh drift")
                _check(abs(a.imag-b.imag)<=.001*abs(b.imag),"damping mesh drift")
        out = []
        for mode,(a,u),(b,v) in zip(modes,*results,strict=True):
            overlap = float(abs(np.vdot(u,v)))
            _check(overlap>.999,"complex profile drift")
            out.append(dict(frozen_label=mode["label"],signed_seed_order=mode["signed_order"],
                            frozen_hz=mode["frequency_hz"],real_hz=b.real,imag_hz=b.imag,
                            refinement_shift_hz=abs(a-b),imag_shift_hz=abs(a.imag-b.imag),
                            refinement_overlap=overlap))
        receipt.update(status="LOCAL_REACTION_PATH_CHECKED",modes=out)
    except (ArithmeticError,RuntimeError) as exc:
        receipt["reason"] = str(exc)
    finally:
        for row in modes:
            row.pop("profile",None)
    return receipt
