"""Oriented radial nodes, endpoint phase counts and kinetic transport.

Applies to the real smooth spherical Cowling problem only. A fixed positive
cutoff replaces the vacuum endpoint. See SIGNED_ORDERS_20261226.md.
"""
from __future__ import annotations

import math

import numpy as np

from compose_eos.artifact import digest
from .stratified import _C, _advance, _coefficients, survey_stratified

_LEVELS = ((1, .53), (2, .68))


def _check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def _angle(y, scale):
    w,v = y.T
    size = np.hypot(w,scale*v)
    _check(np.all(np.isfinite(size)) and np.min(size)>0, "singular displacement line")
    phase = np.unwrap(np.arctan2(-scale*v,w))
    step = float(np.max(abs(np.diff(phase))))
    _check(step < math.pi/2, "phase underresolved")
    return phase,step


def _legs(coeff, ell, hz):
    grid,i,bc,peak = coeff
    k2 = (math.tau*hz/_C)**2
    left, right = [], []
    _advance((1.,-1./ell),grid[:i],k2,1,trace=left)
    _advance((1.,bc/k2),grid[:i-1:-1],k2,-1,trace=right)
    u,v = np.asarray(left),np.asarray(right)
    # A positive diagonal rescaling improves angular resolution of g modes
    # without changing the sign or number of oriented crossings.
    # Combine the angular scale with the free-surface ratio of w to v.
    # This preserves winding at a crossing even for high radial orders.
    scale = math.sqrt(ell*(ell+1) + k2/abs(bc)) * hz/max(peak,hz)
    a,da = _angle(u,scale)
    b,db = _angle(v,scale)
    return u,v,(a[-1]-b[-1])/math.pi,max(da,db)


def _endpoints(coeff, ell, bounds):
    rows = []
    for hz in bounds:
        _,_,phase,step = _legs(coeff,ell,hz)
        rows.append(dict(frequency_hz=hz,phase_pi=float(phase),max_step_rad=step))
    lo,hi = (q["phase_pi"] for q in rows)
    _check(lo < hi and all(abs(x-round(x))>1e-7 for x in (lo,hi)),
           "endpoint phase ambiguous or decreasing")
    _check(hi-lo < 66, "subdivide dense spectrum")
    return rows,list(range(math.ceil(lo),math.floor(hi)+1))


def _order(profile):
    # Axes (W,-V), going outward. At W=0, sign(W' V) is the oriented
    # crossing sign. Linear interpolation is used only to locate V there.
    w,v = profile.T
    nonzero = np.flatnonzero(w)
    _check(len(nonzero)>1 and nonzero[0]==0 and nonzero[-1]==len(w)-1,
           "ambiguous endpoint node")
    _check(np.max(np.diff(nonzero))<=2,"unresolved radial zeros")
    signs = np.signbit(w[nonzero])
    crossings = np.flatnonzero(signs[1:] != signs[:-1])
    p,g = 0,0
    for j in crossings:
        i,k = nonzero[j],nonzero[j+1]
        _check(v[i]*v[k]>0,"competing radial and tangential zeros")
        if (w[k]-w[i])*v[i] > 0:
            p += 1
        else:
            g += 1
    _check(len(w)-len(nonzero)==sum(nonzero[j+1]-nonzero[j]-1 for j in crossings),
           "nontransverse radial zero")
    return p,g


def _transport(x, weight, profile, ell, size):
    # Pull back both components of the kinetic form to x=r/R. The star's
    # constant normalization and overall phase have no physical significance.
    _check(np.all(np.diff(x)>0) and x[0]>0 and abs(x[-1]-1)<1e-6,
           "radial coordinates")
    w,v = profile.T
    factor = weight*x**ell
    u = .5*(1-np.cos(np.linspace(0,math.pi,size)))
    jac = np.diff(u)
    measure = np.sqrt(.5*(np.r_[jac,0]+np.r_[0,jac]))
    def sample(q):
        return measure*np.interp(u,x,q*factor,left=0.)
    vec = np.r_[sample(w),math.sqrt(ell*(ell+1))*sample(v)]
    norm = np.linalg.norm(vec)
    _check(np.isfinite(norm) and norm>0,"invalid kinetic norm")
    return vec/norm


def _profile(fields,ell,hz,expected):
    coeff,x,weight = fields
    left,right,phase,step = _legs(coeff,ell,hz)
    _check(abs(phase-expected)<1e-5, "root phase disagrees with window index")
    factor = np.dot(left[-1],right[-1])/np.dot(right[-1],right[-1])
    join = np.linalg.norm(left[-1]-factor*right[-1])/np.linalg.norm(left[-1])
    _check(np.isfinite(join) and join<1e-7, "profile match")
    full = np.vstack([left,factor*right[-2::-1]])
    p,g = _order(full)
    _check(p-g==expected,"oriented radial nodes disagree with phase")
    vector = _transport(x,weight,full,ell,2049)
    return dict(phase_pi=float(phase),max_step_rad=step,p_nodes=p,g_nodes=g,
                join=float(join)),vector


def _level(bg,ell,gap,n,match,scan,window):
    fields = _coefficients(bg,ell,gap,n,match,diagnostics=True)
    ends,orders = _endpoints(fields[0],ell,window)
    _check(len(orders)==len(scan["trials"]), "endpoint phase exposes missed roots")
    rows,vecs = [],[]
    for expected,trial in zip(orders,scan["trials"]):
        row,vector = _profile(fields,ell,trial["frequency_hz"],expected)
        rows.append(row)
        vecs.append(vector)
    gram = np.asarray(vecs) @ np.asarray(vecs).T if vecs else np.empty((0,0))
    defect = float(np.max(np.abs(gram-np.eye(len(rows))),initial=0.))
    _check(defect < .002,"kinetic orthogonality")
    return dict(orders=orders,edges=ends,checks=rows,gram_defect=defect),vecs


def identify_stratified(background, window_hz, *, inverse_gap, ell=2, m=0,
                        step_hz=5., keep_profiles=False, base_intervals=2048):
    """Cross-check finite-window roots with oriented nodes and a phase count.

    The signed order is the generalized Cowling index. Mixed character and
    continuation along a sequence of stars are separate questions.
    """
    if type(keep_profiles) is not bool:
        raise ValueError("keep_profiles")
    base = survey_stratified(background,window_hz,inverse_gap=inverse_gap,
                             ell=ell,m=m,step_hz=step_hz,base_intervals=base_intervals)
    out = dict(schema="ns_cowling.signed_orders.v1",status="UNRESOLVED",reason=base["reason"],
               survey=base,levels=[],modes=[],completeness="NOT_CERTIFIED",
               comparison_space="kinetic_x_r_over_R_lobatto_2049")
    if base["status"]!="FINITE_WINDOW_EVALUATED":
        return out
    try:
        vectors = []
        for (factor,match),scan in zip(_LEVELS,base["scans"],strict=True):
            report,vecs = _level(background,ell,base["inverse_gap"],base_intervals*factor,match,scan,base["window_hz"])
            out["levels"].append(report)
            vectors.append(vecs)
        a,b = out["levels"]
        _check(a["orders"]==b["orders"],"endpoint phase count changed")
        modes = []
        for i,(order,trial) in enumerate(zip(b["orders"],base["modes"],strict=True)):
            first,last = a["checks"][i],b["checks"][i]
            _check(all(first[k]==last[k] for k in ("p_nodes","g_nodes")),"node drift")
            vector = vectors[1][i]
            ov = float(abs(vectors[0][i] @ vector))
            _check(ov >= .999,"eigenfunction drift")
            row = dict(frequency_hz=trial["frequency_hz"],shift_hz=trial["refinement_shift_hz"],
                       signed_order=order,label="f" if order==0 else f"p{order}" if order>0 else f"g{-order}",
                       p_nodes=last["p_nodes"],g_nodes=last["g_nodes"],
                       mixed_nodes=bool(last["p_nodes"] and last["g_nodes"]),
                       refinement_overlap=ov,profile_sha256=digest(vector.tolist()))
            if keep_profiles:
                row["profile"] = vector.tolist()
            modes.append(row)
        out.update(status="SIGNED_WINDOW_CHECKED",modes=modes)
    except (ArithmeticError,RuntimeError) as exc:
        out["reason"] = str(exc)
    return out



def _pair(first,second,ell,min_overlap,margin,max_relative_step):
    from .continuation import assign_step
    from .mode_identity import ModeSample

    def samples(receipt):
        return [ModeSample(row["label"],"polar",ell,math.tau*row["frequency_hz"],
                           math.tau*row["shift_hz"],"LOCAL_ROOT_VALIDATED",row["profile"],
                           multiplicity=None,provenance=dict(local_rank_one_indicator=True,
                           comparison_space=receipt["comparison_space"]))
                for row in receipt["modes"]]

    a,b = samples(first),samples(second)
    args = dict(min_overlap=min_overlap,margin=margin,max_relative_step=max_relative_step)
    forward = assign_step(a,b,**args)
    reverse = assign_step(b,a,**args)
    issues = [q["kind"] for report in (forward,reverse) for q in report.ambiguities]
    pairs = [{k:v[k] for k in ("previous","current","overlap","relative_step","margin")}
             for v in forward.assignments]
    if {(p["previous"],p["current"]) for p in pairs} != {
            (p["current"],p["previous"]) for p in reverse.assignments}:
        issues.append("DIRECTION_DISAGREEMENT")
    if any(p["previous"]!=p["current"] for p in pairs):
        issues.append("PROFILE_AND_SIGNED_ORDER_DISAGREE")
    if not a or len(pairs)!=len(a) or len(a)!=len(b):
        issues.append("CHANGED_OR_INCOMPLETE_WINDOW")
    return dict(pairs=pairs,issues=sorted(set(issues)))


def track_stratified(samples, window_hz, *, ell=2, m=0, step_hz=5., min_overlap=.9,
                     margin=.06, max_relative_step=.2, base_intervals=2048):
    """Follow a sequence of (parameter, native star, inverse_gap) triples.

    Compare every adjacent pair in both directions and repeat over every
    second point without recomputing eigenmodes. An ambiguous edge prevents
    any whole-path assignment. Only a fixed window and one angular sector
    per run are allowed. Do not combine distinct constitutive models.
    """
    path = list(samples)
    if not 3<=len(path)<=65 or len(path)%2==0:
        raise ValueError("use 3..65 points with a midpoint per coarse interval")
    params = [q[0] for q in path]
    if (not all(type(x) in (float,int) and math.isfinite(x) for x in params)
            or not (all(v>u for u,v in zip(params,params[1:])) or
                    all(v<u for u,v in zip(params,params[1:])))):
        raise ValueError("strictly monotone finite path required")
    if (not all(type(x) in (float,int) for x in (min_overlap,margin,max_relative_step))
            or not 0<min_overlap<=1 or not 0<margin<1 or not 0<max_relative_step<=2):
        raise ValueError("overlap, margin or frequency-step control")
    levels = []
    out = dict(schema="ns_cowling.stratified_path.v1",status="UNRESOLVED",parameters=params,
               samples=levels,edges=[],branches=[],completeness="NOT_CERTIFIED",
               controls=dict(ell=ell,m=m,window_hz=list(window_hz),step_hz=step_hz,
                             base_intervals=base_intervals,
                             min_overlap=min_overlap,margin=margin,max_relative_step=max_relative_step))
    seen = set()
    for _,star,gap in path:
        receipt = identify_stratified(star,window_hz,inverse_gap=gap,ell=ell,m=m,
                                      step_hz=step_hz,keep_profiles=True,base_intervals=base_intervals)
        token = digest(dict(background=receipt["survey"]["background"],
                            response=receipt["survey"]["response_sha256"]))
        receipt["state_sha256"] = token
        levels.append(receipt)
        if token in seen:
            out["reason"] = "repeated physical state, parameter drift unverified"
            break
        seen.add(token)
        if receipt["status"]!="SIGNED_WINDOW_CHECKED" or not 1<=len(receipt["modes"])<=32:
            out["reason"] = receipt["reason"] or "need 1..32 resolved roots per window"
            break
    else:
        for stride in (1,2):
            for i in range(0,len(path)-stride,stride):
                report = _pair(levels[i],levels[i+stride],ell,min_overlap,margin,max_relative_step)
                out["edges"].append(dict(start=i,end=i+stride,**report))
        if any(e["issues"] for e in out["edges"]):
            out["reason"] = "ambiguous kinetic continuation"
        else:
            out.update(status="LOCAL_PATH_CHECKED",reason=None)
            for mode in levels[0]["modes"]:
                label = mode["label"]
                freq = [next(q["frequency_hz"] for q in level["modes"] if q["label"]==label)
                        for level in levels]
                overlaps = [p["overlap"] for edge in out["edges"] for p in edge["pairs"]
                            if p["previous"]==label]
                out["branches"].append(dict(label=label,frequency_hz=freq,
                                            min_overlap=min(overlaps)))
    for level in levels:
        for row in level["modes"]:
            row.pop("profile",None)
    return out
