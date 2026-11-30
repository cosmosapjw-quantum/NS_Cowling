"""N06 finite-window candidate discovery; no spectrum-completeness claim.

All physical sharp determinants and Brent iterations stay in native Fortran.
Python schedules finite samples, records coverage and independent diagnostics.
Legacy scan/branch APIs remain compatibility paths.
"""
import math
import numpy as np
from scipy.optimize import brentq

GATE=1e-5
MAX_POINTS=2048
MAX_POLISH_SHOTS=130
SLOPE_STEPS_HZ=(.02,.1,.5)

class RootContractError(ValueError):
    pass

def _positive(x):
    return not isinstance(x,(bool,np.bool_)) and isinstance(x,(int,float,np.integer,np.floating)) and math.isfinite(float(x)) and x>0

def _window(window_hz,unit):
    if unit!="Hz":raise RootContractError("frequency_unit must be explicitly Hz; convert omega or sigma first")
    if len(window_hz)!=2 or not all(_positive(x) for x in window_hz) or not window_hz[0]<window_hz[1]:
        raise RootContractError("finite ordered positive window required")
    return tuple(map(float,window_hz))

def sample_grid(window_hz,initial_step_hz,*,frequency_unit,max_points=MAX_POINTS):
    lo,hi=_window(window_hz,frequency_unit)
    if not _positive(initial_step_hz) or type(max_points) is not int or not 2<=max_points<=MAX_POINTS:
        raise RootContractError("positive grid spacing and bounded point count required")
    ratio=(hi-lo)/initial_step_hz
    if not math.isfinite(ratio) or ratio>max_points-1:
        raise RootContractError("initial grid exceeds budget")
    n=max(1,math.ceil(ratio))
    grid=np.linspace(lo,hi,n+1)
    if np.any(np.diff(grid)<=0):raise RootContractError("unresolved binary64 frequency grid")
    return grid

def classify_samples(samples):
    """Exactly one record per adjacent interval, plus exact sampled zeros.

    Equal signs never imply root-free; same-sign valleys are explicit suspects.
    Nonfinite/failure samples are never converted into numerical zeros.
    """
    fs=[float(x["frequency_hz"]) for x in samples]
    if len(fs)<2 or any(not _positive(x) for x in fs) or any(b<=a for a,b in zip(fs,fs[1:])):
        raise RootContractError("strictly increasing finite sample coordinates required")
    v=[]
    for x in samples:
        z=x.get("determinant")
        v.append(float(z) if x.get("status")==0 and z is not None and np.isfinite(z) else None)
    intervals=[];brackets=[];zero=[];valleys=[]
    for i,(a,b) in enumerate(zip(v,v[1:])):
        interval=[fs[i],fs[i+1]]
        if a is None or b is None: status="FAILED_SAMPLE_INTERVAL"
        elif a==0 or b==0:status="SAMPLED_ZERO_BOUNDARY"
        elif np.signbit(a)!=np.signbit(b):
            status="SIGN_CHANGE_CANDIDATE";brackets.append(interval)
        else:status="NO_SIGN_CHANGE_OBSERVED"
        intervals.append(dict(interval_hz=interval,status=status))
    i=0
    while i<len(v):
        if v[i]!=0:
            i+=1;continue
        j=i
        while j+1<len(v) and v[j+1]==0:j+=1
        zero.append(dict(interval_hz=[fs[i],fs[j]],status="SAMPLED_ZERO_CANDIDATE" if i==j else "NUMERICALLY_UNRESOLVED_ZERO_PLATEAU"))
        i=j+1
    for i in range(1,len(v)-1):
        a,b,c=v[i-1:i+2]
        if any(x is None or x==0 for x in (a,b,c)):continue
        if np.signbit(a)==np.signbit(b)==np.signbit(c) and abs(b)<min(abs(a),abs(c)) and abs(b)<=.25*min(abs(a),abs(c)):
            valleys.append(dict(interval_hz=[fs[i-1],fs[i+1]],sample_hz=fs[i],residual=b,
                                status="NUMERICALLY_UNRESOLVED_SAME_SIGN_VALLEY"))
    return dict(intervals=intervals,brackets_hz=brackets,exact_zero_candidates=zero,same_sign_valleys=valleys)

def scan_window(batch,window_hz,*,frequency_unit,initial_step_hz=50.,refinement_levels=2,max_points=MAX_POINTS):
    """Nested dyadic whole-window scan; only new coordinates are evaluated.

    Deterministic budget: never partially complete an unrecorded level.
    A failed shot is retained rather than bridged. Native batches <=512.
    """
    if type(refinement_levels) is not int or not 0<=refinement_levels<=6:
        raise RootContractError("refinement_levels must be 0..6")
    grid=sample_grid(window_hz,initial_step_hz,frequency_unit=frequency_unit,max_points=max_points)
    rows={};levels=[];budget_exhausted=False
    for level in range(refinement_levels+1):
        pending=[float(x) for x in grid if float(x) not in rows]
        if len(rows)+len(pending)>max_points:
            budget_exhausted=True;break
        for start in range(0,len(pending),512):
            f=np.array(pending[start:start+512],dtype=float)
            try:
                got=batch(f)
            except (ValueError,RuntimeError) as exc:
                got=[dict(frequency_hz=float(x),status=-1,determinant=None,reason=str(exc)) for x in f]
            if len(got)!=len(f):raise RootContractError("incomplete batch response")
            for x,row in zip(f,got):
                if row["frequency_hz"]!=x:raise RootContractError("batch frequency identity mismatch")
                item=dict(row)
                z=item.get("determinant")
                if item.get("status")!=0 or z is None or not np.isfinite(z):
                    item["determinant"]=None
                    if item.get("status")==0:item["status"]=-2
                rows[float(x)]=item
        ordered=[rows[x] for x in sorted(rows)]
        classes=classify_samples(ordered)
        levels.append(dict(level=level,unique_scan_points=len(rows),new_points=len(pending),
                           brackets_hz=classes["brackets_hz"],exact_zero_candidates=classes["exact_zero_candidates"],
                           failed_samples=sum(x["status"]!=0 for x in ordered),
                           max_sample_gap_hz=float(max(np.diff(sorted(rows))))))
        # Insert only midpoints; preserve binary64 identity of old knots.
        mids=grid[:-1]+.5*np.diff(grid)
        grid=np.sort(np.r_[grid,mids])
        if np.any(np.diff(grid)<=0):
            budget_exhausted=True;break
    classes=classify_samples([rows[x] for x in sorted(rows)])
    return dict(window_hz=list(map(float,window_hz)),frequency_unit="Hz",residual_scale="normalized_signed_determinant",
                max_points=max_points,unique_scan_points=len(rows),levels=levels,
                budget_exhausted=budget_exhausted,samples=[rows[x] for x in sorted(rows)],**classes,
                completeness="NOT_CERTIFIED",coverage_status="NUMERICALLY_UNRESOLVED" if budget_exhausted or any(x["status"]!=0 for x in rows.values()) else "FINITE_SAMPLED_ONLY")

def derivative_diagnostics(batch,f,window_hz,*,steps=SLOPE_STEPS_HZ,noise=0.):
    """Three central differences; invalid if flat, inconsistent or unresolved.

    Slope agreement is a finite diagnostic, never a rigorous lower bound.
    """
    lo,hi=window_hz
    steps=tuple(float(x) for x in steps)
    if len(steps)!=3 or not all(_positive(x) for x in steps) or not math.isfinite(noise) or noise<0:
        raise RootContractError("three positive step sizes and finite nonnegative noise required")
    if not lo<f-max(steps)<f+max(steps)<hi:
        return dict(valid=False,reason="DERIVATIVE_OUTSIDE_WINDOW",slopes_per_hz=[],evaluations=0)
    coords=np.array(sorted(set([f-d for d in steps]+[f+d for d in steps])))
    if len(coords)!=6:return dict(valid=False,reason="UNRESOLVED_FREQUENCY_STENCIL",slopes_per_hz=[],evaluations=0)
    rows=batch(coords)
    if len(rows)!=len(coords) or any(x["frequency_hz"]!=y for x,y in zip(rows,coords)):
        raise RootContractError("derivative sample identity mismatch")
    m={x["frequency_hz"]:x.get("determinant") if x.get("status")==0 else None for x in rows}
    if any(z is None or not math.isfinite(z) for z in m.values()):
        return dict(valid=False,reason="FAILED_DERIVATIVE_SAMPLE",slopes_per_hz=[],evaluations=len(coords),samples=rows)
    vals=[(m[f+d]-m[f-d])/(2*d) for d in steps]
    vmax=max(map(abs,vals));vmin=min(map(abs,vals))
    floor=max(128*np.finfo(float).eps/min(steps),2*noise/min(steps))
    valid=bool(all(np.isfinite(vals)) and vmin>floor and
         all(np.signbit(x)==np.signbit(vals[0]) for x in vals) and (vmax-vmin)<=.25*vmax)
    return dict(valid=valid,reason=None if valid else "FLAT_OR_NONLINEAR_OR_NOISY",
        steps_hz=list(steps),slopes_per_hz=vals,slope_per_hz=vals[0] if valid else None,
        inverse_min_slope_hz=1/vmin if valid else None,noise_residual=noise,
        evaluations=len(coords),samples=rows)

def reference_polish(batch,bracket_hz,xtol_hz=1e-5):
    """Explicit reference Brent for synthetic or smooth diagnostic, not fallback."""
    a,b=bracket_hz;attempts=[]
    def f(x):
        r=batch(np.array([x]))[0];attempts.append(r)
        z=r.get("determinant")
        if r.get("status")!=0 or z is None or not np.isfinite(z):
            raise RootContractError("failed residual evaluation")
        return float(z)
    try:
        r=brentq(f,a,b,xtol=xtol_hz,rtol=4*np.finfo(float).eps,maxiter=128)
        z=f(r)
        # Reconstruct a sign bracket from actual attempted finite values.
        below=[x["frequency_hz"] for x in attempts if x["frequency_hz"]<=r and (x["determinant"]==0 or z==0 or np.signbit(x["determinant"])!=np.signbit(z))]
        above=[x["frequency_hz"] for x in attempts if x["frequency_hz"]>=r and (x["determinant"]==0 or z==0 or np.signbit(x["determinant"])!=np.signbit(z))]
        # The original bracket is the conservative enclosure if an exact
        # narrow enclosing bracket is not available from the reference.
        return dict(status=0 if abs(z)<=GATE else 33,frequency_hz=r if abs(z)<=GATE else None,
            native_residual=z if abs(z)<=GATE else None,trial_frequency_hz=r,trial_residual=z,
            last_bracket_hz=[max(below,default=a),min(above,default=b)],
            determinant_evaluations=len(attempts),attempts=attempts)
    except (ValueError,RuntimeError) as exc:
        return dict(status=1,frequency_hz=None,trial_frequency_hz=None,trial_residual=None,
            last_bracket_hz=list(bracket_hz),determinant_evaluations=len(attempts),reason=str(exc),attempts=attempts)

def _qualified_transfer(solver,f,conversion):
    from .maxwell_interface_contract import transfer_condition
    from .stellar_cowling import C_KM_S
    ht=solver.background.interfaces[0]["h"]
    lo=solver.background.state_at_enthalpy(ht,"low")
    hi=solver.background.state_at_enthalpy(ht,"high")
    try:
        # Check the map in both directions through its inverse condition.
        d=transfer_condition(lo,hi,2*math.pi*f/C_KM_S,conversion)
        return d["roundoff_indicator"]<=1e-9
    except (ValueError,RuntimeError,OverflowError,ZeroDivisionError):
        return False

def sharp_batch(solver,conversion,match_fraction=.5):
    if solver.coefficient_backend!="native_source_cs2":
        raise RootContractError("explicit native_source_cs2 required; no reference fallback")
    if conversion not in ("slow","rapid"):raise RootContractError("explicit conversion required")
    def batch(f):
        qualified=[float(x) for x in f if _qualified_transfer(solver,float(x),conversion)]
        got={} if not qualified else {x["frequency_hz"]:x for x in solver.scan_source_brackets_native(
            np.array(qualified),conversion=conversion,match_fraction=match_fraction)[1]}
        return [got.get(float(x),dict(frequency_hz=float(x),status=-3,determinant=None,reason="TRANSFER_CONDITIONING")) for x in f]
    return batch

def sharp_polish(solver,bracket,conversion,match_fraction=.5):
    # For fixed interface j,A~f^2,B the infinity condition is monotone
    # within each conversion law; check both ends before any root iteration.
    if not all(_qualified_transfer(solver,float(f),conversion) for f in bracket):
        return dict(status=-3,frequency_hz=None,native_residual=None,last_bracket_hz=list(bracket),
            trial_frequency_hz=None,trial_residual=None,determinant_evaluations=0,native_rhs_evaluations=None,
            reason="TRANSFER_CONDITIONING")
    return solver._native_source_exact_root(bracket,conversion=conversion,match_fraction=match_fraction,diagnostic=True)

def independent_join(solver,f,conversion,match_fraction=.5,amplitudes=(1.,1.),profile_points=360):
    s=solver._matched_shot(f,conversion,profile_points,match_fraction=match_fraction,amplitudes=amplitudes)
    # Scale factors, surface/jump residuals and physical full-state joining
    # are checked in the reconstructed path, not inferred from Brent.
    j=s["junctions"]
    return dict(residual=float(s["residual"]),join=float(s["join_relative"]),
        surface=float(s["surface_bc_relative"]),interface=max(max(x["traction_relative_residual"],x["kinematic_relative_residual"]) for x in j),
        nfev=int(s["nfev"]),match_fraction=match_fraction,amplitudes=list(amplitudes))

def sharp_amplitude_repolish(solver,bracket,conversion,amplitudes,*,xtol_hz=None):
    """Explicit comparison path: same native ODE with scaled start vectors.

    Reference Brent is requested explicitly, never an automatic fallback.
    Root polishing at a changed amplitude is different from demanding a
    fixed finite-precision frequency satisfy the unchanged residual gate.
    """
    xtol_hz=solver.settings.root_xtol_hz if xtol_hz is None else xtol_hz
    if not _positive(xtol_hz) or not all(_qualified_transfer(solver,float(f),conversion) for f in bracket):
        raise RootContractError("invalid scaled root diagnostic")
    def batch(frequencies):
        rows=[]
        for f in frequencies:
            try:
                shot=solver._matched_shot(f,conversion,0,amplitudes=amplitudes)
                rows.append(dict(frequency_hz=float(f),status=0,determinant=shot["residual"],native_rhs_evaluations=shot["nfev"]))
            except (ValueError,RuntimeError) as exc:
                rows.append(dict(frequency_hz=float(f),status=-1,determinant=None,reason=str(exc)))
        return rows
    p=reference_polish(batch,bracket,xtol_hz)
    result=dict(polish=p,frequency_hz=None,status="NUMERICALLY_UNRESOLVED",
                backend="explicit_reference_brent_native_scaled_shots",amplitudes=list(amplitudes),xtol_hz=xtol_hz)
    if p["status"]==0:
        f=p["frequency_hz"]
        try:
            j=independent_join(solver,f,conversion,amplitudes=amplitudes)
            result["independent"]=j
            if max(abs(j["residual"]),j["join"],j["surface"])<=GATE and j["interface"]<=1e-9:
                result.update(frequency_hz=f,status="LOCAL_ROOT_DIAGNOSTIC_ADMITTED")
        except (ValueError,RuntimeError) as exc:result["reason"]=str(exc)
    return result

def _assess(polish,batch,join,bracket,window_hz):
    p=polish(bracket)
    out=dict(bracket_hz=list(bracket),frequency_unit="Hz",mode_identity="NOT_EVALUATED_N07",
             compatibility_polish=p,frequency_hz=None,uncertainty_hz=None,status="NUMERICALLY_UNRESOLVED")
    # Rejected roots retain a trial and diagnostic slope, but never become
    # admitted by inspecting it. A missing sign change is not a root.
    if p["status"]!=0:
        out["reason"]=p.get("reason","NATIVE_POLISH_REJECTED")
        if p["status"]==33 and p["trial_frequency_hz"] is not None:
            f=p["trial_frequency_hz"];out["trial_frequency_hz"]=f
            try:
                out["derivative"]=derivative_diagnostics(batch,f,window_hz,noise=0.)
            except (ValueError,RuntimeError,OverflowError) as exc:
                out["derivative_error"]=str(exc)
        return out
    f=p["frequency_hz"];out["trial_frequency_hz"]=f
    try:
        j=join(f)
        out["independent"]=j
        d=derivative_diagnostics(batch,f,window_hz,
                                 noise=abs(j["residual"]-p["native_residual"]))
        out["derivative"]=d
        if not d["valid"]:
            out["reason"]=d["reason"];return out
        span=max(abs(f-x) for x in p["last_bracket_hz"])
        observed=max(abs(p["native_residual"]),abs(j["residual"]),j["join"])
        uncertainty=max(span,observed*d["inverse_min_slope_hz"])
        out["uncertainty_hz"]=float(uncertainty)
        out["uncertainty_scope"]="local sampled residual/bracket estimate, excludes background/model errors"
        if observed>GATE or j["surface"]>GATE or j["interface"]>1e-9:
            out["reason"]="FULL_STATE_GATE_FAILED";return out
        if observed+abs(j["residual"]-p["native_residual"])>GATE:
            out["reason"]="GATE_CROSSED_BY_OBSERVED_RESIDUAL_VARIATION";return out
        if uncertainty>max(.1,1e-4*abs(f)):
            out["reason"]="LOCAL_FREQUENCY_ESTIMATE_EXCEEDS_TARGET";return out
        out.update(status="LOCAL_ROOT_DIAGNOSTIC_ADMITTED",frequency_hz=f,reason=None)
    except (ValueError,RuntimeError,OverflowError) as exc:
        out["reason"]=str(exc)
    return out

def assess_candidate(solver,bracket,conversion,window_hz,*,match_fraction=.5):
    return _assess(lambda b:sharp_polish(solver,b,conversion,match_fraction),sharp_batch(solver,conversion,match_fraction),
                   lambda f:independent_join(solver,f,conversion,match_fraction),bracket,window_hz)

def independent_smooth_join(solver,f):
    from .cowling_operator_contract import match_diagnostics
    from .stellar_cowling import C_KM_S
    _,_,ui,uo,d,n=solver._shoot(f,180,180)
    _,_,join=match_diagnostics(ui[:,-1],uo[:,-1])
    r,phi,lam,gp,_=solver._values[:,-1]
    a=(2*math.pi*f/C_KM_S)**2*math.exp(lam-2*phi)*r
    t=[gp*uo[0,0],a*uo[1,0]]
    surface=abs(sum(t))/sum(map(abs,t))
    return dict(residual=d,join=join,surface=surface,interface=0.,nfev=n,match_s=solver.match_s)

def _search(batch,assess,window_hz,frequency_unit,initial_step_hz,refinement_levels,max_points):
    cov=scan_window(batch,window_hz,frequency_unit=frequency_unit,
                    initial_step_hz=initial_step_hz,refinement_levels=refinement_levels,max_points=max_points)
    candidates=[];used=cov["unique_scan_points"]
    brackets=[(b,"SIGN_CHANGE_CANDIDATE") for b in cov["brackets_hz"]]
    fs=[x["frequency_hz"] for x in cov["samples"]]
    # An isolated exact sample gets one enclosing neighbor interval, not
    # two copies. A plateau or zero adjacent only to failures stays unresolved.
    for q in cov["exact_zero_candidates"]:
        a,b=q["interval_hz"]
        if a!=b:
            candidates.append(dict(bracket_hz=[a,b],status="NUMERICALLY_UNRESOLVED",reason="ZERO_PLATEAU",frequency_hz=None))
            continue
        i=fs.index(a)
        j=next((j for j in (i+1,i-1) if 0<=j<len(fs) and cov["samples"][j]["status"]==0),None)
        if j is None:
            candidates.append(dict(bracket_hz=[a,a],status="NUMERICALLY_UNRESOLVED",reason="ZERO_ADJACENT_TO_FAILURE",frequency_hz=None))
        else:brackets.append((sorted([a,fs[j]]),"SAMPLED_ZERO_CANDIDATE"))
    brackets.sort(key=lambda q:q[0])
    for br,origin in brackets:
        if used+MAX_POLISH_SHOTS+7>max_points:
            candidates.append(dict(bracket_hz=br,status="NUMERICALLY_UNRESOLVED",reason="SHOT_BUDGET",frequency_hz=None,origin=origin))
            continue
        q=assess(br)
        # One separate full-state reconstruction counted conservatively as
        # a shot attempt even if it fails before a result can be returned.
        used+=q["compatibility_polish"]["determinant_evaluations"]+q.get("derivative",{}).get("evaluations",0)+int(q["compatibility_polish"]["status"]==0)
        q["origin"]=origin;candidates.append(q)
    unresolved=sum(x["status"]!="LOCAL_ROOT_DIAGNOSTIC_ADMITTED" for x in candidates)
    cov.update(candidates=candidates,determinant_shots=used,
               reconstruction_attempts=sum(x.get("compatibility_polish",{}).get("status")==0 for x in candidates),
               unresolved_candidate_count=unresolved,
               unresolved_valley_count=len(cov["same_sign_valleys"]),
               root_assessment_status="NUMERICALLY_UNRESOLVED" if unresolved or cov["budget_exhausted"] or cov["same_sign_valleys"] or any(x["status"]!=0 for x in cov["samples"]) else "FINITE_CANDIDATES_ASSESSED",
               scope="finite local candidate diagnostics only; N07 owns mode identity")
    assert used<=max_points
    return cov

def search_sharp_window(solver,window_hz,*,conversion,frequency_unit,initial_step_hz=50.,refinement_levels=2,max_points=MAX_POINTS):
    return _search(sharp_batch(solver,conversion),lambda br:assess_candidate(solver,br,conversion,window_hz),
                   window_hz,frequency_unit,initial_step_hz,refinement_levels,max_points)

def search_smooth_window(solver,window_hz,*,frequency_unit,initial_step_hz=50.,refinement_levels=2,max_points=MAX_POINTS):
    batch=solver.root_sample_diagnostics
    return _search(batch,lambda br:_assess(solver.root_polish_diagnostics,batch,
                   lambda f:independent_smooth_join(solver,f),br,window_hz),
                   window_hz,frequency_unit,initial_step_hz,refinement_levels,max_points)
