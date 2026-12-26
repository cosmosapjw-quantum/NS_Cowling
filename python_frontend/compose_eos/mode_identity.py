"""N07 qualified physical-profile diagnostics and explicit local identity.

Native arithmetic for nodal counts, kinetic products, and unique selection.
Legacy W-only gates remain 0.95 in both phases and 0.12 fractional step.
Kinetic transport is a diagnostic, never a replacement gate.
"""
from dataclasses import dataclass
import ctypes as ct
import hashlib,json,math
import numpy as np
from . import stellar_cowling_native as native

MIN_PHASE_W_OVERLAP=.95
MAX_BRANCH_STEP=.12

class ModeIdentityError(ValueError):
    pass

def require(condition,detail):
    if not condition:raise ModeIdentityError(detail)

@dataclass(frozen=True)
class Profile:
    phase:np.ndarray
    r:np.ndarray
    W:np.ndarray
    V:np.ndarray
    weight:np.ndarray
    nph:int
    # W and V here are physical km^3 and km^2; real normalized solver
    # profiles are assigned the same arbitrary W_peak=1 km^3 convention.
    background_id:str|None=None

    def args(self):
        return (len(self.r),self.phase,self.r,self.W,self.V,self.weight)

def profile_arrays(phase,r,W,V,weight,*,expected_phases,background_id=None):
    require(type(expected_phases) is int and expected_phases in (1,2),"explicit one/two-phase topology required")
    p=np.asarray(phase)
    require(p.ndim==1 and np.issubdtype(p.dtype,np.integer) and np.all((p>=0)&(p<expected_phases)),
            "invalid phase indices")
    p=np.ascontiguousarray(p,dtype=np.int32)
    a=[np.ascontiguousarray(np.asarray(x,dtype=np.float64)) for x in (r,W,V,weight)]
    require(all(x.ndim==1 and x.shape==p.shape and np.all(np.isfinite(x)) for x in a),"finite common profile arrays required")
    require(np.all(a[-1]>0),"positive kinetic weight required")
    q=Profile(p,*a,expected_phases,background_id)
    phase_signature(q)
    return q

def phase_signature(q):
    nw=np.zeros(2,np.int32);nv=np.zeros(2,np.int32);status=ct.c_int(-1)
    with native._LOCK:
        native._native_library().cowling_native_phase_signature(len(q.r),q.phase,q.r,q.W,q.V,q.nph,
            1e-9,nw,nv,ct.byref(status))
    require(status.value==0,"native strict phase signature rejected (missing/degenerate/invalid phase or unmatched duplicate)")
    return dict(W_by_phase=nw[:q.nph].tolist(),V_by_phase=nv[:q.nph].tolist(),
                W_total=int(sum(nw)),V_total=int(sum(nv)),phase_order=["smooth"] if q.nph==1 else ["high","low"])

def prepare_profile(star,profile,*,background_id):
    """Explicit N03 geometry and EOS states; keep one-sided phase traces.

    For a real solver export, numerical W is W_phys/(1 km^3), numerical
    V_km_inverse is V_phys/(1 km^3) in inverse km. Multiplication by the
    common 1 km^3 sets the arbitrary physical amplitude. No independent
    normalization of W and V. Canonical radius only snaps known event
    and endpoint roundoff through the N03 state query.
    """
    from .stellar_cowling_tov_native import tov_state_at_enthalpy
    require(isinstance(profile,list) and bool(profile),"nonempty profile required")
    interfaces=getattr(star,"interfaces",[])
    nph=1+len(interfaces);require(nph in (1,2),"unsupported phase count")
    require(bool(background_id),"explicit background identity required")
    pp=[];rr=[];ww=[];vv=[];weights=[]
    for row in profile:
        j=row.get("phase_index",0) if nph==1 else row.get("phase_index")
        require(type(j) is int and 0<=j<nph,"missing/invalid explicit physical phase")
        hh=float(row["h"]);r=float(row["r_km"])
        require(math.isfinite(hh) and math.isfinite(r) and r>0,"invalid profile coordinate")
        for end in [star.h_start,star.surface_h]+[x["h"] for x in interfaces]:
            if abs(hh-end)<=8*np.finfo(float).eps*max(1.,abs(end)):
                hh=end;break
        side=None
        if nph==2:
            ht=interfaces[0]["h"]
            require(hh>=ht if j==0 else hh<=ht,"profile phase and enthalpy disagree")
            if hh==ht:side="high" if j==0 else "low"
        s=tov_state_at_enthalpy(star,hh,side=side)
        require(abs(s.r_km-r)<=2e-6*max(1.,star.radius_km),"profile radius inconsistent with supplied background")
        radius=s.r_km
        if side is not None:
            event_radius=float(interfaces[0]["r_km"])
            require(abs(radius-event_radius)<=8*np.finfo(float).eps*max(1.,event_radius),
                    "physical interface radius disagrees with N03 event")
            radius=event_radius
        pp.append(j);rr.append(radius);ww.append(float(row["W"]));vv.append(float(row["V_km_inverse"]))
        weights.append((s.epsilon_geom_km2+s.p_geom_km2)*math.exp(s.Lambda-s.Phi))
    return profile_arrays(pp,rr,ww,vv,weights,expected_phases=nph,background_id=background_id)

def kinetic_pair(a,b=None,*,transport_intervals=0,ell=2):
    """Same mesh/background K or coordinate-dependent cross-star diagnostic.

    0 uses native physical trapezoid on exactly common mesh/weights. Positive
    grid size transports q=sqrt(weight dr/du)*(W/r,sqrt(ell*(ell+1))V) to phasewise u.
    K values use geometric km^3. A zero phase is not assigned overlap zero.
    """
    require(type(ell) is int and 2<=ell<=20,"invalid angular degree")
    b=a if b is None else b
    require(a.nph==b.nph,"phase topology mismatch")
    require(type(transport_intervals) is int and (transport_intervals==0 or 16<=transport_intervals<=4096),"invalid transport grid")
    if not transport_intervals:
        require(a.background_id is not None and a.background_id==b.background_id,
                "same-background product requires explicit common background identity")
    out=np.zeros(15);status=ct.c_int(-1)
    with native._LOCK:
        native._native_library().cowling_native_kinetic_pair(*a.args(),*b.args(),a.nph,ell,transport_intervals,out,ct.byref(status))
    require(status.value==0,"native kinetic product unresolved (mesh, phase norm, scale or weight)")
    return dict(K_a_geom_km3=float(out[0]),K_b_geom_km3=float(out[1]),normalized_signed=float(out[2]),
                normalized_abs=abs(float(out[2])),phase_signed=out[3:3+a.nph].tolist(),
                phase_abs=np.abs(out[3:3+a.nph]).tolist(),
                phase_fraction_a=out[5:5+a.nph].tolist(),phase_fraction_b=out[7:7+a.nph].tolist(),
                transported_K_a_geom_km3=float(out[9]),transported_K_b_geom_km3=float(out[10]),
                transported_phase_fraction_a=out[11:11+a.nph].tolist(),transported_phase_fraction_b=out[13:13+a.nph].tolist(),
                method="linear_areal_radius_kinetic_half_density" if transport_intervals else "same_mesh_physical_trapezoid",
                transport_intervals=transport_intervals,cross_background_orthogonality_claim=False,
                phase_order=["smooth"] if a.nph==1 else ["high","low"])

def legacy_shape(a,b):
    require(a.nph==b.nph==2,"legacy sharp overlap needs two phases")
    vals=[ct.c_double() for _ in range(3)];status=ct.c_int(-1)
    with native._LOCK:
        native._native_library().cowling_native_mode_shape_overlap(len(a.r),a.phase,a.r,a.W,
            len(b.r),b.phase,b.r,b.W,*[ct.byref(x) for x in vals],ct.byref(status))
    require(status.value==0,"legacy W-only overlap unresolved")
    return dict(global_abs=vals[0].value,high=vals[1].value,low=vals[2].value)

def candidate_id(model,density_factor,bracket_hz,source_sha256):
    payload=json.dumps([model,density_factor,list(bracket_hz),source_sha256],separators=(",",":"),allow_nan=False)
    return hashlib.sha256(payload.encode()).hexdigest()

def select_identity(previous,candidates,target_nodes,*,anchor=False):
    """Use the original unique native selector with explicit unresolved states.

    candidates: id, frequency_hz, numerical_status, signature, profile,
    optional comparison_samples (legacy W overlaps at 3 resolutions).
    The caller retains all rejected roots separately. Never select the
    nearest frequency. A missing eligible profile is not a failed overlap.
    New kinetic diagnostics do not participate in the selector.
    """
    if previous is None:return dict(status="identity_unresolved",reason="NO_IDENTIFIED_PREDECESSOR",candidate_id=None,frequency_hz=None)
    require(type(target_nodes) is int and target_nodes in (0,1),"only f/p1 target signatures")
    require(len(candidates)<=128,"candidate budget")
    if not candidates:return dict(status="identity_unresolved",reason="NO_CANDIDATES",candidate_id=None,frequency_hz=None)
    fp=float(previous["frequency_hz"]);require(math.isfinite(fp) and fp>0,"invalid predecessor")
    require(len({c["candidate_id"] for c in candidates})==len(candidates),"duplicate candidate identity")
    f=[];nw=[];nv=[];accept=[];hi=[];lo=[];details=[]
    for c in candidates:
        freq=c.get("frequency_hz");valid=c.get("numerical_status")=="LOCAL_ROOT_DIAGNOSTIC_ADMITTED"
        if not valid or freq is None:
            br=c.get("bracket_hz")
            if br is not None:
                require(len(br)==2 and all(math.isfinite(x) for x in br) and 0<br[0]<=br[1],"invalid unresolved bracket")
                if br[0]<=fp*(1+MAX_BRANCH_STEP) and br[1]>=fp*(1-MAX_BRANCH_STEP):
                    return dict(status="identity_unresolved",reason="UNRESOLVED_COMPETING_ROOT_IN_STEP_WINDOW",
                                candidate_id=None,frequency_hz=None,competing_candidate_id=c["candidate_id"])
            # A failed candidate is not a valid mode; cannot cast null to zero.
            f.append(fp);nw.append(-1);nv.append(-1);accept.append(1);hi.append(-1.);lo.append(-1.)
            continue
        require(math.isfinite(freq) and freq>0,"invalid candidate frequency")
        sig=c.get("signature")
        if sig is None and abs(freq-fp)<=MAX_BRANCH_STEP*fp:
            return dict(status="identity_unresolved",reason="MISSING_ELIGIBLE_PROFILE",candidate_id=None,frequency_hz=None)
        sig=sig or {"W_total":-1,"V_total":-1}
        f.append(freq);nw.append(sig["W_total"]);nv.append(sig["V_total"]);accept.append(0);hi.append(-1.);lo.append(-1.)
        if sig["W_total"]!=target_nodes or sig["V_total"]!=target_nodes or abs(freq-fp)>MAX_BRANCH_STEP*fp:continue
        if not anchor:
            try:
                w=legacy_shape(previous["profile"],c["profile"])
                samples=c.get("comparison_samples",[])
                vals=[min(w["high"],w["low"])]+[min(x["high"],x["low"]) for x in samples]
                crossing=min(vals)<MIN_PHASE_W_OVERLAP<=max(vals)
                details.append(dict(candidate_id=c["candidate_id"],legacy=w,refinement_min=min(vals),refinement_max=max(vals),threshold_crossing=crossing))
                if crossing:return dict(status="identity_unresolved",reason="OVERLAP_THRESHOLD_STRADDLE",candidate_id=None,frequency_hz=None,comparisons=details)
                hi[-1]=w["high"];lo[-1]=w["low"]
            except (ModeIdentityError,KeyError) as exc:
                return dict(status="identity_unresolved",reason="MISSING_OR_INVALID_OVERLAP",detail=str(exc),candidate_id=None,frequency_hz=None,comparisons=details)
    arr=lambda x:np.ascontiguousarray(x,np.float64)
    ints=lambda x:np.ascontiguousarray(x,np.int32)
    idx=ct.c_int(-1);st=ct.c_int(-1)
    with native._LOCK:
        dll=native._native_library()
        if anchor:
            dll.cowling_native_select_mode_branch(len(f),arr(f),ints(nw),ints(nv),ints(accept),
                target_nodes,fp,MAX_BRANCH_STEP,ct.byref(idx),ct.byref(st))
        else:
            dll.cowling_native_select_mode_branch_overlap(len(f),arr(f),ints(nw),ints(nv),ints(accept),
                arr(hi),arr(lo),target_nodes,fp,MAX_BRANCH_STEP,MIN_PHASE_W_OVERLAP,ct.byref(idx),ct.byref(st))
    if st.value:
        return dict(status="identity_unresolved",reason={3:"AMBIGUOUS_ELIGIBLE_CANDIDATES",4:"NO_NODE_FREQUENCY_CANDIDATE",5:"PHASE_SHAPE_OVERLAP_BELOW_THRESHOLD"}.get(st.value,"INVALID_NATIVE_SELECTION"),
                    candidate_id=None,frequency_hz=None,selector_status=st.value,comparisons=details)
    c=candidates[idx.value]
    return dict(status="identified",reason="SOURCE_LOCAL_ANCHOR" if anchor else "UNIQUE_LOCAL_NODE_FREQUENCY_PHASE_W_MATCH",
                candidate_id=c["candidate_id"],frequency_hz=c["frequency_hz"],selector_status=0,
                predecessor_id=previous.get("candidate_id"),predecessor_hz=fp,comparisons=details,
                scope="source-local identity, not global mode theorem",accuracy_N09=None)
