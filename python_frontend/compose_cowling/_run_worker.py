"""Native-only scientific dispatch for N11, called in an isolated process."""
from __future__ import annotations
import math,sys,traceback
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from compose_eos.production_contract import validate_request,ContractError,convert
from compose_eos.native import NativeExecutionError,build_support,project_root
from compose_eos import stellar_cowling_native as native
from compose_eos.stellar_background import ContractEnthalpyEOS,MEV_FM3_TO_PA,MEV_FM3_TO_GEOM_KM2,C_SI
from compose_eos.stellar_sharp import SharpContractEnthalpyEOS
from compose_eos.whole_crust import WholeCrustBarotrope
from compose_eos.native_source_state import NativeSourceEOS,NativeSourceError
from compose_eos.stellar_cowling_tov_native import solve_tov_contract,solve_background_native,TOVContractError
from compose_eos.stellar_sharp_native import NativeSharpCowlingDVODE
from compose_eos.stellar_cowling import CowlingSettings
from compose_eos.mode_identity import prepare_profile,profile_arrays,phase_signature,kinetic_pair,legacy_shape,select_identity
from compose_eos.root_conditioning import search_sharp_window,search_smooth_window
from ._run_authority import authority,AUTHORITY_SHA256
from ._run_io import read_json,write_json,digest,digest_obj,strict_json

def plain(v):
    if isinstance(v,np.ndarray):return plain(v.tolist())
    if isinstance(v,np.generic):return plain(v.item())
    if isinstance(v,dict):return {str(k):plain(x) for k,x in v.items()}
    if isinstance(v,(list,tuple)):return [plain(x) for x in v]
    if isinstance(v,float) and not math.isfinite(v):raise ValueError("nonfinite numerical output")
    return v

class SourceRejection(ValueError):pass

class AnalyticFixture:
    """Explicit N08 test-only algebraic EOS; native TOV/perturbations.
    Density argument of the existing analytic TOV callback is h, not n.
    No claim of N02 tabular-source admission for this test-only path.
    """
    def __init__(self,key):self.key=key
    def enthalpy_at_density(self,h):return float(h)
    def state_at_enthalpy(self,h):
        if self.key.startswith(("B03","B04")):
            e=1e35*math.expm1(h/2);p=e*e/1e35;chi=2*e/1e35
        else:
            rho=C_SI**2/.02*math.expm1(h);p=.01*rho*rho;e=rho*C_SI**2+p;chi=2*p/(e+p)
        return dict(p=p/MEV_FM3_TO_PA,epsilon=e/MEV_FM3_TO_PA,cs2_over_c2=chi)

def prepare_eos(case,rep):
    r=case["request"];src=case["source"];a=authority()
    raw=Path(rep).read_bytes()
    if digest(rep)!=r["source_sha256"]:raise ContractError("INVALID_CONTRACT","representation digest mismatch")
    data=strict_json(raw)
    if src["kind"]=="analytic_fixture":
        key=src["fixture_id"]
        if r["source_sha256"]!=a["analytic_fixture_sha256"] or key not in ("B03_cut","B04_cut","B05","B06"):
            raise SourceRejection("only exact locked N08 analytic fixtures are supported")
        if r["central"]["kind"]!="enthalpy" or r["surface"]["policy"]!="finite_enthalpy_cutoff" or r["source_jump_count"]!=0 or r["crossed_jump_count"]!=0:
            raise ContractError("UNSUPPORTED_SCOPE","analytic fixture uses enthalpy controls and smooth topology")
        e=AnalyticFixture(key);hc=r["central"]["quantity"]["value"];hs=r["surface"]["cutoff"]["value"]
        if not 0<hs<hc or e.state_at_enthalpy(hc)["cs2_over_c2"]>1:
            raise SourceRejection("analytic central state outside causal finite-cutoff domain")
        return e,float(hc),True
    try:
        b=WholeCrustBarotrope.from_contract(data)
        if len(b.sharp_interfaces)!=r["source_jump_count"]:
            raise ContractError("INVALID_CONTRACT","declared source jump count differs from actual source")
        e=NativeSourceEOS(SharpContractEnthalpyEOS(b) if b.sharp_interfaces else ContractEnthalpyEOS(b))
        kind=r["central"]["kind"];v=float(r["central"]["quantity"]["value"])
        if kind=="baryon_density":nc=v;h=e.enthalpy_at_density(nc)
        elif kind=="enthalpy":
            h=v
            if not 0<h<=e.h_max:raise SourceRejection("central enthalpy outside source support")
            if e._transition(h) is not None:raise SourceRejection("central enthalpy at coexistence")
            nc=e.state_at_enthalpy(h)["n"]
        else:
            field="p" if kind=="pressure" else "epsilon"
            wanted=v/MEV_FM3_TO_PA
            # Monotone phase-local scalar inversion. Explicitly reject
            # pressure coexistence and density/energy gaps, never interpolate.
            phases=[]
            bounds=[0.,*[t["h"] for t in e.transitions],e.h_max]
            for lo,hi in zip(bounds,bounds[1:]):
                side="low" if e.transitions and hi==e.transitions[0]["h"] else "high"
                x=e.state_at_enthalpy(lo,side)[field];y=e.state_at_enthalpy(hi,side)[field]
                if x<=wanted<=y:
                    h=brentq(lambda t:e.state_at_enthalpy(t,side)[field]-wanted,lo,hi,xtol=1e-15,rtol=4*np.finfo(float).eps)
                    phases.append((h,side))
            if len(phases)!=1 or e._transition(phases[0][0]) is not None:raise SourceRejection("central state outside support or ambiguous coexistence")
            h,side=phases[0];nc=e.state_at_enthalpy(h,side)["n"]
            if abs(e.state_at_enthalpy(h,side)[field]/wanted-1)>2e-10:raise SourceRejection("central inversion unresolved")
        if e._transition(h) is not None:raise SourceRejection("central state at coexistence")
        return e,float(nc),False
    except (NativeExecutionError,ContractError,SourceRejection):raise
    except (ValueError,KeyError,TypeError,AttributeError,OverflowError,IndexError,RuntimeError) as exc:
        raise SourceRejection("declared EOS admission failed: "+str(exc)) from exc

def seed_for(case,bg,nc,analytic):
    r=case["request"];kind="enthalpy" if analytic else "baryon_density"
    for q in authority()["cases"]:
        if q["source_sha256"]!=r["source_sha256"] or q["conversion"]!=r["conversion"] or q["central_kind"]!=kind:continue
        if analytic and q["id"]!=case["source"]["fixture_id"]:continue
        if math.isclose(q["central_value"],nc,rel_tol=5e-13) and math.isclose(q["surface_h"],bg.surface_h,rel_tol=5e-13):
            return q
    return None

def physical_profile(bg,rows,background_id,analytic):
    if not analytic:return prepare_profile(bg,rows,background_id=background_id)
    # N08 fixture has no N03 declared-source contract; derive the same
    # weight from the actual native background, with positive density.
    rr=[];ww=[];vv=[];weights=[]
    for q in rows:
        h=min(bg.h_start,max(bg.surface_h,q["h"]))
        z=bg.state_at_enthalpy(h);r=z["r_km"]
        if abs(r-q["r_km"])>2e-6*max(1.,bg.radius_km):raise ValueError("analytic profile/background mismatch")
        rr.append(r);ww.append(q["W"]);vv.append(q["V_km_inverse"])
        weights.append((z["epsilon_geom_km2"]+z["p_geom_km2"])*math.exp(z["lambda_metric"]-z["Phi"]))
    return profile_arrays([0]*len(rr),rr,ww,vv,weights,expected_phases=1,background_id=background_id)

def unresolved(reason,root="not_evaluated",identity="not_evaluated",status="unresolved"):
    return dict(science_status=status,root_status=root,identity_status=identity,frequency_hz=None,reason=reason)

def execute(case,rep,expected_build):
    r=validate_request(case["request"]);ctl=r["controls"]
    # Actually loaded image must agree with the parent's verified build.
    lib=Path(native._native_library()._name);manifest=read_json(lib.parent/"build_manifest.json")
    if manifest["key"]!=expected_build["key"] or digest(lib)!=expected_build["sha256"]:
        raise NativeExecutionError("worker loaded unexpected native image",category="ABI_MISMATCH",operation="native_build")
    ev=dict(schema="ns_cowling.n11.scientific_evidence.v1",authority_sha256=AUTHORITY_SHA256,
        loaded_library=str(lib),loaded_sha256=digest(lib),build_key=manifest["key"],
        backend="fortran_native",source_sha256=r["source_sha256"],background=None,coverage=None,candidates=[],identity={})
    e,nc,analytic=prepare_eos(case,rep)
    kw=dict(r0_km=ctl["center_radius_km"],rtol=ctl["tov_rtol"],atol=ctl["tov_atol"],
            max_step_h=ctl["tov_max_step_h"],native_samples=ctl["source_samples"],method="adams")
    surface=r["surface"];hs=float(surface["cutoff"]["value"])
    if analytic:
        bg=solve_background_native(e,nc,surface_h=hs,source_backend="python_reference",**kw)
    else:
        if surface["policy"]=="finite_enthalpy_cutoff":kw["surface_h"]=hs
        else:kw["p_cut_pa"]=hs
        bg=solve_tov_contract(e,nc,**kw)
    actual_jumps=len(getattr(bg,"interfaces",[]))
    if actual_jumps!=r["crossed_jump_count"]:raise ContractError("INVALID_CONTRACT","declared crossed jump count differs from native background")
    if not 0<2*bg.mass_geom_km<bg.radius_km:raise SourceRejection("unphysical native background")
    settings=CowlingSettings(ell=2,rtol=ctl["mode_rtol"],atol=ctl["mode_atol"],surface_h=bg.surface_h,
        match_h_fraction=ctl["match_h_fraction"],max_step_h=ctl["mode_max_step_h"],root_xtol_hz=ctl["root_xtol_hz"])
    sharp=bool(actual_jumps);law=r["conversion"]
    s=NativeSharpCowlingDVODE(bg,settings,samples=ctl["geometry_samples"],method="adams",coefficient_backend="native_source_cs2",source_restart_relative_jump=ctl["source_restart_relative_jump"]) if sharp else native.NativeCowlingDVODE(bg,settings,samples=ctl["geometry_samples"],method="adams")
    ev["background"]=plain(bg.summary())
    ev["actual_controls"]=dict(tov=plain(bg.config),mode=plain(settings.__dict__),geometry_samples=ctl["geometry_samples"],
        source_evaluation="analytic_fixture_algebraic" if analytic else "fortran_state",mode_backend="native_source_cs2" if sharp else "native_pchip",
        sharp_match_phase_fraction=.5 if sharp else None,source_restart_relative_jump=ctl["source_restart_relative_jump"] if sharp else None,
        scope="finite cutoff; source-state validation separate from N09 global accuracy")
    window=(r["frequency_window"]["lower"],r["frequency_window"]["upper"])
    # Fixed finite coverage policy; widen spacing only to stay inside the
    # explicit initial sample budget, never claim completeness.
    step=max(50.,(window[1]-window[0])/512)
    opts=dict(frequency_unit="Hz",initial_step_hz=step,refinement_levels=1,max_points=2048)
    cov=search_sharp_window(s,window,conversion=law,**opts) if sharp else search_smooth_window(s,window,**opts)
    ev["coverage"]=plain(cov)
    bgid=digest_obj(dict(source=r["source_sha256"],central=nc,hs=bg.surface_h,controls=ctl,mass=bg.mass_geom_km,radius=bg.radius_km))
    candidates=[];runtime={}
    for j,q0 in enumerate(cov["candidates"]):
        q=plain(q0);cid=digest_obj([bgid,j,q["bracket_hz"]])
        c=dict(candidate_id=cid,bracket_hz=q["bracket_hz"],frequency_hz=q.get("frequency_hz"),
               numerical_status=q["status"],signature=None,root_evidence=q,resolutions={})
        if q["status"]=="LOCAL_ROOT_DIAGNOSTIC_ADMITTED":
            profiles={};sigs=[]
            for points in (180,360,720):
                try:
                    m=s.solve_mode(q["bracket_hz"],conversion=law,profile_points=points,root_backend="fortran_source_exact") if sharp else s.solve_mode(q["bracket_hz"],profile_points=points,root_backend="fortran")
                    if abs(m["frequency_hz"]-q["frequency_hz"])>.005:raise ValueError("root/profile reconstruction frequency mismatch")
                    if max(abs(m["matching_residual"]),m["relative_join_mismatch"],m["surface_BC_relative"])>1e-5:raise ValueError("profile boundary gate")
                    if any(max(x["traction_relative_residual"],x["kinematic_relative_residual"])>1e-9 for x in m.get("interface_junctions",[])):raise ValueError("interface gate")
                    if sharp and m.get("source_callback_rhs_calls")!=0:raise ValueError("unexpected source fallback")
                    p=physical_profile(bg,m["profile"],bgid,analytic);sig=phase_signature(p)
                    nodes=(m["W_nodes_per_phase"],m["V_nodes_per_phase"]) if sharp else (m["W_nodes"],m["V_nodes"])
                    if list(nodes)!=[sig["W_total"],sig["V_total"]]:raise ValueError("legacy and strict nodes differ")
                    kin=kinetic_pair(p)
                    c["resolutions"][str(points)]=plain(dict(status="evaluated",signature=sig,kinetic=kin,profile=m["profile"],frequency_hz=m["frequency_hz"],matching_residual=m["matching_residual"],join=m["relative_join_mismatch"],surface=m["surface_BC_relative"],interface_junctions=m.get("interface_junctions",[])))
                    profiles[points]=p;sigs.append(sig)
                except (ValueError,RuntimeError,ArithmeticError) as exc:c["resolutions"][str(points)]=dict(status="unresolved",reason=str(exc))
            if len(profiles)==3 and sigs[0]==sigs[1]==sigs[2]:
                c["signature"]=sigs[1];runtime[cid]=profiles
            else:c["profile_reason"]="PROFILE_OR_PHASE_SIGNATURE_UNRESOLVED"
        candidates.append(c)
    ev["candidates"]=candidates
    seed=seed_for(case,bg,nc,analytic);ev["seed_scope"]=None if seed is None else {k:v for k,v in seed.items() if k!="seeds"}
    modes={}
    for label,j in (("f",0),("p1",1)):
        if seed is None or label not in seed["seeds"]:
            reason=seed["rejected"].get(label,"NO_QUALIFIED_SOURCE_LOCAL_SEED") if seed else "NO_QUALIFIED_SOURCE_LOCAL_SEED"
            modes[label]=unresolved(reason);ev["identity"][label]=dict(status="identity_unresolved",reason=reason);continue
        z=seed["seeds"][label];fp=z["frequency_hz"]
        previous=dict(frequency_hz=fp,candidate_id=z["candidate_id"]);cc=[]
        if sharp:
            p=z["profile"];previous["profile"]=profile_arrays(p["phase"],p["r"],p["W"],p["V"],p["weight"],expected_phases=2,background_id="N07:"+z["candidate_id"])
        for c in candidates:
            item={k:v for k,v in c.items() if k!="resolutions"}
            if c["signature"] is not None:
                ps=runtime[c["candidate_id"]];item["profile"]=ps[360]
                if sharp and c["signature"]["W_total"]==j and c["signature"]["V_total"]==j and abs(c["frequency_hz"]-fp)<=.12*fp:
                    item["comparison_samples"]=[legacy_shape(previous["profile"],ps[n]) for n in (180,360,720)]
            cc.append(item)
        try:sel=plain(select_identity(previous,cc,j,anchor=not sharp))
        except (ValueError,RuntimeError,ArithmeticError) as exc:
            sel=dict(status="identity_unresolved",reason="IDENTITY_SELECTOR_FAILURE: "+str(exc),candidate_id=None,frequency_hz=None)
        ev["identity"][label]=dict(sel,seed={k:v for k,v in z.items() if k!="profile"})
        if sel["status"]=="identified":
            c=next(x for x in candidates if x["candidate_id"]==sel["candidate_id"])
            tol=z.get("reference_tolerance_hz",.005)
            if c["signature"]!=z["signature"] or abs(sel["frequency_hz"]-fp)>tol:
                modes[label]=unresolved("SAME_MODEL_SEED_SIGNATURE_OR_FREQUENCY_MISMATCH","found","rejected");continue
            modes[label]=dict(science_status="accepted",root_status="found",identity_status="identified",frequency_hz=sel["frequency_hz"],reason=None,
                root_estimate_hz=c["root_evidence"]["uncertainty_hz"],candidate_id=c["candidate_id"])
        else:
            why=sel["reason"]
            # A finite-window miss does not prove absence. Preserve failures
            # and unresolved valleys instead of interpreting them as misses.
            if not candidates and cov["root_assessment_status"]=="FINITE_CANDIDATES_ASSESSED":
                modes[label]=unresolved("NO_ROOT_FOUND_IN_FINITE_WINDOW","not_found_in_window")
            elif why=="AMBIGUOUS_ELIGIBLE_CANDIDATES":
                modes[label]=unresolved(why,"found","ambiguous")
            elif why in ("UNRESOLVED_COMPETING_ROOT_IN_STEP_WINDOW","MISSING_ELIGIBLE_PROFILE"):
                modes[label]=unresolved(why,"numerical_failure")
            else:modes[label]=unresolved(why)
    if all(m["science_status"]=="accepted" for m in modes.values()) and modes["f"]["frequency_hz"]>=modes["p1"]["frequency_hz"]:
        modes={l:unresolved("MODE_ORDER_CONFLICT","found","rejected") for l in modes}
    ev["mode_dispositions"]=modes
    return plain(dict(kind="science",background=dict(status="accepted",mass=bg.mass_msun,radius=bg.radius_km),modes=modes,evidence=ev))

def main(attempt):
    a=Path(attempt);case=read_json(a/"case.json");build=read_json(a/"build_selection.json")
    try:
        out=execute(case,a/"representation.json",build)
        write_json(a/"worker_result.json",out)
    except ContractError as exc:
        write_json(a/"worker_result.json",dict(kind="request_error",reason=str(exc),code=exc.code))
    except SourceRejection as exc:
        write_json(a/"worker_result.json",dict(kind="source_rejection",reason=str(exc)))
    except TOVContractError as exc:
        write_json(a/"worker_result.json",dict(kind="environment_failure" if exc.code=="BLOCKED_ENV" else "source_rejection" if exc.code in ("BLOCKED_INPUT","INVALID_INPUT") else "numerical_failure",reason=str(exc),code=exc.code))
    except NativeExecutionError as exc:
        write_json(a/"worker_result.json",dict(kind="environment_failure",reason=str(exc),code=exc.category))
    except (ValueError,RuntimeError,ArithmeticError) as exc:
        # Preserve nonfinite/mode reconstruction/numerical failure; no success
        # can be published on a malformed numerical payload.
        traceback.print_exc()
        write_json(a/"worker_result.json",dict(kind="numerical_failure",reason=type(exc).__name__+": "+str(exc)))
if __name__=="__main__":main(sys.argv[1])
