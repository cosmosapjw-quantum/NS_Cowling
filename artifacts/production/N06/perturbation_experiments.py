"""N06 paired perturbations and matching/amplitude metamorphic checks."""
import copy,ctypes as ct,json,math,sys,time
from pathlib import Path
from dataclasses import replace
import numpy as np
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT/"python_frontend/tests/production"))
from test_native_source_state import load,NCS
from compose_eos.stellar_cowling_tov_native import solve_tov_contract
from compose_eos.stellar_cowling import CowlingSettings
from compose_eos.stellar_sharp_native import NativeSharpCowlingDVODE
from compose_eos import stellar_cowling_native as native
from compose_eos.root_conditioning import (assess_candidate,sharp_batch,sharp_polish,independent_join,derivative_diagnostics,sharp_amplitude_repolish,GATE)
OUT=Path(sys.argv[1])
BASE=CowlingSettings(surface_h=3e-8,rtol=1e-9,atol=1e-12,max_step_h=.002,root_xtol_hz=1e-5)
W=(500.,6000.)
def make(name,factor,rtol=3e-10,atol=3e-11):
    e,d=load(name);b=solve_tov_contract(e,NCS[name]*factor,surface_h=3e-8,rtol=rtol,atol=atol,native_samples=2049)
    return NativeSharpCowlingDVODE(b,BASE,samples=4097,coefficient_backend="native_source_cs2"),d
def settings_variant(s,**kwargs):
    x=copy.copy(s);x.settings=replace(s.settings,**kwargs);return x
def roundoff_variant(s):
    x=copy.copy(s);x._phases=[]
    n=0;mx=0.
    for old in s._phases:
        p=dict(old);v=np.array(old["vals"],order="F",copy=True)
        # Deliberately perturb only internal radius samples by one ULP,
        # keep endpoint geometry and both EOS rows exactly fixed.
        v[0,1:-1]=np.nextafter(v[0,1:-1],np.inf)
        n+=v.shape[1]-2;mx=max(mx,float(np.max(abs(v[0]-old["vals"][0]))))
        slopes=np.empty_like(v,order="F");status=ct.c_int(-1)
        with native._LOCK:
            native._native_library().cowling_native_pchip_slopes(len(p["s"]),p["s"],v,slopes,ct.byref(status))
        assert status.value==0
        p.update(vals=v,slopes=slopes);x._phases.append(p)
    return x,dict(perturbed_interior_radius_samples=n,max_abs_km=mx,method="nextafter +Inf one ulp, recomputed native PCHIP slopes")
def score(q):
    return q["status"]=="LOCAL_ROOT_DIAGNOSTIC_ADMITTED"
def eval_at(s,f,law,mf=.5):
    return sharp_batch(s,law,mf)(np.array([f]))[0]
def delta(base,var,ss,f,law):
    r=eval_at(ss,f,law);p=base["compatibility_polish"];q=var["compatibility_polish"]
    out={"at_baseline_frequency":r,"delta_residual":None,"predicted_delta_f_hz":None,"actual_delta_f_hz":None,"prediction_error_hz":None}
    if r["status"]==0 and p["status"]==0:
        d=r["determinant"]-p["native_residual"];out["delta_residual"]=d
        if base.get("derivative",{}).get("valid"):
            out["predicted_delta_f_hz"]=-d/base["derivative"]["slope_per_hz"]
        if q["status"]==0:
            out["actual_delta_f_hz"]=q["frequency_hz"]-f
            if out["predicted_delta_f_hz"] is not None:
                out["prediction_error_hz"]=out["actual_delta_f_hz"]-out["predicted_delta_f_hz"]
    return out
runs={}
cases=[("M2",1.,"f",(1800.,1850.)),("M2",1.,"p1",(5100.,5150.)),
       ("M3",1.,"f",(1550.,1600.)),("M3",1.,"p1",(3700.,3750.)),
       ("M2",.55,"historical_flip",(3000.,3050.)),("M3",.495,"historical_flip",(2150.,2200.)),
       ("M3",.495,"reverse_flip",(4700.,4750.)),("M3",.75,"historical_flip",(2300.,2350.))]
cache={}
for name,factor,label,br in cases:
    law="rapid" if name=="M2" else "slow";key=f"{name}:{factor}:{label}"
    if (name,factor) not in cache:
        s,d=make(name,factor);tov,_=make(name,factor,rtol=7.5e-11,atol=7.5e-12);ro,meta=roundoff_variant(s)
        cache[name,factor]=(s,d,tov,ro,meta)
    s,d,tov,ro,meta=cache[name,factor]
    base=assess_candidate(s,br,law,W)
    p=base["compatibility_polish"]
    f=p["frequency_hz"] if p["status"]==0 else p["trial_frequency_hz"]
    assert f is not None
    variants={}
    for variant,obj,control in (
        ("TOV_tolerance",tov,{"rtol":7.5e-11,"atol":7.5e-12}),
        ("mode_tolerance",settings_variant(s,rtol=2.5e-10,atol=2.5e-13),{"rtol":2.5e-10,"atol":2.5e-13}),
        ("radius_roundoff",ro,meta),
        ("root_xtol_coarse",settings_variant(s,root_xtol_hz=4e-5),{"root_xtol_hz":4e-5}),
        ("root_xtol_fine",settings_variant(s,root_xtol_hz=2.5e-6),{"root_xtol_hz":2.5e-6})):
        q=assess_candidate(obj,br,law,W)
        variants[variant]=dict(control=control,result=q,comparison=delta(base,q,obj,f,law))
    # Compare a single safeguarded Newton suggestion, with no new acceptance
    # criterion, no fallback and no speculative move outside the last bracket.
    D=base.get("derivative",{})
    if D.get("valid") and p["trial_residual"] is not None:
        new=f-p["trial_residual"]/D["slope_per_hz"]
        last=p["last_bracket_hz"]
        if last[0]<new<last[1] and new!=f:
            r=eval_at(s,new,law)
            newton=dict(status="DIAGNOSTIC_PROPOSAL",proposal_hz=new,point=r,
                        improved=bool(r["status"]==0 and abs(r["determinant"])<abs(p["trial_residual"])))
        else:newton=dict(status="OUTSIDE_FINAL_BRACKET_OR_ROUNDED",proposal_hz=new)
    else:newton=dict(status="INVALID_LINEAR_MODEL")
    metamorphic=[]
    # Changes in numerical split and shooting amplitude preserve exact
    # eigenvalue zero set, but may change actual finite arithmetic.
    if factor==1.:
        assert score(base),base
        for mf in (.35,.65):
            q=assess_candidate(s,br,law,W,match_fraction=mf)
            metamorphic.append(dict(kind="match_fraction",control=mf,result=q,delta_hz=None if q["frequency_hz"] is None else q["frequency_hz"]-f))
        for amps in ((2.,.5),(-2.,.5),(1.,1.)):
            j=independent_join(s,f,law,amplitudes=amps)
            fixed_pass=max(abs(j["residual"]),j["join"],j["surface"])<=GATE and j["interface"]<=1e-9
            repolished=sharp_amplitude_repolish(s,br,law,amps)
            drift=None if repolished["frequency_hz"] is None else repolished["frequency_hz"]-f
            metamorphic.append(dict(kind="amplitude",control=amps,fixed_frequency_independent=j,
                fixed_frequency_gate_pass=fixed_pass,repolished=repolished,
                delta_hz=drift,gate_pass=repolished["status"]=="LOCAL_ROOT_DIAGNOSTIC_ADMITTED" and abs(drift)<=.005,
                fixed_frequency_status="ADMITTED" if fixed_pass else "NUMERICALLY_UNRESOLVED_AT_FIXED_FREQUENCY"))
    # Record threshold transitions, do not change historical compatibility.
    # The tested numerical variants include intentionally coarser controls;
    # gate crossing under any variant blocks a robust diagnostic promotion.
    crossings=[k for k,v in variants.items() if score(v["result"])!=score(base)]
    # Local residual/bracket estimates do not include these observed shifts.
    shifts=[abs(v["comparison"]["actual_delta_f_hz"]) for v in variants.values() if v["comparison"]["actual_delta_f_hz"] is not None]
    shifts.extend(abs(x["delta_hz"]) for x in metamorphic if x["delta_hz"] is not None)
    sampled_control_frequency_spread=max(shifts,default=None)
    fixed_amplitude_crossings=sum(x["kind"]=="amplitude" and not x["fixed_frequency_gate_pass"] for x in metamorphic)
    robust=score(base) and not crossings and all(x.get("gate_pass",True) for x in metamorphic)
    if factor==1.:
        assert all(x.get("gate_pass",True) and (x["kind"]!="match_fraction" or
            (score(x["result"]) and abs(x["delta_hz"])<=.005)) for x in metamorphic),(key,metamorphic)
    runs[key]=dict(model=name,factor=factor,label_hint=label,mode_identity="NOT_EVALUATED_N07",source_sha256=d,
        conversion=law,bracket_hz=br,baseline=base,variants=variants,threshold_crossings=crossings,
        sampled_control_frequency_spread_hz=sampled_control_frequency_spread,fixed_amplitude_gate_crossings=fixed_amplitude_crossings,
        safeguarded_newton=newton,metamorphic=metamorphic,status="LOCAL_ROOT_DIAGNOSTIC_ROBUST_IN_TESTED_CONTROLS" if robust else "NUMERICALLY_UNRESOLVED")
    print("SENSITIVITY",key,runs[key]["status"],"crossings",crossings,"slope",base.get("derivative",{}).get("slopes_per_hz"),
          "predicted/actual",[(k,v["comparison"]["predicted_delta_f_hz"],v["comparison"]["actual_delta_f_hz"]) for k,v in variants.items()],flush=True)
OUT.write_text(json.dumps(dict(schema="ns_cowling.n06.perturbations.v1",status="PASS_SCOPED",cases=runs,
    scope="sampled diagnostics; no absolute bound; no branch relabel; residual and uncertainty thresholds unchanged"),indent=2,allow_nan=False)+"\n")
