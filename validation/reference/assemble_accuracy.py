"""Assemble N09 results from authenticated actual controls and prior receipts."""
import json,hashlib,math,sys,gzip,collections
from pathlib import Path
import numpy as np
from accuracy_budget import design,validate_population,sampled_budget,disposition,validate_case_matrix
ROOT=Path(__file__).resolve().parents[2];A=ROOT/"artifacts/production";O=Path(sys.argv[1]).resolve()
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,d):p.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
m=read(ROOT/"specs/production/benchmark_matrix.json");i=read(A/"N07/mode_identity.json")["fixed_matrix_cases"]
r=read(A/"N08/independent_results.json")["cases"];cmp=read(A/"N08/native_comparison.json")["cases"]
ref=read(O/"source_reference.json");rp=json.loads(gzip.decompress((O/"source_reference_profiles.json.gz").read_bytes()))
assert sha(O/"source_reference_profiles.json.gz")==ref["profile_sha256"]
p7=json.loads(gzip.decompress((A/"N07/profiles.json.gz").read_bytes()))
b3=read(A/"N03/background_refinement.json")
sources={k:(i[k]["source_sha256"] if k in ("B09","B10","B13") else sha(ROOT/"validation/reference/analytic_fixtures.json")) for k in m["cohorts"]["accuracy"]}
builds={};build_receipts={}
for p in (O/"jobs").glob("build_*.json"):
    d=read(p);assert d["exit_code"]==0
    for f,h in d["source_hashes"].items():assert sha(ROOT/f)==h
    assert sha(O/"jobs"/("binary_"+d["profile"]+".so"))==d["sha256"]
    builds[d["profile"]]=d["sha256"];build_receipts[d["profile"]]=dict(path=str(p.relative_to(ROOT)),sha256=sha(p))
paths=list(sorted((O/"jobs").glob("B*.json")))
jobs=validate_population([read(p) for p in paths],m,sources,builds)
# Guard exact source/model and phase signature identity rather than
# aggregate node count alone. The independent reference remains separate.
for (key,tag),v in jobs.items():
    ctl=v["control"];cfg=v.get("actual_tov_config")
    if v["status"]!="evaluated":continue
    assert cfg["r0_km"]==ctl["center_r0_km"] and cfg["rtol"]==ctl["TOV_rtol_atol"][0] and cfg["atol"]==ctl["TOV_rtol_atol"][1]
    assert cfg["native_samples"]==ctl["source_auxiliary_sampling"]
    assert v["surface_h"]==cfg["surface_h"]
    for label,q in v["modes"].items():
        if q["status"]!="evaluated":continue
        assert q["bracket_hz"][0]<=q["frequency_hz"]<=q["bracket_hz"][1]
        if key in ("B09","B10","B13"):
            old=i[key]["labels"][label]
            assert old["status"]=="identified"
            candidate=next(x for x in i[key]["candidates"] if x["candidate_id"]==old["candidate_id"])
            assert q["signature"]==candidate["signature"]

def ref_obs(z,u,**kw):return dict(status="matched",value=float(z),uncertainty=float(u),**kw)
def ref_analytic(key,l):
    q=r[key];j=int(l=="p1")
    return ref_obs(q["reference"]["modes"][j]["frequency_hz"],q["sampled_reference_sensitivity_hz"][j],
        method="N08 independent scalar Galerkin",case=key,source_sha256=sha(A/"N08/independent_results.json"))
def analytic_bg(key,var):
    q=r[key];v=q["reference"]["background"][var]
    u=max(abs(a["result"]["background"][var]-v) for a in q["refinements"])
    return ref_obs(v,u,method="N08 radial TOV",case=key)
def w_overlap(native_rows,reference):
    z=np.linspace(0,1,257);vals=[]
    for phase,v in enumerate(reference):
        rr=[x for x in native_rows if x.get("phase_index",0)==phase]
        if len(rr)<3:return None
        x=np.array([a["r_km"] for a in rr]);w=np.array([a["W"] for a in rr])
        # Collapse same-radius numerical joins, never cross a Maxwell jump.
        x,ix=np.unique(x,return_index=True);w=w[ix]
        y=np.array(v["r_km"]);u=np.array(v["W"])
        aa=np.interp(z,(x-x[0])/(x[-1]-x[0]),w)
        bb=np.interp(z,(y-y[0])/(y[-1]-y[0]),u)
        na=np.trapezoid(aa*aa,z);nb=np.trapezoid(bb*bb,z)
        if min(na,nb)<=0:return None
        vals.append(float(abs(np.trapezoid(aa*bb,z))/math.sqrt(na*nb)))
    return vals
def source_match(key,l):
    q=i[key]["labels"][l];r0=ref["cases"][key]
    if q["status"]!="identified":return dict(status="unresolved",reason=q["reason"],reference_candidates=r0.get("levels",[{}])[-1].get("modes",[]))
    if r0["status"]!="EVALUATED_REFERENCE":return dict(status="unresolved",reason="REFERENCE_EXECUTION_FAILURE")
    c=next(x for x in i[key]["candidates"] if x["candidate_id"]==q["candidate_id"])
    sig=c["signature"];profile=p7[c["resolutions"]["360"]["profile_key"]]["profile"];rows=[]
    for v in r0["levels"]:
        eligible=[]
        for j,x in enumerate(v["modes"]):
            if x["W_by_phase"]!=sig["W_by_phase"] or x["V_by_phase"]!=sig["V_by_phase"]:continue
            if not 500<=x["frequency_hz"]<=6000:continue
            ov=w_overlap(profile,rp[x["profile_key"]])
            if ov and min(ov)>=.95 and x["matrix_residual"]<=1e-8:eligible.append(dict(order=j+1,frequency_hz=x["frequency_hz"],overlap=ov,matrix_residual=x["matrix_residual"],profile_key=x["profile_key"]))
        if len(eligible)!=1:return dict(status="unresolved",reason="NO_UNIQUE_INDEPENDENT_SIGNATURE_SHAPE_MATCH",level=v["N"],eligible=eligible,prior_levels=rows)
        rows.append(dict(N=v["N"],**eligible[0]))
    if len({x["order"] for x in rows})!=1:return dict(status="unresolved",reason="REFERENCE_ORDER_CHANGED",levels=rows)
    f=rows[-1]["frequency_hz"];u=max(abs(x["frequency_hz"]-f) for x in rows)
    return ref_obs(f,u,method="independent raw EOS radial DOP853 / phase-fitted scalar Galerkin",levels=rows,source_sha256=r0["source_sha256"],
                   N07_candidate_id=c["candidate_id"],order_in_sampled_eigenpairs=rows[-1]["order"],scope="sampled mesh/background control envelope, no complete spectrum")
def source_bg(key,var):
    q=ref["cases"][key]
    if q["status"]!="EVALUATED_REFERENCE":return None
    vals=[x[var] for x in q["levels"]]
    return ref_obs(vals[-1],max(abs(x-vals[-1]) for x in vals),method="independent raw EOS radial DOP853",source_sha256=q["source_sha256"])
rows=[];failed=[]
for c in m["cases"]:
    key=c["id"];obs={}
    if key in m["cohorts"]["accuracy"]:
        d={tag:jobs[key,tag] for tag in design(m)}
        k=d["baseline"]["reference_key"]
        for field,var in (("mass","M_geom_km"),("radius","R_km"),("f","f"),("p1","p1")):
            freq=field in ("f","p1")
            values={tag:(v["modes"].get(field,{}).get("frequency_hz") if freq else v.get(var)) for tag,v in d.items()}
            est={tag:v["modes"].get(field,{}).get("local_root_estimate_hz") for tag,v in d.items()} if freq else None
            budget=sampled_budget(values,est if freq and all(x is not None for x in values.values()) else None)
            rr=(source_match(key,field) if freq else source_bg(key,var)) if key in ("B09","B10","B13") else (ref_analytic(k,field) if freq else analytic_bg(k,var))
            obs[field]=disposition(budget,rr,frequency=freq)
            obs[field]["unit"]="Hz" if freq else "geom_km" if field=="mass" else "km"
            for tag,v in d.items():
                if v["status"]!="evaluated" or (freq and v["modes"][field]["status"]!="evaluated"):
                    failed.append(dict(case=key,tag=tag,observable=field,reason=v.get("reason") if v["status"]!="evaluated" else v["modes"][field]["reason"],job_path=str((O/"jobs"/(key+"_"+tag.replace(":","_")+".json")).relative_to(ROOT))))
        status="target_met" if all(v["status"]=="target_met" for v in obs.values()) else "target_not_met" if any(v["status"]=="target_not_met" for v in obs.values()) else "unresolved"
        rows.append(dict(id=key,status=status,observables=obs,controls=16,surface_h=d["baseline"]["surface_h"],reference_key=k,
            source_sha256=sources[key],surface_model="finite_enthalpy_cutoff",scope="fixed-model sampled numerical contract; not exact vacuum accuracy"))
    elif key=="B01":
        a=r[key]["rows"];z=b3["analytic_refinement"]["B01"]
        for l,var in (("mass","M_rel"),("radius","R_rel")):
            err=max(q["errors"][var] for q in a)
            old=max(x["errors"]["M_relative" if l=="mass" else "R_relative"] for v in z["axes"].values() for x in v)
            obs[l]=dict(status="target_met" if max(err,old)<=1e-6 else "target_not_met",relative_reference_error=err,prior_N03_relative_max=old,target=1e-6,scope="N03 finite-cutoff analytic background and N08 exact uniform background")
        obs.update(f=dict(status="not_applicable"),p1=dict(status="not_applicable"))
        rows.append(dict(id=key,status="target_met" if all(x["status"] in ("target_met","not_applicable") for x in obs.values()) else "target_not_met",observables=obs,test_only=True,controls=0))
    elif key=="B02":
        x=r[key]["rows"][-1];obs["f"]=dict(status="target_met" if x["relative_difference"]<=.001 else "target_not_met",reference_hz=x["result"]["modes"][0]["frequency_hz"],analytic_limit_hz=x["analytic_newtonian_hz"],relative_model_difference=x["relative_difference"],scope="Newtonian limit comparison not exact relativistic numerical error")
        obs.update(mass=dict(status="not_applicable"),radius=dict(status="not_applicable"),p1=dict(status="not_applicable"))
        rows.append(dict(id=key,status=obs["f"]["status"],observables=obs,test_only=True,controls=0))
    elif key=="B06":
        for l in ("f","p1"):
            q=cmp[key]["comparison"][l];obs[l]=dict(status="unresolved",reason="OUTSIDE_SIX_CASE_N09_CONTROL_COHORT",prior_N08_sampled_comparison=q,reference=ref_analytic(key,l))
        for l,v in (("mass","M_geom_km"),("radius","R_km")):
            obs[l]=dict(status="unresolved",reason="OUTSIDE_SIX_CASE_N09_CONTROL_COHORT",reference=analytic_bg(key,v),prior_N03=b3["analytic_refinement"][key]["reference"])
        rows.append(dict(id=key,status="unresolved",observables=obs,controls=0,scope="prior N03/N08 evidence retained; no new 16-control certificate"))
    elif key in ("B07","B08","B11","B12","B14"):
        q=ref["cases"][key]
        for l,var in (("mass","M_geom_km"),("radius","R_km")):obs[l]=dict(status="unresolved",reason="OUTSIDE_SIX_CASE_N09_CONTROL_COHORT",reference=source_bg(key,var))
        for l in ("f","p1"):
            obs[l]=dict(status="unresolved",reason=i[key]["labels"][l]["reason"] if i[key]["labels"][l]["status"]!="identified" else "OUTSIDE_SIX_CASE_N09_CONTROL_COHORT",
                        prior_N07=i[key]["labels"][l],independent_reference=source_match(key,l))
        rows.append(dict(id=key,status="unresolved",observables=obs,controls=0,reference_spectrum=q,scope="diagnostic case, not newly certified; no upward relabel"))
    else:
        rows.append(dict(id=key,status="physics_source_rejection" if key=="B15" else "unsupported",observables={l:dict(status="not_applicable",value=None) for l in ("mass","radius","f","p1")},controls=0,
                         evidence="actual test_native_rejection and test_scope in final regression",variants=c["variants"],scope="negative-control rejection, no admitted observables"))
validate_case_matrix(rows,[q["id"] for q in m["cases"]])
write(O/"failed_controls.json",dict(schema="ns_cowling.n09.failed_controls.v1",controls=failed,failed_count=len(failed),
    reference_scope_limits=[q["id"] for q in rows if q["status"]=="unresolved"],negative_cases=["B15","B16"],
    note="Do not reinterpret missing frequency as zero; source representation/model and historical failures retained."))
write(O/"accuracy_matrix.json",dict(schema="ns_cowling.n09.accuracy_matrix.v1",cases=rows,
    cohort=m["cohorts"]["accuracy"],actual_jobs=len(jobs),job_hashes={str(p.relative_to(ROOT)):sha(p) for p in paths},
    build_receipts=build_receipts,build_hashes=builds,source_reference_sha256=sha(O/"source_reference.json"),
    historical_N07_sha256=sha(A/"N07/mode_identity.json"),N08_sha256=sha(A/"N08/independent_results.json"),
    surface_model_sensitivity=dict(N03=b3["surface_cutoff"],N09_reference=read(O/"surface_reference.json"),
        B03_B04_cutoff_shifts={k:r[k]["zero_surface_model_shift_hz"] for k in ("B03_cut","B04_cut")},included_in_fixed_model_budget=False),
    uncertainty_separation=dict(source_law="UNKNOWN",physical_EOS_representation="UNKNOWN: exact same declared piece laws, cannot infer microscopic interpolation/model uncertainty",
       source_auxiliary_sampling="measured native sampled source and TOV dense-grid effect; not independent source law error",
       surface_model="separate finite cutoff model sensitivity; no vacuum accuracy for tabular source",
       Cowling_model="UNKNOWN for source EOS; rounded full GR literature difference not numeric error",closure_model="UNKNOWN outside Gamma1=Gamma_eq",reference="sampled independent controls only"),
    targets=dict(smooth_background_relative=1e-6,identified_frequency="max(0.1 Hz,1e-4 abs(f))",reference_comparison="max(0.3 Hz,3e-4 abs(f))"),
    status="EVALUATED_SCOPED_MATRIX",release="NOT_CERTIFIED"))
for q in rows:
    print(q["id"],q["status"],[(k,v["status"],v.get("comparison_sum"),v.get("reason")) for k,v in q["observables"].items()],flush=True)
print("FAILED_CONTROLS",len(failed),"MATRIX",len(rows))
