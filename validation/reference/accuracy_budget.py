"""Fail-closed finite sampled accuracy budget; not rigorous bounds."""
import math
from collections import Counter
def positive(x):return type(x) in (int,float) and math.isfinite(x) and x>0
def nonnegative(x):return type(x) in (int,float) and math.isfinite(x) and x>=0
def require(ok,msg):
    if not ok:raise ValueError(msg)
def design(matrix):
    axes=matrix["accuracy_design"]["axes"]
    base={a["control"]:a["levels"][1] for a in axes}
    result={"baseline":base}
    for a in axes:
        for k in (0,2):
            result[a["control"]+":"+str(k)]=dict(base,**{a["control"]:a["levels"][k]})
    result["combined_refined"]={a["control"]:a["levels"][2] for a in axes}
    require(len(result)==16,"invalid design")
    return result
def validate_job(row,cid,tag,control,source,build):
    require(row["case"]==cid and row["tag"]==tag and row["control"]==control,"job/control identity")
    require(row["source_sha256"]==source and row["build_sha256"]==build,"source/build mismatch")
    for a in ("center_r0_km","root_xtol_hz"):require(positive(control[a]),"invalid positive control")
    for a in ("TOV_rtol_atol","mode_rtol_atol"):require(len(control[a])==2 and all(positive(x) for x in control[a]),"invalid tolerance")
    for a in ("TOV_geometry_samples","source_auxiliary_sampling"):require(type(control[a]) is int and control[a]>=129,"invalid resolution")
    require(row["status"] in ("evaluated","numerical_unresolved","environment_failure"),"invalid job status")
    if row["status"]!="evaluated":
        require(not any(x.get("status")=="evaluated" for x in row["modes"].values()),"failed job contains success")
        return
    require(positive(row["M_geom_km"]) and positive(row["R_km"]) and positive(row["surface_h"]),"invalid background")
    require(set(row["modes"])=={"f","p1"},"missing declared mode")
    for l,q in row["modes"].items():
        require(q["status"] in ("evaluated","unresolved"),"invalid mode status")
        if q["status"]!="evaluated":
            require(q["frequency_hz"] is None and bool(q.get("reason")),"failed mode must be null with reason")
            continue
        require(q["upstream_identity"] is True and positive(q["frequency_hz"]) and q["reason"] is None,"false mode success")
        require(q["nodes"]==[int(l=="p1")]*2,"wrong nodes")
        for k in ("det","join","surface","interface"):require(nonnegative(q[k]) and q[k]<=(1e-9 if k=="interface" else 1e-5),"physical gate crossed")
        require(q["derivative"]["valid"] and nonnegative(q["local_root_estimate_hz"]),"unresolved derivative")
        if q["shape_vs_N07"] is not None:
            require(all(.95<=q["shape_vs_N07"][k]<=1+1e-12 for k in ("high","low")),"phase overlap threshold")
def validate_population(rows,matrix,source_by_case,build_by_profile):
    expected=design(matrix);cohort=matrix["cohorts"]["accuracy"]
    actual={}
    for row in rows:
        k=(row["case"],row["tag"]);require(k not in actual,"duplicate job")
        require(k[0] in cohort and k[1] in expected,"unexpected job")
        ctl=expected[k[1]]
        validate_job(row,*k,ctl,source_by_case[k[0]],build_by_profile[ctl["arithmetic_profile"]])
        actual[k]=row
    require(set(actual)=={(c,t) for c in cohort for t in expected},"missing job or partial run")
    return actual
def sampled_budget(values,root_estimates=None):
    """All 16 measured controls required. Combined shift is separate test;
    max(sum of per-axis observed deltas, combined shift) avoids pretending
    statistical independence or hiding cancellation. Root local diagnostic
    is added conservatively, not an independent random variance.
    """
    require("baseline" in values and "combined_refined" in values,"missing baseline/combined")
    if any(v is None for v in values.values()):return dict(status="unresolved",value=None,reason="INCOMPLETE_CONTROL_OR_IDENTITY",uncertainty=None)
    require(all(positive(x) for x in values.values()),"nonfinite/nonpositive observable")
    b=values["baseline"];f=values["combined_refined"]
    axes=sorted({k.rsplit(":",1)[0] for k in values if ":" in k})
    require(len(axes)==7 and len(values)==16,"incomplete one-factor design")
    components={a:max(abs(values[a+":0"]-b),abs(values[a+":2"]-b)) for a in axes}
    combined=abs(f-b);u=max(sum(components.values()),combined)
    root=0.
    if root_estimates is not None:
        require(set(root_estimates)==set(values) and all(nonnegative(x) for x in root_estimates.values()),"invalid root estimates")
        root=max(root_estimates.values());u+=root
    return dict(status="evaluated",value=f,baseline=b,uncertainty=u,components=components,combined_shift=combined,
                maximum_local_root_estimate=root if root_estimates is not None else None,
                range=max(values.values())-min(values.values()),dominant_axis=max(components,key=components.get),
                estimator="max(sum of per-axis absolute envelopes, combined shift) + optional max local root estimate",
                scope="finite sampled sensitivity, not statistical RSS or rigorous bound")
def disposition(budget,reference,*,frequency):
    if budget["status"]!="evaluated":return dict(status="unresolved",reason=budget["reason"],numeric_budget=budget,reference=reference)
    f=budget["value"];u=budget["uncertainty"];target=max(.1,1e-4*f) if frequency else 1e-6*f
    if u>target:return dict(status="target_not_met",reason="NATIVE_SAMPLED_SENSITIVITY",numeric_budget=budget,target=target,reference=reference)
    if reference is None or reference.get("status")!="matched":
        return dict(status="unresolved",reason="NO_QUALIFIED_INDEPENDENT_REFERENCE",numeric_budget=budget,target=target,reference=reference)
    require(positive(reference["value"]) and nonnegative(reference["uncertainty"]),"invalid reference receipt")
    v=reference["value"];ur=reference["uncertainty"];gap=abs(v-f)
    compare=max(.3,3e-4*abs(v)) if frequency else 1e-6*abs(v)
    ref_target=max(.1,1e-4*abs(v)) if frequency else 1e-6*abs(v)
    status="target_met" if ur<=ref_target and gap+u+ur<=compare else "target_not_met"
    return dict(status=status,reason=None if status=="target_met" else "INDEPENDENT_COMPARISON_OR_REFERENCE_SENSITIVITY",numeric_budget=budget,
                target=target,reference=reference,reference_target=ref_target,absolute_difference=gap,comparison_sum=gap+u+ur,comparison_target=compare)
def validate_case_matrix(rows,case_ids):
    require(len(rows)==len(case_ids) and len({q["id"] for q in rows})==len(rows),"duplicate or missing cases")
    require(set(q["id"] for q in rows)==set(case_ids),"case identity mismatch")
    for q in rows:
        require(q["status"] in ("target_met","target_not_met","unresolved","not_applicable","physics_source_rejection","unsupported","environment_failure"),"unknown case status")
        if q["status"]=="target_met":
            require(all(v["status"] in ("target_met","not_applicable") for v in q["observables"].values()),"false successful case")
