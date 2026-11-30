"""Bounded N07 source identity diagnostics; no full 40-star ODE replay."""
import collections,ctypes as ct,gzip,hashlib,json,math,sys,time,importlib.util
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"python_frontend/tests/production"))
from test_native_source_state import load,NCS
from compose_eos.stellar_cowling import CowlingSettings
from compose_eos.stellar_cowling_tov_native import solve_tov_contract
from compose_eos.stellar_cowling_native import NativeCowlingDVODE
from compose_eos.stellar_sharp_native import NativeSharpCowlingDVODE
from compose_eos import stellar_cowling_native as native
from compose_eos.mode_identity import (candidate_id,prepare_profile,kinetic_pair,phase_signature,legacy_shape,
                                      select_identity,ModeIdentityError)
from compose_eos.root_conditioning import assess_candidate,search_sharp_window
from compose_eos.cowling_operator_contract import profile_kinetic_product
OUT=Path(sys.argv[1])
A=ROOT/"artifacts/production"
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
def sha_obj(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(",",":"),allow_nan=False).encode()).hexdigest()
admitted={"LOCAL_NODE_CONTINUATION_ADMITTED","OVERLAP_AND_NODE_CONTINUATION_ADMITTED"}
HIST={};replayed={}
# Independently call the existing native selector on the original saved
# candidates and overlap receipts (not a reconstruction of discarded profiles).
for model in ("M2","M3"):
    c17=ROOT/"data/cowling_c17_extended_branch_20261122/REAL_P2_INITIAL"/(model+".json")
    c19=A/"N06/historical/c19_baseline_1p"/(model+".json")
    d=read(c19);old=read(c17);HIST[model]=d
    assert d["source_contract_sha256"]==old["source_contract_sha256"]
    assert len(d["densities"])==len(old["densities"])==20
    rows=[]
    for x,y in zip(d["densities"],old["densities"]):
        assert x["density_factor"]==y["density_factor"]
        cs=x["candidate_eigenvalues"]
        assert len(cs)==len(y["candidate_eigenvalues"])
        assert [z["status"] for z in cs]==[z["status"] for z in y["candidate_eigenvalues"]]
        for label,b in x["local_branches"].items():
            b17=y["local_branches"][label]
            assert b["status"]==b17["status"] and b.get("frequency_hz")==b17.get("frequency_hz")
            fp=b.get("predecessor_hz");target=int(label=="p1")
            if fp is None:
                assert b["status"]=="BLOCKED_PREVIOUS_NOT_PHYSICALLY_ADMITTED"
                result="BLOCKED_PREVIOUS_NOT_PHYSICALLY_ADMITTED";idx=-1;status=None
            else:
                n=len(cs)
                f=np.ascontiguousarray([z.get("frequency_hz",sum(z["bracket_hz"])/2) for z in cs],float)
                w=np.ascontiguousarray([z.get("W_nodes",-1) for z in cs],np.int32)
                v=np.ascontiguousarray([z.get("V_nodes",-1) for z in cs],np.int32)
                ok=np.ascontiguousarray([0 if z["status"]=="PHYSICAL_ROOT_ADMITTED" else 1 for z in cs],np.int32)
                i,st=ct.c_int(-1),ct.c_int(-1)
                if x["density_factor"]==1.:
                    with native._LOCK:
                        native._native_library().cowling_native_select_mode_branch(n,f,w,v,ok,target,fp,.12,ct.byref(i),ct.byref(st))
                    result="LOCAL_NODE_CONTINUATION_ADMITTED" if st.value==0 else "NO_ELIGIBLE_NODE_IDENTIFIED"
                else:
                    hi=np.full(n,-1.);lo=np.full(n,-1.);diags={}
                    if "cross_density_shape_overlap" in b:diags[b["candidate_index"]]=b["cross_density_shape_overlap"]
                    for q in b.get("candidate_overlap_diagnostics",[]):diags[q["candidate_index"]]=q["diagnostic"]
                    elig=np.flatnonzero((ok==0)&(w==target)&(v==target)&(np.abs(f-fp)<=.12*fp))
                    # No hidden competing eligible candidate in these saved
                    # records. Verify every eligible overlap is actually saved.
                    assert all(int(k) in diags for k in elig),(model,x["density_factor"],label,elig,diags)
                    for k,q in diags.items():
                        if q["status"]=="FORTRAN_SHAPE_OVERLAP_EVALUATED":hi[k]=q["high_phase_overlap"];lo[k]=q["low_phase_overlap"]
                    with native._LOCK:
                        native._native_library().cowling_native_select_mode_branch_overlap(n,f,w,v,ok,hi,lo,target,fp,.12,.95,ct.byref(i),ct.byref(st))
                    result={0:"OVERLAP_AND_NODE_CONTINUATION_ADMITTED",3:"AMBIGUOUS_ROOTS_WITH_VALID_OVERLAP",4:"NO_NODE_FREQUENCY_CANDIDATE",5:"PHASE_SHAPE_OVERLAP_BELOW_THRESHOLD"}[st.value]
                idx=i.value;status=st.value
                assert result==b["status"],(model,x["density_factor"],label,result,b)
                if result in admitted:assert idx==b["candidate_index"] and f[idx]==b["frequency_hz"]
            rows.append(dict(density_factor=x["density_factor"],label=label,legacy_decision=b,
                             replay_status=result,selector_status=status,selected_index=idx,
                             new_identity_status="NOT_RECOMPUTED_FROM_DISCARDED_PROFILE",
                             scope="native selector replay from immutable saved candidate/overlap receipts"))
    # Check the anchored direction/predecessor chain, including blocked gaps.
    by={r["density_factor"]:r for r in d["densities"]}
    for label in ("f","p1"):
        for seq in (sorted((k for k in by if k<1),reverse=True),sorted(k for k in by if k>1)):
            prev=by[1.]["local_branches"][label]["frequency_hz"]
            for k in seq:
                b=by[k]["local_branches"][label]
                assert b.get("predecessor_hz")==prev
                prev=b["frequency_hz"] if b["status"] in admitted else None
    replayed[model]=dict(C17_sha256=sha(c17),C19_sha256=sha(c19),rows=rows,
                         counts=dict(collections.Counter(x["replay_status"] for x in rows)))
assert sum(len(x["rows"]) for x in replayed.values())==80
assert sum(x["replay_status"] in admitted for v in replayed.values() for x in v["rows"])==59
write(OUT/"historical_selector_replay.json",dict(status="PASS_SCOPED",models=replayed,decisions=80,admitted=59,not_admitted=21,
     note="Actual native selector replay using historical recorded overlaps; no claim of new 40-star profile integration"))
print("HISTORICAL",80,59,21,flush=True)

COV=read(A/"N06/root_coverage.json")["cases"]
SENS=read(A/"N06/root_sensitivity.json")["cases"]
matrix=read(ROOT/"specs/production/benchmark_matrix.json")
cases={};profiles={};working={};timing={}
BASE=CowlingSettings(surface_h=3e-8,rtol=1e-9,atol=1e-12,max_step_h=.002,root_xtol_hz=1e-5)
W=(500.,6000.)
RES=(180,360,720)
def historical(model,factor):
    return next((x for x in HIST[model]["densities"] if x["density_factor"]==factor),None)
def make(model,factor=None,no_core=False):
    e,d=load(model);n=.9*e.transitions[0]["n_low"] if no_core else NCS[model]*factor
    star=solve_tov_contract(e,n,surface_h=3e-8,native_samples=2049,rtol=3e-10,atol=3e-11,max_step_h=.004)
    law="not_applicable" if no_core else HIST[model]["conversion"]
    s=NativeCowlingDVODE(star,BASE,samples=4097) if no_core else NativeSharpCowlingDVODE(star,BASE,samples=4097,coefficient_backend="native_source_cs2",source_restart_relative_jump=.01)
    bgid=sha_obj(dict(source_sha256=d,n_c_fm3=n,config=star.config,mass_geom_km=star.mass_geom_km,radius_km=star.radius_km,law=law))
    return s,d,law,bgid
def sensitivity_override(model,factor,q):
    for x in SENS.values():
        if x["model"]!=model or x["factor"]!=factor or x["status"]!="NUMERICALLY_UNRESOLVED":continue
        a,b=x["bracket_hz"];f=q.get("trial_frequency_hz")
        if f is not None and a<=f<=b:return x["status"]
    return None
def physical_candidate(s,d,law,bgid,model,factor,q,key):
    br=q["bracket_hz"];cid=candidate_id(model,factor,br,d)
    r=dict(candidate_id=cid,bracket_hz=br,frequency_hz=q.get("frequency_hz"),
           trial_frequency_hz=q.get("trial_frequency_hz"),numerical_status=q["status"],
           numerical_reason=q.get("reason"),source_sha256=d,background_id=bgid,conversion=law,
           N06_root_evidence=q,accuracy_N09=None,identity_status="candidate_only")
    if q["status"]!="LOCAL_ROOT_DIAGNOSTIC_ADMITTED":
        r["identity_status"]="identity_unresolved";r["reason"]="UPSTREAM_NUMERICAL_UNRESOLVED"
        return r,{}
    override=sensitivity_override(model,factor,q)
    if override:
        r["numerical_status"]="NUMERICALLY_UNRESOLVED"
        r["numerical_reason"]="N06_CONTROL_SENSITIVITY_UNRESOLVED"
        r["frequency_hz"]=None;r["identity_status"]="identity_unresolved";r["reason"]=r["numerical_reason"]
        return r,{}
    pack={};r["resolutions"]={}
    for n in RES:
        t=time.perf_counter()
        try:
            m=s.solve_mode(tuple(br),profile_points=n,root_backend="fortran") if law=="not_applicable" else s.solve_mode(tuple(br),conversion=law,profile_points=n,root_backend="fortran_source_exact")
            assert abs(m["frequency_hz"]-q["frequency_hz"])<=.005
            assert abs(m["matching_residual"])<=1e-5 and m["relative_join_mismatch"]<=1e-5
            assert m["surface_BC_relative"]<=1e-5
            j=m.get("interface_junctions",[])
            assert all(max(x["traction_relative_residual"],x["kinematic_relative_residual"])<=1e-9 for x in j)
            profile=prepare_profile(s.background,m["profile"],background_id=bgid)
            sig=phase_signature(profile)
            legacy_nodes=(m["W_nodes"],m["V_nodes"]) if law=="not_applicable" else (m["W_nodes_per_phase"],m["V_nodes_per_phase"])
            kin=kinetic_pair(profile)
            ref=profile_kinetic_product(s.background,m["profile"])
            assert abs(kin["K_a_geom_km3"]/ref["K_a_geom_km3"]-1)<=2e-12
            assert np.allclose(kin["phase_fraction_a"],ref["phase_fraction_a"],rtol=2e-12,atol=1e-15)
            raw=dict(profile=m["profile"],phase_order=sig["phase_order"],weight_geom_km2=profile.weight.tolist(),
                     canonical_radius_km=profile.r.tolist(),convention="W_peak=1 km^3, exported W dimensionless, V_km_inverse km^-1")
            pk=key+":"+cid+":"+str(n);profiles[pk]=raw
            r["resolutions"][str(n)]=dict(status="PROFILE_EVALUATED",frequency_hz=m["frequency_hz"],signature=sig,
                  legacy_aggregate_nodes=list(legacy_nodes),kinetic=kin,reference_N04=ref,profile_key=pk,profile_sha256=sha_obj(raw),
                  profile_samples=len(m["profile"]),matching_residual=m["matching_residual"],join=m["relative_join_mismatch"],
                  surface=m["surface_BC_relative"],interface_junctions=j,wall_s=time.perf_counter()-t)
            pack[n]=profile
        except (ValueError,RuntimeError,AssertionError) as exc:
            r["resolutions"][str(n)]=dict(status="PROFILE_UNRESOLVED",reason=str(exc),wall_s=time.perf_counter()-t)
    if len(pack)!=len(RES):
        r["signature"]=None;r["identity_status"]="identity_unresolved";r["reason"]="PROFILE_RECONSTRUCTION_OR_NORM_FAILED"
    else:
        sigs=[r["resolutions"][str(n)]["signature"] for n in RES]
        legacy=[r["resolutions"][str(n)]["legacy_aggregate_nodes"] for n in RES]
        if any(x!=sigs[1] for x in sigs) or any(x!=[sigs[i]["W_total"],sigs[i]["V_total"]] for i,x in enumerate(legacy)):
            r["signature"]=None;r["identity_status"]="identity_unresolved";r["reason"]="NODE_SIGNATURE_OR_RESOLUTION_CHANGED"
        else:
            r["signature"]=sigs[1];r["kinetic"]=r["resolutions"]["360"]["kinetic"]
            r["reason"]="LOCAL_PROFILE_NOT_YET_IDENTIFIED"
    return r,pack
def star_case(key,model,factor=None,*,no_core=False,root_rows=None,auxiliary=False):
    s,d,law,bgid=make(model,factor,no_core)
    t=time.perf_counter()
    if root_rows is None:
        # Explicit finite window for B14 and the bounded midpoint; historical
        # predecessor replay only uses stored physically admitted branch brackets.
        old=historical(model,factor) if factor is not None else None
        if auxiliary and old is not None:
            indices=sorted({v["candidate_index"] for v in old["local_branches"].values() if v["status"] in admitted})
            root_rows=[assess_candidate(s,old["candidate_eigenvalues"][i]["bracket_hz"],law,W) for i in indices]
        else:
            root_rows=search_sharp_window(s,W,conversion=law,frequency_unit="Hz",initial_step_hz=50.,refinement_levels=1,max_points=2048)["candidates"]
    results=[];pairs={}
    factor_id=factor if factor is not None else "no_core"
    for q in root_rows:
        r,p=physical_candidate(s,d,law,bgid,model,factor_id,q,key)
        results.append(r);pairs[r["candidate_id"]]=p
    result=dict(case=key,model=model,factor=factor,source_sha256=d,conversion=law,background_id=bgid,
        n_c_fm3=s.background.central_density_fm3,radius_km=s.background.radius_km,
        interface_r_km=s.background.interfaces[0]["r_km"] if s.background.interfaces else None,
        candidates=results,labels={},historical_labels=historical(model,factor)["local_branches"] if historical(model,factor) else None,
        wall_s=time.perf_counter()-t,scope="bounded source-local profile reconstruction; N09 accuracy pending")
    cases[key]=result;working[key]=pairs
    print("PROFILE_CASE",key,"roots",len(results),"profiles",sum(bool(x.get("signature")) for x in results),
          "unresolved",collections.Counter(x.get("reason") for x in results if x["identity_status"]=="identity_unresolved"),flush=True)
    return result
def candidate_runtime(key,r):
    z=dict(r);p=working[key][r["candidate_id"]]
    if 360 in p:z["profile"]=p[360]
    return z
def reference_from_history(key,label):
    row=cases[key];old=row["historical_labels"][label]
    if old["status"] not in admitted:return None
    match=[x for x in row["candidates"] if x.get("signature") is not None and x["numerical_status"]=="LOCAL_ROOT_DIAGNOSTIC_ADMITTED" and abs(x["frequency_hz"]-old["frequency_hz"])<=.005]
    if len(match)!=1:return None
    z=candidate_runtime(key,match[0]);z["historical_predecessor"]=old
    return z
def edge_diagnostics(pk,ref,key,c):
    a=working[pk][ref["candidate_id"]];b=working[key][c["candidate_id"]]
    levels=[]
    for n in RES:
        if n not in a or n not in b:continue
        t=time.perf_counter();w=legacy_shape(a[n],b[n]);k=kinetic_pair(a[n],b[n],transport_intervals=128)
        levels.append(dict(profile_points=n,legacy=w,kinetic=k,wall_s=time.perf_counter()-t))
    grids=[dict(intervals=g,kinetic=kinetic_pair(a[360],b[360],transport_intervals=g)) for g in (64,128,256)] if 360 in a and 360 in b else []
    return dict(levels=levels,transport_grid_refinement=grids,transport="linear phasewise areal radius with kinetic half-density",
        norm_is_identity_gate=False,phasewise_W_threshold=.95)
def label_edge(pk,key,label,ref=None):
    target=int(label=="p1")
    ref=reference_from_history(pk,label) if ref is None else ref
    cs=[];diagnostics=[]
    for r in cases[key]["candidates"]:
        c=candidate_runtime(key,r)
        if ref is not None and c.get("signature") is not None and abs(c["frequency_hz"]-ref["frequency_hz"])<=.12*ref["frequency_hz"] and c["signature"]["W_total"]==c["signature"]["V_total"]==target:
            try:
                edge=edge_diagnostics(pk,ref,key,c)
                diagnostics.append(dict(candidate_id=c["candidate_id"],**edge))
                c["comparison_samples"]=[x["legacy"] for x in edge["levels"]]
            except (ValueError,RuntimeError) as exc:
                diagnostics.append(dict(candidate_id=c["candidate_id"],reason=str(exc)))
                c["signature"]=None
        cs.append(c)
    decision=select_identity(ref,cs,target)
    decision["predecessor_case"]=pk;decision["diagnostics"]=diagnostics
    return decision
def anchor_label(key,label):
    model=cases[key]["model"];fp=HIST[model]["branch_anchors_hz"][label]
    ref=dict(frequency_hz=fp,candidate_id="historical_anchor:"+model+":"+label)
    return select_identity(ref,[candidate_runtime(key,c) for c in cases[key]["candidates"]],int(label=="p1"),anchor=True)
def mark_labels(key):
    row=cases[key]
    for label,z in row["labels"].items():
        if z["status"]=="identified":
            matches=[x for x in row["candidates"] if x["candidate_id"]==z["candidate_id"]]
            assert len(matches)==1
            matches[0]["identity_status"]="identified";matches[0]["mode_label"]=label
    print("LABELS",key,[(k,v["status"],v.get("reason")) for k,v in row["labels"].items()],flush=True)

for key,m,f in [("B09","M2",1.),("B10","M3",1.),("B11","M2",.55),("B12","M3",.495),("B13","M3",.75)]:
    star_case(key,m,f,root_rows=COV[key]["candidates"])
for key,m in [("B07","M2"),("B08","M3")]:
    star_case(key,m,no_core=True,root_rows=COV[key]["candidates"])
star_case("B14","M3",1.05)
for key,m,f in [("M2_pre_060","M2",.6),("M3_pre_080","M3",.8),("M3_pre_102","M3",1.02)]:
    star_case(key,m,f,auxiliary=True)
# The previous C17 bounded experiment used exactly these two midpoints.
# Reuse them rather than introduce a new density grid.
star_case("M2_mid_0575","M2",.575,auxiliary=True)
star_case("M3_mid_1035","M3",1.0350000000000001,auxiliary=True)

for key in ("B09","B10"):
    for label in ("f","p1"):cases[key]["labels"][label]=anchor_label(key,label)
    mark_labels(key)
for key,pk in [("B11","M2_pre_060"),("B13","M3_pre_080"),("B14","M3_pre_102")]:
    for label in ("f","p1"):cases[key]["labels"][label]=label_edge(pk,key,label)
    mark_labels(key)
for key in ("B07","B08","B12"):
    for label in ("f","p1"):
        cases[key]["labels"][label]=dict(status="identity_unresolved",reason="NO_ADMITTED_SOURCE_BRANCH_SEED" if key!="B12" else "NEAR_ONSET_PREDECESSOR_UNRESOLVED_AND_ROOT_FAILURES",frequency_hz=None,candidate_id=None,accuracy_N09=None)
    mark_labels(key)
# Separate one-midpoint diagnostics; never rewrite the original direct edge.
midpoints={}
for src,mid,end in [("M2_pre_060","M2_mid_0575","B11"),("M3_pre_102","M3_mid_1035","B14")]:
    z=label_edge(src,mid,"p1")
    q=None
    if z["status"]=="identified":
        r=next(x for x in cases[mid]["candidates"] if x["candidate_id"]==z["candidate_id"])
        q=label_edge(mid,end,"p1",ref=candidate_runtime(mid,r))
    midpoints[end]=dict(first_hop=z,second_hop=q,midpoint=mid,original_direct_decision=cases[end]["labels"]["p1"],
        status="TWO_HOP_DIAGNOSTIC_IDENTIFIED" if q and q["status"]=="identified" else "MIDPOINT_PATH_UNRESOLVED",
        historical_direct_decision_unchanged=True)
    print("MIDPOINT",end,midpoints[end]["status"],flush=True)
# Same-background f/p1 kinetic products on identical physical meshes at
# all three resolutions. Direct K is not cross-star transport.
same={}
for key in ("B09","B10"):
    a,b=[cases[key]["labels"][k]["candidate_id"] for k in ("f","p1")]
    assert a and b
    same[key]=[dict(profile_points=n,**kinetic_pair(working[key][a][n],working[key][b][n])) for n in RES]
    print("SAME_BACKGROUND",key,[(x["profile_points"],x["normalized_abs"]) for x in same[key]],flush=True)
# Explicit fixed matrix rows; analytic cases belong to N08/N09.
for spec in matrix["cases"]:
    key=spec["id"]
    if key not in cases:
        reason="INVALID_INPUT_NEGATIVE_CONTROL" if key=="B15" else "UNSUPPORTED_PHYSICS_NEGATIVE_CONTROL" if key=="B16" else "ANALYTIC_REFERENCE_DEFERRED_N08_N09"
        cases[key]=dict(case=key,labels={l:dict(status="identity_unresolved",reason=reason,candidate_id=None,frequency_hz=None) for l in ("f","p1")},
            scope="not a newly admitted source branch; prior node evidence unchanged")
for key in [x for x in cases if x.startswith(("M2_","M3_"))]:
    cases[key]["labels"]={l:dict(status="candidate_only",reason="AUXILIARY_EDGE_INPUT_NOT_NEW_GLOBAL_LABEL",candidate_id=None,frequency_hz=None) for l in ("f","p1")}
payload=json.dumps(profiles,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
(OUT/"profiles.json.gz").write_bytes(gzip.compress(payload,compresslevel=9,mtime=0))
write(OUT/"mode_identity.json",dict(schema="ns_cowling.n07.mode_identity.v1",status="PASS_SCOPED",release="NOT_CERTIFIED",
    fixed_matrix_cases={x["id"]:cases[x["id"]] for x in matrix["cases"]},
    auxiliary_cases={k:v for k,v in cases.items() if k not in {x["id"] for x in matrix["cases"]}},
    historical_selector_replay_sha256=sha(OUT/"historical_selector_replay.json"),historical_decisions=80,
    same_background_kinetic=same,midpoint_diagnostics=midpoints,profiles_count=len(profiles),
    profiles_gzip_sha256=sha(OUT/"profiles.json.gz"),profiles_content_sha256=hashlib.sha256(payload).hexdigest(),
    resolution_controls=list(RES),transport_grids=[64,128,256],
    gates=dict(legacy_W_high_low=.95,frequency_step=.12,nodal_tolerance=1e-9,matching_join=1e-5),
    scope="source-local identity; original historical decisions not rewritten; N09/N11 pending"))
print("IDENTITY_RECEIPT",len(profiles),"profiles",flush=True)
