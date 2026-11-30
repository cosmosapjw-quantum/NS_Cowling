#!/usr/bin/env python3
"""N00 bounded C20 reproduction: two locked factor-1 anchors only.
Invoke from repository root with OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=MKL_NUM_THREADS=1.
Original source, settings and selector are unchanged; only FACTORS is restricted.
"""
from pathlib import Path
import hashlib, json, gzip, math, sys, time
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"scripts"))
import run_c17_extended_density as original
HIST=ROOT/"data/cowling_c17_extended_branch_20261122/REAL_P2_INITIAL"
OUT=Path(sys.argv[1]).resolve()
OUT.mkdir(parents=True,exist_ok=False)
original.FACTORS=(1.0,)
expected={"M2":"59ec3b385a63e20504774b89d247fc6b75dd5d301de8529ba077aee5159ec8d1","M3":"4223df35081232cfede77e7580a2ea780b75206e9071793d9a3dc2e1c76473d6"}
summary={}
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rel(x,y): return abs(x-y)/max(abs(y),1e-300)
def check(cond,msg):
    if not cond: raise RuntimeError(msg)
start=time.monotonic()
for model in ("M2","M3"):
    ref=HIST/f"{model}.json"
    check(sha(ref)==expected[model],"historical anchor bytes mismatch")
    check(original.MODELS[model]["conversion"]=={"M2":"rapid","M3":"slow"}[model],"conversion")
    target=OUT/f"{model}.json"
    original.run(model,target)
    old=json.loads(ref.read_bytes()); new=json.loads(target.read_bytes())
    a=next(x for x in old["densities"] if x["density_factor"]==1.0)
    check(len(new["densities"])==1,"unexpected number of densities")
    b=new["densities"][0]
    check(b["density_factor"]==1.0 and b["n_c_fm3"]==a["n_c_fm3"],"anchor identity")
    for k in ("original_source_archive_sha256","source_contract_sha256","conversion","kind","physical_scope"):
        check(old[k]==new[k],f"{model} {k}")
    s0=json.loads(gzip.decompress((HIST/f"{model}_all_scan_points.json.gz").read_bytes()))["1.00000"]
    s1=json.loads(gzip.decompress((OUT/f"{model}_all_scan_points.json.gz").read_bytes()))["1.00000"]
    check(len(s0)==len(s1)==111,"finite scan coverage")
    bg={k:rel(b[k],a[k]) for k in ("mass_msun","radius_km","compactness","maxwell_interface_r_km")}
    check(all(math.isfinite(x) and x<=2e-7 for x in bg.values()),f"{model} background")
    for k in ("local_branch_classification","mode_order_valid","scan_point_failures","scan_sign_change_candidate_count","source_restart_count"):
        check(a[k]==b[k],f"{model} {k}")
    mode_diff={}
    for mode in ("f","p1"):
        x,y=a["local_branches"][mode],b["local_branches"][mode]
        for k in ("status","W_nodes","V_nodes","candidate_index"):
            check(x[k]==y[k],f"{model}/{mode}/{k}")
        f0,f1=x["frequency_hz"],y["frequency_hz"]
        check(math.isfinite(f1) and abs(f1-f0)<=0.005,f"{model}/{mode} frequency")
        mode_diff[mode]={"historical_hz":f0,"fresh_hz":f1,"abs_delta_hz":abs(f1-f0),"status":y["status"]}
    check(len(a["candidate_eigenvalues"])==len(b["candidate_eigenvalues"]),"candidate count")
    root_delta=[]
    for x,y in zip(a["candidate_eigenvalues"],b["candidate_eigenvalues"]):
        for k in ("status","bracket_hz","W_nodes","V_nodes"):
            check(x.get(k)==y.get(k),f"{model} candidate {k}")
        if y["status"]=="PHYSICAL_ROOT_ADMITTED":
            check(math.isfinite(y["frequency_hz"]) and abs(x["frequency_hz"]-y["frequency_hz"])<=0.005,"candidate frequency")
            check(math.isfinite(y["relative_join_mismatch"]) and y["relative_join_mismatch"]<1e-5,"join")
            root_delta.append(abs(x["frequency_hz"]-y["frequency_hz"]))
    det=[]
    for x,y in zip(s0,s1):
        for k in ("frequency_hz","status","source_restarts"):
            check(x[k]==y[k],f"{model} scan {k}")
        if y["status"]==0:
            check(math.isfinite(y["determinant"]) and math.isfinite(x["determinant"]),"finite determinant")
            det.append(abs(x["determinant"]-y["determinant"]))
    summary[model]={"fresh_mass_msun":b["mass_msun"],"fresh_radius_km":b["radius_km"],
       "background_relative_delta":bg,"modes":mode_diff,"raw_candidates":len(b["candidate_eigenvalues"]),
       "candidate_statuses":[x["status"] for x in b["candidate_eigenvalues"]],
       "max_admitted_candidate_frequency_delta_hz":max(root_delta,default=0.0),
       "scan_shots":len(s1),"max_successful_scan_determinant_delta":max(det,default=0.0),
       "anchor_record_exact_equal":a==b,"scan_exact_equal":s0==s1,
       "reference_sha256":sha(ref),"output_sha256":sha(target)}
    print("ANCHOR_COMPARISON",model,summary[model],flush=True)
(OUT/"comparison.json").write_text(json.dumps({"scope":"C20 two-anchor replay, no absolute accuracy claim","status":"PASS_SCOPED","cases":summary,"wall_seconds":time.monotonic()-start},indent=2,allow_nan=False)+"\n")
