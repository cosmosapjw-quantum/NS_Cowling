"""Compare G02 re-execution to the historical L campaign.

The two full audit documents differ only in explicitly enumerated native
build-dependent identity leaves. No physics or input numbers are excluded.
Preserve both unmodified documents and report each changed identity.
"""
from pathlib import Path
import hashlib,json,sys
ROOT=Path(__file__).resolve().parents[4]
A=ROOT/"artifacts/full_gr/G02"
R=A/"resume"
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def require(ok,msg):
    if not ok:raise ValueError(msg)
def differences(a,b,path=()):
    if type(a)!=type(b):
        yield path,a,b
    elif isinstance(a,dict):
        require(set(a)==set(b),f"keys differ: {path}")
        for k in a:yield from differences(a[k],b[k],path+(k,))
    elif isinstance(a,list):
        require(len(a)==len(b),f"length differs: {path}")
        for i,(x,y) in enumerate(zip(a,b)):yield from differences(x,y,path+(i,))
    elif a!=b:yield path,a,b

def compare(out):
    old=read(A/"finite_audit.json");new=read(out/"finite_audit.json")
    o=read(A/"L_campaign_result.json");n=read(out/"campaign_result.json")
    require(n["status"]=="PASS_S_CAMPAIGN_REDUCED_ALLOCATION","actual S allocation result")
    p=n["allocation"];require(p["preflight"]=="PASS" and p["required_half_available_bytes"]==4*2**30
        and p["mem_available_bytes"]>=4*2**30 and p["effective_limits"]["memory_gib"]==2,"allocation evidence")
    require(p["allocation_policy_sha256"]==sha(R/"allocation_policy.json"),"policy digest")
    require(n["audit_sha256"]==sha(out/"finite_audit.json") and o["audit_sha256"]==sha(A/"finite_audit.json"),"audit digest")
    require(set(o["source_files"])==set(n["source_files"]),"source population changed")
    runner="artifacts/full_gr/G02/run_material_validation.py"
    require(all(sha(ROOT/k)==h for k,h in n["source_files"].items()),"current source changed")
    require(all(o["source_files"][k]==v for k,v in n["source_files"].items() if k!=runner),"scientific source changed")
    require(o["source_files"][runner]!=n["source_files"][runner],"expected runner revision absent")
    require(len(o["executed_commands"])==len(n["executed_commands"])==3,"command population")
    old_root=o["executed_commands"][1]["cwd"];new_root=n["executed_commands"][1]["cwd"]
    old_out=str(Path(o["binaries"][0]["path"]).parents[1]);new_out=str(out)
    norm=lambda s,root,where:s.replace(where,"<output>").replace(root,"<root>")
    for left,right in zip(o["executed_commands"],n["executed_commands"]):
        require(left["name"]==right["name"] and left["exit_code"]==right["exit_code"]==0,"command failed")
        require([norm(s,old_root,old_out) for s in left["argv"]]==[norm(s,new_root,new_out) for s in right["argv"]],"different science argv")
        require(sha(out/right["log"])==right["sha256"],"command log hash")
        require(right["inherited_RLIMIT_AS_bytes"]==2*2**30,"memory cap not recorded")
    require("270 passed" in (out/"pytest.log").read_text(),"full original regression not passed")
    for z in n["binaries"]:require(sha(Path(z["path"]))==z["sha256"],"actual binary hash")
    mb=read(Path(n["binaries"][2]["path"]));ob=read(A/"final_N02_build_manifest.json")
    require(mb["key"]==ob["key"],"native build key mismatch")
    def native_id(bs):
        return hashlib.sha256(json.dumps({"lib_sha256":bs[1]["sha256"],
            "manifest_sha256":bs[2]["sha256"]},sort_keys=True,separators=(",",":")).encode()).hexdigest()
    old_id=native_id(o["binaries"]);new_id=native_id(n["binaries"])
    allowed=set()
    for i,q in enumerate(old["source_checks"]):
        for key in ("domain","manifest"):
            for field in ("model_identity","derivative_identity"):
                allowed.add(("source_checks",i,key,field))
        allowed.update({("source_checks",i,"native_binary_identity"),("source_checks",i,"manifest","native_binary_identity")})
        for j in range(len(q["traces"])):allowed.add(("source_checks",i,"traces",j,"response_identity"))
        for side,identity in ((q,old_id),(new["source_checks"][i],new_id)):
            require(side["native_binary_identity"]==side["manifest"]["native_binary_identity"]==identity,"native identity mismatch")
            require(side["domain"]["model_identity"]==side["manifest"]["model_identity"],"model receipt mismatch")
            require(side["domain"]["derivative_identity"]==side["manifest"]["derivative_identity"],"derivative receipt mismatch")
    diff=list(differences(old,new))
    require(all(path in allowed and isinstance(x,str) and isinstance(y,str) and len(x)==len(y)==64 for path,x,y in diff),"physical or unregistered identity changed")
    for path,x,y in diff:
        require(all(c in "0123456789abcdef" for c in x+y),"not SHA256")
    require(new["derivative_comparisons"]==1188 and new["maximum_derivative_error"]<=1e-8,"AC-G02-01")
    require(len(new["derivative_cases"])==132 and [g["nodes"] for g in new["grid_refinement"]]==[9,17,33,65],"fixture population")
    require(all(len(g["values"])==257 for g in new["grid_refinement"]),"grid coverage")
    for g in new["grid_refinement"]:
        f="fixture_table_"+str(g["nodes"])+".json"
        require(sha(A/f)==sha(out/f)==g["source_sha256"],"fixture bytes differ")
    require(all(v["chi_frozen"]>v["chi_eq"] and v["A_r"]<0 for v in new["representative_states"]),"frozen response")
    require(sum(v["domain"]["checked"] for v in new["source_checks"])==165,"source point coverage")
    require(sum(v["domain"]["missing_frozen"] for v in new["source_checks"])==162,"missing composition")
    require(sum(len(v["traces"]) for v in new["source_checks"])==4,"four interface traces")
    require(all(v["domain"]["status"]=="PASS_SAMPLED" and 0<v["domain"]["chi_eq_min"]<=v["domain"]["chi_eq_max"]<=1 for v in new["source_checks"]),"causal sampled domain")
    return dict(status="PASS_PHYSICAL_PAYLOAD_EXACT",original_audit_sha256=sha(A/"finite_audit.json"),
        new_audit_sha256=sha(out/"finite_audit.json"),changed_identity_leaves=[dict(path=list(p),old=x,new=y) for p,x,y in diff],
        native_build_key=mb["key"],old_native_identity=old_id,new_native_identity=new_id,
        old_native_image_sha256=o["binaries"][1]["sha256"],new_native_image_sha256=n["binaries"][1]["sha256"],
        source_files_unchanged=sorted(k for k in n["source_files"] if k!=runner),
        exact_fixture_count=4,derivative_comparisons=1188,derivative_max_error=new["maximum_derivative_error"],
        sampled_source_points=165,missing_frozen_positive_points=162,interface_traces=4,
        scope="exact equality of all recorded non-build-identity leaves, including all numerical values and dispositions; not byte identity or universal EOS validity. No stellar computation.")
if __name__=="__main__":
    out=Path(sys.argv[1]).resolve()
    r=compare(out);Path(sys.argv[2]).write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(r["status"],"identity changes",len(r["changed_identity_leaves"]),"max derivative error",r["derivative_max_error"])
