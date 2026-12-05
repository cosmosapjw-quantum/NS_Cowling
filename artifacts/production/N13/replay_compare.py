"""Full historical replay difference ledger and one bounded diagnostic.

No changes to original scientific evidence or threshold. The diagnostic is
not a replacement for the historical fixed-control replay.
"""
import sys,json,hashlib,gzip,collections,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"scripts"));sys.path.insert(0,str(ROOT/"python_frontend"))
from run_c17_extended_density import MODELS,FACTORS,FREQS
from compose_cowling._run_io import write_json
A=ROOT/"artifacts/production/N13";old=ROOT/"data/cowling_c17_extended_branch_20261122/REAL_P2_INITIAL";new=A/"scratch/replay"
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def changes(x,y,path=""):
    if type(x)!=type(y):return [{"path":path,"old":x,"new":y}]
    if isinstance(x,dict):
        out=[]
        for k in sorted(x.keys()|y.keys()):
            if k not in x or k not in y:out.append(dict(path=path+"/"+k,old_present=k in x,new_present=k in y,old=x.get(k),new=y.get(k)))
            else:out+=changes(x[k],y[k],path+"/"+k)
        return out
    if isinstance(x,list):
        if len(x)!=len(y):return [dict(path=path,old=x,new=y)]
        return [z for i,(a,b) in enumerate(zip(x,y)) for z in changes(a,b,path+"/"+str(i))]
    return [] if x==y else [dict(path=path,old=x,new=y)]
m=read(A/"scratch/migration_audit.json")
models={};total=collections.Counter();swaps=[];branch_changes=[]
admit={"LOCAL_NODE_CONTINUATION_ADMITTED","OVERLAP_AND_NODE_CONTINUATION_ADMITTED"}
for key in ("M2","M3"):
    a,b=[read(p/(key+".json")) for p in (old,new)]
    scans=[json.loads(gzip.decompress((p/(key+"_all_scan_points.json.gz")).read_bytes())) for p in (old,new)]
    assert a["density_factors"]==b["density_factors"]==list(FACTORS)
    assert a["source_contract_sha256"]==b["source_contract_sha256"]
    assert set(scans[0])==set(scans[1])=={format(x,".5f") for x in FACTORS}
    counts={};raw=[];branches=[]
    for r,s in zip(a["densities"],b["densities"]):
        f=r["density_factor"];assert f==s["density_factor"] and r["n_c_fm3"]==s["n_c_fm3"]
        assert len(r["candidate_eigenvalues"])==len(s["candidate_eigenvalues"])
        for i,(u,v) in enumerate(zip(r["candidate_eigenvalues"],s["candidate_eigenvalues"])):
            assert u["bracket_hz"]==v["bracket_hz"]
            q=dict(model=key,density_factor=f,index=i,bracket_hz=u["bracket_hz"],old_status=u["status"],new_status=v["status"],old_frequency_hz=u.get("frequency_hz"),new_frequency_hz=v.get("frequency_hz"),changes=changes(u,v))
            raw.append(q);total["raw_candidates"]+=1
            if u["status"]!=v["status"]:swaps.append(q)
        for l in ("f","p1"):
            u,v=r["local_branches"][l],s["local_branches"][l]
            q=dict(model=key,density_factor=f,mode=l,old=u,new=v,changes=changes(u,v))
            branches.append(q);total["branch_decisions"]+=1
            total["old_selected"]+=u["status"] in admit;total["new_selected"]+=v["status"] in admit
            if u["status"]!=v["status"] or u.get("candidate_index")!=v.get("candidate_index"):branch_changes.append(q)
            for label,w in (("old",u),("new",v)):
                counts[label+"_"+l]=counts.get(label+"_"+l,0)+int(w["status"] in admit)
        for left,right in zip(scans[0][format(f,".5f")],scans[1][format(f,".5f")]):
            assert left["frequency_hz"]==right["frequency_hz"]
            assert left["status"]==right["status"]==0
            total["scan_points"]+=1
    models[key]=dict(counts=counts,raw_candidates=raw,branch_decisions=branches,
        scientific_json_differences=changes(a,b),scan_differences=changes(*scans),
        source_sha256=b["source_contract_sha256"],
        old_json_sha256=sha(old/(key+".json")),new_json_sha256=sha(new/(key+".json")),
        old_scan_gzip_sha256=sha(old/(key+"_all_scan_points.json.gz")),new_scan_gzip_sha256=sha(new/(key+"_all_scan_points.json.gz")))
assert total["raw_candidates"]==287 and total["branch_decisions"]==80 and total["scan_points"]==4440
assert len(swaps)==40 and len(branch_changes)==2
result=dict(schema="ns_cowling.n13.final_40_star_replay.v1",status="REPLAY_COMPLETED_STRICT_MIGRATION_FAILED",source_commit="bd7278f237c1c037577b3a7f5903b64b5d905514",
   totals=dict(total),models=models,changed_candidate_status=swaps,changed_branch_dispositions=branch_changes,strict_comparator=m,
   interpretation="Same source/model/density/window and historical controls, not N11's stricter full-window identity classifier; no new 40-star global accuracy claim. Original migration comparator failed; no parity claim.")
write_json(A/"final_40_star_replay.json",result)
print("REPLAY",dict(total),"candidate status changes",len(swaps),"branch changes",len(branch_changes),flush=True)
