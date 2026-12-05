"""Verify 55 prior scoped receipts and their exact evidence locations.

Check historical source identity at the historical revision. Never demand
obsolete source bytes at a later authorized revision or promote a receipt
hash check into a fresh scientific calculation.
"""
import json,hashlib,re,subprocess,sys
from pathlib import Path
from release_gate import EXPECTED
ROOT=Path(__file__).resolve().parents[3];A=ROOT/"artifacts/production"
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def git(*a):return subprocess.check_output(["git","-C",str(ROOT),*a],text=True).strip()
def blobsha(ref,n):return hashlib.sha256(subprocess.check_output(["git","-C",str(ROOT),"show",ref+":"+n])).hexdigest()
plan=ROOT/"docs/production/NS_Cowling_Production_Plan_20261130.md"
sections=re.findall(r"^### (AC-N\d\d-\d\d) — NOT_RUN\n\n(.*?)(?=\n### |\n## |\Z)",plan.read_text(),re.M|re.S)
requirements={k:v.strip() for k,v in sections}
assert tuple(requirements)==EXPECTED
dag=read(ROOT/"specs/production/dag_lock.json");state=read(ROOT/"specs/production/dag_status.json")
assert len(dag["node_ids"])==14 and len(dag["edges"])==22
assert state["nodes"]["N13"]=="READY" and state["acceptance_counts"]=={"PASS_SCOPED":55,"NOT_RUN":4}
assert state["topology_sha256"]==dag["topology_sha256"] and state["contract_sha256"]==dag["contract_sha256"]
results=[];node_summary=[];superseded=[]
for i in range(13):
    node=f"N{i:02d}";p=A/(node+"_node_record.json");r=read(p)
    rel=p.relative_to(ROOT).as_posix()
    pub=git("log","-1","--diff-filter=A","--format=%H","HEAD","--",rel)
    assert pub and blobsha(pub,rel)==sha(p)
    assert git("rev-parse",r["source_commit"]+"^{tree}")==r["source_tree"]
    assert subprocess.run(["git","-C",str(ROOT),"merge-base","--is-ancestor",pub,"HEAD"]).returncode==0
    assert r["state"]==state["nodes"][node]=="PASS_SCOPED"
    for c in r["commands"]:
        assert sha(ROOT/c["artifact"])==c["sha256"],(node,c["artifact"])
    for c in r.get("preserved_outputs",[]):
        name=c["path"];p0=ROOT/name
        if not p0.exists() or sha(p0)!=c["sha256"]:
            assert blobsha(pub,name)==c["sha256"],(node,name)
            hist=git("log","--format=%H %s",pub+"..HEAD","--",name).splitlines()
            assert hist,(node,name)
            superseded.append(dict(node=node,path=name,original_sha256=c["sha256"],original_commit=pub,current_sha256=sha(p0) if p0.exists() else None,subsequent_commits=hist))
    for c in r["acceptance"]:
        assert c["status"]=="PASS_SCOPED" and sha(ROOT/c["evidence"])==c["sha256"]
        results.append(dict(id=c["id"],requirement="REQ-"+node,node=node,mandatory=True,status=c["status"],
          evidence_verified=True,locked_requirement=requirements[c["id"]],evidence=c["evidence"],sha256=c["sha256"],scope=c.get("scope","original scoped receipt"),
          node_record=rel,node_record_sha256=sha(p),publication_commit=pub,source_commit=r["source_commit"],source_tree=r["source_tree"],
          execution_commit=r.get("execution_commit",r["source_commit"]),command_receipts=r["commands"]))
    node_summary.append(dict(node=node,published_commit=pub,source_commit=r["source_commit"],source_tree=r["source_tree"],record_sha256=sha(p),
       acceptance_count=len(r["acceptance"]),command_count=len(r["commands"]),usage=r["usage"]))
assert tuple(x["id"] for x in results)==EXPECTED[:55]
# Runtime source identity inherited from N11/N12, not evidence self-reference.
s=read(A/"N13/source_identity.json");n11=read(A/"N11/end_to_end_results.json");n12=read(A/"N12/campaign_manifest.json")
assert s["code_sha256"]==n11["code_sha256"]==n12["source_identity"]["code_sha256"]
assert all(sha(ROOT/n)==h for n,h in s["files"].items())
out=dict(schema="ns_cowling.n13.ancestor_audit.v1",status="PASS_SCOPED",acceptance=results,nodes=node_summary,
    superseded_outputs=superseded,expected_ids=list(EXPECTED),locked_plan_sha256=sha(plan),dag_sha256=sha(ROOT/"specs/production/dag_lock.json"),
    scope="all prior AC evidence and command log hashes checked, historical source revisions bound; superseded source verified at original publication, not all science rerun")
(A/"N13/ancestor_audit.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print("ANCESTOR_AUDIT",len(results),sum(x["command_count"] for x in node_summary),len(superseded),s["code_sha256"],flush=True)
