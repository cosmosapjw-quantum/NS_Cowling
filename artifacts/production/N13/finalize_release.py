"""Assemble final N13 decision from actual replay, install and ancestor evidence."""
import sys,json,hashlib,zipfile,tarfile,shutil,re,subprocess,collections,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT/"python_frontend"))
from compose_eos.production_contract import convert,validate_result
from jsonschema import Draft202012Validator
from release_gate import EXPECTED,decide
A=ROOT/"artifacts/production/N13";P=A.parent
def read(p):return json.loads(Path(p).read_text())
def sha(p):
    with Path(p).open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def write(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
def git(*a):return subprocess.check_output(["git","-C",str(ROOT),*a],text=True).strip()
parent="bd7278f237c1c037577b3a7f5903b64b5d905514"
assert git("rev-parse","HEAD")==parent
for n in ("replay","compare","diagnose","package","sdist","assemble","reproduce","ancestor","green","candidate_entrypoint","final"):
    assert (A/(n+".exit")).read_text().strip()=="0",n
for n in ("migration","red"):assert (A/(n+".exit")).read_text().strip()=="1",n
E=Path((A/"install_scratch_path.txt").read_text().strip())
rep=read(E/"reproduction_results.json");src=read(A/"source_identity.json")
payload=read(A/"payload_manifest.json")
assert rep["status"]=="PASS_SCOPED" and rep["exact_N11_science"] and rep["claims"]=={"smooth":True,"rapid":True,"slow":True}
assert src["solver_commit"]==rep["source_commit"]==payload["source_commit"]==parent
assert rep["code_sha256"]==src["code_sha256"]==payload["code_sha256"]
zipfile_path=ROOT/"dist/ns_cowling_production_candidate.zip"
with zipfile.ZipFile(zipfile_path) as z:
    assert len(z.namelist())==len(payload["files"])+1==409 and len(set(z.namelist()))==409
    assert json.loads(z.read("payload_manifest.json"))==payload
    for n,v in payload["files"].items():
        b=z.read(n);assert len(b)==v["bytes"] and hashlib.sha256(b).hexdigest()==v["sha256"]
        assert sha(E/n)==v["sha256"],n
assert sha(zipfile_path)=="58d567ff31d3eeed5bac87b62c1036e844aca9a3e563679a16b799e671693382"
assert rep["source_read_only"] and Path(rep["installed"]["source_root"]).is_relative_to(E/"venv")
assert len(rep["commands"])==15 and len(rep["markers"])==9 and len(rep["builds"])==1
for x in rep["commands"]:
    assert x["exit_code"]==x["expected"]
    for k in ("stdout","stderr"):assert sha(E/x[k])==x[k+"_sha256"]
for q in rep["markers"]:
    marker=E/q["path"];assert sha(marker)==q["sha256"]
    m=read(marker);assert m["identity"]==q["identity"] and len(m["files"])==13
    for n,h in m["files"].items():assert sha(marker.parent/n)==h
    result=read(marker.parent/"result.json");case=read(marker.parent/"case.json")
    validate_result(result,case["request"])
    assert result["solver_commit"]==parent and result["receipt_artifact_sha256"]==sha(marker.parent/"receipt.json")
    assert result["source_sha256"]==sha(marker.parent/"representation.json") and result["input_sha256"]==sha(marker.parent/"input.bin")
for v,b in rep["builds"].items():assert sha(b["path"])==v and sha(b["manifest"])==b["manifest_sha256"]
schema=Draft202012Validator(read(ROOT/"schemas/cowling_result.v1.schema.json"))
for n,q in rep["summaries"].items():schema.validate(q)
# Use exactly the earlier verified N09 estimator for matched fixed-model
# observables; not a new 16-control refinement at the installed controls.
acc={x["id"]:x for x in read(P/"N09/accuracy_matrix.json")["cases"]}
comparisons={}
for name,cid in (("analytic","B05"),("rapid","B09"),("slow","B10")):
    case=rep["proofs"][name];q=acc[cid];assert q["status"]=="target_met"
    comp={}
    for k in ("mass","radius","f","p1"):
        o=q["observables"][k];assert o["status"]=="target_met"
        prior=o["numeric_budget"];ref=o["reference"];x=case["background"][k]["value"] if k in ("mass","radius") else case["modes"][k]["frequency"]["value"]
        if k=="mass":x=convert(x,"gravitational_mass","M_sun_nominal","geom_km")
        loc=case["modes"][k]["frequency"]["uncertainty"]["root_polishing"]["value"] if k in ("f","p1") else None
        gap=abs(x-ref["value"]);native_sum=abs(x-prior["value"])+prior["uncertainty"]+(loc if loc is not None else 0.)
        comparison=gap+ref["uncertainty"]+prior["uncertainty"]+(loc if loc is not None else 0.)
        assert native_sum<=o["target"] and comparison<=o["comparison_target"],(cid,k,native_sum,comparison,o["target"],o["comparison_target"])
        comp[k]=dict(value=x,reference_value=ref["value"],absolute_difference=gap,prior_native_sampled_estimate=prior["uncertainty"],
                     current_local_root_estimate=loc,reference_sampled_estimate=ref["uncertainty"],native_transfer_estimate=native_sum,native_target=o["target"],
                     comparison_sum=comparison,comparison_target=o["comparison_target"],scope="transferred finite N09 estimate, not new independent bound")
    comparisons[cid]=comp
s=rep["proofs"]["smooth"];ref=read(ROOT/"data/stellar_consumers_20261117/cowling/EXACT_NATIVE_CUTOFF.json")
smooth=dict(reference="historical Python exact-contract enthalpy DOP853; not N09 16-control cohort",mass_rel=abs(s["background"]["mass"]["value"]/ref["background"]["mass_msun"]-1),radius_rel=abs(s["background"]["radius"]["value"]/ref["background"]["radius_km"]-1),frequency_differences_hz={k:abs(s["modes"][k]["frequency"]["value"]-v["frequency_hz"]) for k,v in zip(("f","p1"),ref["modes"])})
assert smooth["mass_rel"]<1e-6 and smooth["radius_rel"]<1e-6 and max(smooth["frequency_differences_hz"].values())<.03
for k in ("B03","B04","B05","B09","B10"):assert acc[k]["status"]=="target_met"
n12=read(P/"N12/equal_error_comparison.json");assert n12["all_14_exact_science"] and n12["prior_N09_transferred_observables"]==23
rep["fresh_N09_reference_comparisons"]=comparisons;rep["smooth_reference_agreement"]=smooth
rep["prior_N09_cohort_passed"]=["B03","B04","B05","B09","B10"]
rep["prior_N12_direct_only"]=["B06","B11"]
rep["historical_replay_separate"]=True
# Copy raw complete current 40-star replay and complete installed run evidence.
R=A/"replay";R.mkdir(exist_ok=True)
for p in sorted((A/"scratch/replay").iterdir()):
    if p.is_file():shutil.copy2(p,R/p.name);assert sha(p)==sha(R/p.name)
files={}
for d in ("runs","reproduction-logs"):
    for p in sorted((E/d).rglob("*")):
        if p.is_file() and not p.is_symlink():files[p.relative_to(E).as_posix()]=p
for n in ("reproduction-commands.json","reproduction_results.json","examples/production/invalid_unit_control.json"):
    files[n]=E/n
index={k:dict(sha256=sha(p),bytes=p.stat().st_size,git_archive=p.name not in ("input.bin","representation.json")) for k,p in files.items()}
def archive(dst,selected):
    with tarfile.open(dst,"w:gz") as t:
        for n in selected:t.add(files[n],arcname=n,recursive=False)
    with tarfile.open(dst,"r:gz") as t:
        assert set(t.getnames())==set(selected)
        for m in t:assert hashlib.sha256(t.extractfile(m).read()).hexdigest()==index[m.name]["sha256"]
    return dict(filename=dst.name,sha256=sha(dst),bytes=dst.stat().st_size,files=len(selected))
full=archive(A/"scratch/N13_complete_reproduction.tar.gz",list(files))
compact=archive(A/"reproduction_evidence.tar.gz",[k for k in files if index[k]["git_archive"]])
rep.update(file_index=index,local_complete_archive=full,git_archive=compact)
write(A/"reproduction_results.json",rep)
old=read(A/"ancestor_audit.json");assert old["status"]=="PASS_SCOPED" and len(old["acceptance"])==55
replay=read(A/"final_40_star_replay.json");assert replay["totals"]==dict(raw_candidates=287,branch_decisions=80,old_selected=59,new_selected=58,scan_points=4440)
assert len(replay["changed_candidate_status"])==40 and len(replay["changed_branch_dispositions"])==2
assert replay["strict_comparator"]["status"]=="FAIL_C19_C20_MIGRATION"
diag=read(A/"m3_09_diagnostic.json");assert [q["diagnostic"]["status"] for q in diag["rows"]]==["NUMERICALLY_UNRESOLVED","LOCAL_ROOT_DIAGNOSTIC_ADMITTED","LOCAL_ROOT_DIAGNOSTIC_ADMITTED"]
plan=(ROOT/"docs/production/NS_Cowling_Production_Plan_20261130.md").read_text()
req=dict((k,v.strip()) for k,v in re.findall(r"^### (AC-N\d\d-\d\d) — NOT_RUN\n\n(.*?)(?=\n### |\n## |\Z)",plan,re.M|re.S))
assert tuple(req)==EXPECTED
scope=[
("reproduction_results.json","Mandatory smooth/rapid/slow positive anchors passed on clean install, B03/B04/B05 prior N09 and B09/B10 N09 plus actual current comparison verified; all 55 ancestor evidence receipts and false-PASS tests. Historical parity is a separate FAILED compatibility claim; not mandatory unconditional byte equality per AC-N13-02 and plan 6.7."),
("reproduction_results.json","Exact 408-member payload plus manifest, fresh clean installed four positive examples, typed failures, identical/interrupted resume; historical 40-star full comparison all differences retained. Local candidate only; public redistribution clearance not established."),
("RELEASE_CLAIMS_AND_LIMITS.md","Physical, model, numerical, units, closure, finite cutoff, interface, unsupported scope and failure semantics documented and checked against N09/N11/N12 and actual N13 results."),
("ancestor_audit.json","Original 14 nodes/22 edges/59 acceptance identities, fixed budgets, all terminal disposition; no new DAG or physics scope; precise historical compatibility regression retained as future-scope limitation.")
]
rows=list(old["acceptance"])
for i,(f,scope0) in enumerate(scope,1):
    p=ROOT/"docs/production"/f if f.endswith(".md") else A/f
    n=f"AC-N13-{i:02d}"
    rows.append(dict(id=n,requirement="REQ-N13",node="N13",mandatory=True,status="PASS_SCOPED",evidence_verified=True,
         locked_requirement=req[n],evidence=p.relative_to(ROOT).as_posix(),sha256=sha(p),scope=scope0,
         source_commit=parent,source_tree=src["solver_tree"],
         command_receipts=[dict(artifact=str((A/(n+".log")).relative_to(ROOT)),sha256=sha(A/(n+".log")),exit_code=int((A/(n+".exit")).read_text())) for n in ("ancestor","final","replay","migration","compare","diagnose","assemble","reproduce")]))
assert tuple(x["id"] for x in rows)==EXPECTED
decision=decide(rows,rep["claims"]);assert decision=="PRODUCTION_READY_SCOPED"
write(A/"acceptance_matrix.json",dict(schema="ns_cowling.n13.acceptance_matrix.v1",release=decision,mandatory_claims=rep["claims"],counts={"PASS_SCOPED":59},
    historical_compatibility="FAILED",public_redistribution="NOT_CLEARED",rows=rows,
    rationale="N13 requires complete replay/difference accounting, not unconditional historical equality; original mandatory smooth/sharp anchor claims satisfied. No broad production-ready claim."))
binary=Path((A/"replay.log").read_text().splitlines()[0].split("C20_PREBUILT ",1)[1])
assert binary.is_file()
bm=binary.parent/"build_manifest.json";b=read(bm)
assert b["artifacts"][binary.name]["sha256"]==sha(binary)
manifest=dict(schema="ns_cowling.n13.release_manifest.v1",release=decision,scope="local/internal fixed mandatory smooth and one-jump rapid/slow anchor claims only",
    public_redistribution="BLOCKED_LICENSE_CLEARANCE",historical_compatibility="FAILED_STRICT_MIGRATION",
    historical_compatibility_note="40 candidate dispositions and two branch dispositions changed; one prior selected p1 lost. Local diagnostic recovers root under separate controls, no replacement of frozen result.",
    source_commit=parent,source_tree=src["solver_tree"],code_sha256=src["code_sha256"],source_identity_sha256=sha(A/"source_identity.json"),
    archive=dict(path="dist/ns_cowling_production_candidate.zip",sha256=sha(zipfile_path),bytes=zipfile_path.stat().st_size,payload_members=len(payload["files"]),payload_manifest_sha256=sha(A/"payload_manifest.json"),location="verified local backup; not pushed or publicly released"),
    distributions=payload["distributions"],dependency_wheels=payload["dependency_wheels"],native_builds=dict(replay=dict(path=str(binary),sha256=sha(binary),key=b["key"],manifest=str(bm),manifest_sha256=sha(bm)),installed=rep["builds"]),
    reproduction_sha256=sha(A/"reproduction_results.json"),acceptance_sha256=sha(A/"acceptance_matrix.json"),historical_replay_sha256=sha(A/"final_40_star_replay.json"),diagnosis_sha256=sha(A/"m3_09_diagnostic.json"),
    mandatory_claims=rep["claims"],supported_profile="Linux x86_64 CPython 3.12.3 NumPy 2.4.2 SciPy 1.17.0 GNU Fortran 13.3.0 system BLAS/LAPACK",
    ancestor_acceptance=55,final_acceptance=59,dag_nodes=14,dag_edges=22,
    limitations=["Finite surface model, no full GR/damping or finite-rate conversion","Known source-local mode seeds, finite frequency coverage, no generic identity/completeness","B06/B11 direct-only, B11/B13 p1 unresolved, other documented B07-B14 limits","Historical compatibility failed; M3 .9 root conditioning","No project-wide or vendor/data redistribution clearance","Fresh wheel installed, sdist source closure verified; prior N10 sdist actual installation evidence"],
    next="END_FIXED_EPOCH; no new node; optional separately authorized targeted historical compatibility hardening")
write(A/"release_manifest.json",manifest)
print("RELEASE",decision,"HISTORICAL_COMPATIBILITY",manifest["historical_compatibility"],"PUBLIC",manifest["public_redistribution"])
print("ARCHIVE",manifest["archive"])
print("EVIDENCE",full,compact)
print("COMPARISONS",comparisons,smooth)
