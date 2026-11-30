"""Collect N11 actual run evidence; verify marker contents before archiving."""
import hashlib, json, pathlib, shutil, tarfile, subprocess, re
from collections import Counter
from jsonschema import Draft202012Validator

A=pathlib.Path(__file__).resolve().parent
ROOT=A.parents[2]
S=A/"scratch"
def load(p): return json.loads(p.read_text())
def sha(p):
    with p.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()
def dump(p,d): p.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
head=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip()
source=load(A/"source_identity.json")
assert source["solver_commit"]==head and source["working_tree_matches_commit"]
assert (A/"final.exit").read_text().strip()=="0"
assert "351 passed, 4 warnings" in (A/"final.log").read_text()
for n in ("install","installed_run","installed_resume","wheel_build","sdist_build","authority","conformance","green"):
    assert (A/(n+".exit")).read_text().strip()=="0",n
T={p.stem:load(p) for p in sorted((S/"final_evidence").glob("*.json"))}
assert len(T)==19
I=load(A/"installed_results.json")
rv=Draft202012Validator(load(ROOT/"schemas/cowling_result.v1.schema.json"))
fields=("source_sha256","ell","closure","conversion","source_jump_count","crossed_jump_count","surface","frequency_window","background","modes","profile_normalization","check_status")
def physical(r): return {k:r[k] for k in fields}
def compact(c):
    r=c.get("result")
    if not r: return {k:c.get(k) for k in ("case_id","exit_code","action")}
    return dict(case_id=c["case_id"],exit_code=c["exit_code"],action=c["action"],
                science_status=r["check_status"],source_sha256=r["source_sha256"],
                build_sha256=r["build_sha256"],cache_identity=r["cache_identity"],
                mass=r["background"]["mass"]["value"],radius=r["background"]["radius"]["value"],
                modes={k:dict(frequency_Hz=v["frequency"]["value"],science_status=v["science_status"],
                             root_status=v["root_status"],identity_status=v["identity_status"],reason=v["reason"],
                             local_root_estimate_Hz=v["frequency"]["uncertainty"]["root_polishing"]["value"])
                       for k,v in r["modes"].items()})
runs={}
parity={}
installed_by_id={c["case_id"]:c for c in I["run"]["case_results"]}
for n in ("smooth","sharp","slow"):
    t=T["parity_"+n]
    a,c=t["api"]["case_results"][0],t["cli"]["case_results"][0]
    assert t["science_exact"] and a["exit_code"]==c["exit_code"]==0
    assert physical(a["result"])==physical(c["result"])==physical(installed_by_id[a["case_id"]]["result"])
    parity[n]=dict(case=compact(a),api_cli_installed_physics_exact=True)
    runs[n+"_api"]=pathlib.Path(t["api_dir"])
    runs[n+"_cli"]=pathlib.Path(t["cli_dir"])
for n,t in T.items():
    if "run_dir" in t: runs[n]=pathlib.Path(t["run_dir"])
runs["installed"]=pathlib.Path(I["run_dir"])
assert I["run"]["counts"]["accepted"]==3 and I["resume"]["counts"]["reused"]==3 and I["resume"]["counts"]["executed"]==0
for n,t in T.items():
    if n.startswith("invalid_"): assert t["summary"]["exit_code"]==2,n
assert T["environment_failure"]["summary"]["exit_code"]==3
for n in ("mixed","no_root","source_rejection"): assert T[n]["summary"]["exit_code"]==4,n
assert T["mixed"]["summary"]["counts"]["accepted"]==2
assert T["mixed"]["summary"]["counts"]["unresolved"]==1
h=T["restart"]["history"]
expected=[(2,0,0,0),(0,2,0,0),(1,1,0,1),(1,1,1,0),(1,1,1,0),(1,1,1,0),(1,1,1,0),(0,2,0,0)]
for row,e in zip(h,expected):
    assert tuple(row["summary"]["counts"][k] for k in ("executed","reused","stale","interrupted"))==e
assert len(h)==len(expected)
# Raw complete attempt evidence, including original snapshots. The public Git
# archive omits only the duplicated input snapshots; the local archive keeps all.
files={}; markers=Counter(); binaries={}
for label,root in sorted(runs.items()):
    assert root.is_dir() and not root.is_symlink()
    for p in sorted(root.rglob("*")):
        if p.is_file() and not p.is_symlink():
            files["runs/"+label+"/"+p.relative_to(root).as_posix()]=p
    for p in sorted(root.glob("cases/*/g*")):
        if not p.is_dir(): continue
        m=p/"commit.json"
        if not m.exists():
            if (p/"test_withheld_commit.json").exists():
                m=p/"test_withheld_commit.json"; markers["intentionally_withheld_marker"]+=1
            else: markers["no_marker_diagnostic"]+=1; continue
        else: markers["published_marker"]+=1
        marker=load(m)
        assert len(marker["files"])==13
        for name,d in marker["files"].items():
            q=p/name
            if name=="result.json" and not q.exists() and (p/"test_missing_result.json").exists():
                q=p/"test_missing_result.json"; markers["intentionally_missing_result"]+=1
            assert q.is_file() and sha(q)==d,(label,p,name)
        r=load(p/"receipt.json")
        assert r["identity"]["solver_commit"]==head
        assert r["identity"]["code_sha256"]==source["code_sha256"]
        assert r["identity"]["solver_tree"]==source["solver_tree"]
        q=p/"result.json"
        if not q.exists(): q=p/"test_missing_result.json"
        rv.validate(load(q))
        b=load(p/"build_selection.json")
        if isinstance(b,dict) and b.get("path") and b.get("sha256"):
            lib=pathlib.Path(b["path"])
            assert sha(lib)==b["sha256"]
            assert sha(p/"build_manifest.json")==b["manifest_sha256"]
            binaries[b["sha256"]]=dict(path=str(lib),sha256=b["sha256"],key=b["key"],manifest_sha256=b["manifest_sha256"],
                                       manifest_evidence=str(p/"build_manifest.json"))
index={n:dict(sha256=sha(p),bytes=p.stat().st_size,git_archive=p.name not in ("input.bin","representation.json")) for n,p in files.items()}
def archive(dst,selected):
    with tarfile.open(dst,"w:gz") as t:
        for n in selected: t.add(files[n],arcname=n,recursive=False)
    with tarfile.open(dst,"r:gz") as t:
        assert set(t.getnames())==set(selected)
        for m in t:
            assert hashlib.sha256(t.extractfile(m).read()).hexdigest()==index[m.name]["sha256"]
    return dict(filename=dst.name,sha256=sha(dst),bytes=dst.stat().st_size,files=len(selected))
full=archive(S/"N11_complete_run_evidence.tar.gz",list(files))
git=archive(A/"run_evidence.tar.gz",[n for n in files if index[n]["git_archive"]])
(A/"test_summaries").mkdir(exist_ok=True)
for n in T: shutil.copyfile(S/"final_evidence"/(n+".json"),A/"test_summaries"/(n+".json"))
dist={p.name:dict(sha256=sha(p),bytes=p.stat().st_size) for p in sorted((S/"dist").iterdir()) if p.is_file()}
assert len(dist)==2
out=dict(schema="ns_cowling.N11.end_to_end.v1",execution_commit=head,execution_tree=source["solver_tree"],
         code_sha256=source["code_sha256"],source_identity_files=len(source["files"]),regression=dict(passed=351,warnings=4,exit_code=0),
         new_tests=23,parity=parity,analytic=compact(T["analytic"]["summary"]["case_results"][0]),
         mixed=[compact(c) for c in T["mixed"]["summary"]["case_results"]],
         exit_class_controls={n:t["summary"]["exit_code"] for n,t in T.items() if "summary" in t},
         restart=[dict(event=r["event"],counts=r["summary"]["counts"],wall_s=r["wall_s"]) for r in h],
         installed=dict(counts=I["run"]["counts"],resume_counts=I["resume"]["counts"],physical_exact=True,source_root=I["source_root"]),
         marker_counts=dict(markers),run_count=len(runs),file_index=index,git_archive=git,full_backup_archive=full,
         native_binaries=list(binaries.values()),distributions=dist,
         limits=["Known identified seeds only; unknown modes unresolved","JSON schemas available in checkout; runtime semantic validator installed",
                 "Legacy verify-existing metadata fixture only; historical 234-row release layout absent",
                 "N11 installed wheel smoke; sdist closure tested, not separately installed in N11",
                 "Installed source receipt is byte-matched, not a signed Git attestation"])
dump(A/"end_to_end_results.json",out)
print(json.dumps({k:v for k,v in out.items() if k not in ("file_index","native_binaries","parity","mixed","analytic")},indent=2))
