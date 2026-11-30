"""Build one local/internal candidate from exact N13 inputs and built artifacts.

No network, no public release/tag, no modification of historical outputs.
"""
import argparse,hashlib,json,zipfile,tarfile,shutil,sys,re
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3];A=ROOT/"artifacts/production/N13"
def read(p):return json.loads(Path(p).read_text())
def sha(p):
    with Path(p).open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--distributions",type=Path,required=True)
    parser.add_argument("--wheelhouse",type=Path,required=True)
    a=parser.parse_args();out=a.output.resolve();assert not out.exists()
    source=read(A/"source_identity.json")
    files={}
    def add(path,name=None):
        p=Path(path);n=name or p.relative_to(ROOT).as_posix()
        assert p.is_file() and not p.is_symlink() and not n.startswith("/") and ".." not in Path(n).parts,(p,n)
        if n in files:assert files[n]==p
        files[n]=p
    for n,h in source["files"].items():
        p=ROOT/n;assert sha(p)==h,n
        add(p)
    # Real distribution payload (wheel/sdist), source closure and vendor
    # notices. Runtime source identity is smaller than the source inventory.
    wh=list(a.distributions.glob("*.whl"));sd=list(a.distributions.glob("*.tar.gz"))
    assert len(wh)==len(sd)==1
    with zipfile.ZipFile(wh[0]) as z:
        bydest={}
        for n in z.namelist():
            if ".data/data/share/compose-eos/" in n:
                src=n.split(".data/data/share/compose-eos/",1)[1]
                bydest[src]=n
                p=ROOT/src;assert z.read(n)==p.read_bytes(),src;add(p)
        assert len(bydest)==124
        for n,h in source["files"].items():
            dest=n.removeprefix("python_frontend/") if n.startswith("python_frontend/") else bydest[n]
            assert hashlib.sha256(z.read(dest)).hexdigest()==h,n
    with tarfile.open(sd[0]) as z:
        members={n.split("/",1)[1]:n for n in z.getnames() if "/" in n}
        for n in source["files"]:
            assert n in members and z.extractfile(members[n]).read()==(ROOT/n).read_bytes(),n
        for n in bydest:
            assert n in members and z.extractfile(members[n]).read()==(ROOT/n).read_bytes(),n
    for p in wh+sd:add(p,"distributions/"+p.name)
    lock=(ROOT/"requirements/production-reference.lock").read_text()
    deps=sorted(a.wheelhouse.glob("*.whl"));assert len(deps)==4
    for p in deps:assert sha(p) in lock;add(p,"wheelhouse/"+p.name)
    for p in (ROOT/"examples/production").glob("*_request.json"):
        add(p)
        for c in read(p)["cases"]:
            q=(p.parent/c["source"]["path"]).resolve();add(q)
    for n in ("requirements/production-reference.lock","pyproject.toml","schemas/cowling_request.v1.schema.json","schemas/cowling_result.v1.schema.json",
              "specs/production/dag_lock.json","specs/production/source_baseline_lock.json","specs/production/benchmark_matrix.json",
              "specs/production/request_contract.json","specs/production/result_contract.json","specs/production/units_and_observables.json",
              "docs/production/NS_Cowling_Production_Plan_20261130.md","docs/production/RESEARCH_SOLVER_USER_GUIDE.md",
              "docs/production/REPRODUCE_RELEASE.md","docs/production/RELEASE_CLAIMS_AND_LIMITS.md",
              "docs/production/N12_PERFORMANCE_AND_BATCH_RESULTS.md"):
        add(ROOT/n)
    for p in sorted((ROOT/"artifacts/production").glob("N*_node_record.json")):
        add(p)
        r=read(p)
        for x in r["acceptance"]:add(ROOT/x["evidence"])
        for x in r["commands"]:add(ROOT/x["artifact"])
    for n in ("N09/accuracy_matrix.json","N11/end_to_end_results.json","N10/build_manifest.json",
              "N12/equal_error_comparison.json","N12/campaign_manifest.json","N12/timing_samples.json","N12/candidate_profiles.json"):
        add(ROOT/"artifacts/production"/n)
    for p in (A/"scratch/replay").iterdir():
        if p.is_file():add(p,"historical_replay/current/"+p.name)
    baseline=ROOT/"data/cowling_c17_extended_branch_20261122/REAL_P2_INITIAL"
    for n in ("M2.json","M3.json","M2_all_scan_points.json.gz","M3_all_scan_points.json.gz","SCIENTIFIC.sha256","TIMING.txt"):
        add(baseline/n,"historical_replay/baseline/"+n)
    for n in ("final_40_star_replay.json","m3_09_diagnostic.json","diagnose.log","replay.log","migration.log"):
        add(A/n)
    add(A/"source_identity.json","source_identity.json")
    for n in ("verify_packet.py","reproduce_candidate.py"):add(A/n,n)
    manifest=dict(schema="ns_cowling.n13.candidate_payload.v1",source_commit=source["solver_commit"],source_tree=source["solver_tree"],
         code_sha256=source["code_sha256"],scope="local/internal research candidate only, no public distribution clearance",
         qualification="PENDING_FINAL_REPRODUCTION; final decision separate from immutable payload",native_data_count=124,
         dependency_wheels={p.name:sha(p) for p in deps},
         distributions={p.name:sha(p) for p in wh+sd},
         files={n:dict(sha256=sha(p),bytes=p.stat().st_size) for n,p in sorted(files.items())})
    out.parent.mkdir(parents=True,exist_ok=True)
    tmp=out.with_suffix(".zip.tmp");assert not tmp.exists()
    with zipfile.ZipFile(tmp,"w",compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for n,p in sorted(files.items()):z.write(p,n)
        z.writestr("payload_manifest.json",json.dumps(manifest,indent=2,allow_nan=False)+"\n")
    with zipfile.ZipFile(tmp) as z:
        assert len(z.namelist())==len(files)+1 and set(z.namelist())==set(files)|{"payload_manifest.json"}
        for n,r in manifest["files"].items():assert hashlib.sha256(z.read(n)).hexdigest()==r["sha256"],n
    tmp.rename(out)
    (A/"payload_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    print("CANDIDATE",out,len(files),sha(out),out.stat().st_size,flush=True)
if __name__=="__main__":main()
