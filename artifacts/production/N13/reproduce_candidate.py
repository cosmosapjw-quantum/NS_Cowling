"""Execute the documented candidate in its extracted, independent directory."""
import hashlib,json,os,subprocess,sys,time,stat,copy
from pathlib import Path
from verify_packet import verify,sha
ROOT=Path(__file__).resolve().parent
OUT=ROOT/"reproduction_results.json"
def read(p):return json.loads(Path(p).read_text())
def write(p,d):Path(p).write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
def main():
    payload=verify(ROOT);assert not (ROOT/"venv").exists() and not OUT.exists()
    os.chdir(ROOT)
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",PYTHONNOUSERSITE="1",
             COMPOSE_EOS_NATIVE_CACHE=str(ROOT/"native-cache"),PIP_DISABLE_PIP_VERSION_CHECK="1")
    for k in ("PYTHONPATH","COMPOSE_EOS_FORTRAN_ROOT","COMPOSE_EOS_FORTRAN_EXE","COMPOSE_EOS_NATIVE_BUILD_DIR","FC"):
        env.pop(k,None)
    logs=ROOT/"reproduction-logs";logs.mkdir();cmds=[]
    def call(name,argv,expected=0,override=None):
        argv=list(map(str,argv));t=time.perf_counter()
        p=subprocess.run(argv,cwd=ROOT,env=dict(env,**(override or {})),capture_output=True,timeout=300)
        stdout=logs/(name+".stdout");stderr=logs/(name+".stderr")
        stdout.write_bytes(p.stdout);stderr.write_bytes(p.stderr)
        rec=dict(name=name,argv=argv,exit_code=p.returncode,expected=expected,wall_s=time.perf_counter()-t,
                 stdout=str(stdout.relative_to(ROOT)),stderr=str(stderr.relative_to(ROOT)),stdout_sha256=sha(stdout),stderr_sha256=sha(stderr))
        cmds.append(rec);write(ROOT/"reproduction-commands.json",cmds)
        print(name,p.returncode,round(rec["wall_s"],3),flush=True)
        assert p.returncode==expected,(name,p.stdout[-1000:],p.stderr[-2000:])
        return p
    call("venv",[sys.executable,"-m","venv","venv"])
    py=ROOT/"venv/bin/python";cli=ROOT/"venv/bin/compose-cowling"
    call("deps",[py,"-m","pip","install","--no-index","--require-hashes","--find-links","wheelhouse","-r","requirements/production-reference.lock"])
    wheel=next((ROOT/"distributions").glob("*.whl"))
    call("install",[py,"-m","pip","install","--no-index","--no-deps",wheel])
    call("pip_check",[py,"-m","pip","check"])
    native=ROOT/"venv/share/compose-eos"
    for p in [native,*native.rglob("*")]:p.chmod(p.stat().st_mode & ~0o222)
    call("import",[py,"-I","-c","import sys,json,compose_cowling; from pathlib import Path; from compose_eos.native import project_root; p=project_root(); assert p==Path(sys.prefix)/'share/compose-eos'; assert Path(compose_cowling.__file__).is_relative_to(Path(sys.prefix)); print(json.dumps({'source_root':str(p),'package':compose_cowling.__file__,'prefix':sys.prefix}))"])
    loc=json.loads((logs/"import.stdout").read_text())
    assert loc["source_root"]==str(native) and not (native/"build").exists()
    expected=read(ROOT/"artifacts/production/N11/end_to_end_results.json")
    runs=ROOT/"runs";runs.mkdir()
    receipt=ROOT/"source_identity.json"
    def run(name,cfg,code=0,override=None):
        dest=runs/name
        call(name,[cli,"run","--config",cfg,"--output-dir",dest,"--source-receipt",receipt],code,override)
        d=read(dest/"latest.json");assert d["exit_code"]==code
        return d
    def compact(result):
        return dict(case_id=result["case_id"],exit_code=result["exit_code"],background=result["result"]["background"],modes=result["result"]["modes"])
    def compare(q,e):
        r=q["result"];assert r["source_sha256"]==e["source_sha256"] and r["solver_commit"]==payload["source_commit"] and r["solver_tree"]==payload["source_tree"]
        assert r["background"]["mass"]["value"]==e["mass"] and r["background"]["radius"]["value"]==e["radius"]
        for l in ("f","p1"):
            m=r["modes"][l];v=e["modes"][l]
            assert m["frequency"]["value"]==v["frequency_Hz"] and m["science_status"]==v["science_status"]
            assert m["root_status"]==v["root_status"] and m["identity_status"]==v["identity_status"] and m["reason"]==v["reason"]
            assert m["frequency"]["uncertainty"]["root_polishing"]["value"]==v["local_root_estimate_Hz"]
    summaries={};proofs={}
    names={"smooth":"smooth","rapid":"sharp","slow":"slow","analytic":"analytic"}
    for name,cfg in names.items():
        d=run(name,ROOT/"examples/production"/(cfg+"_request.json"))
        q=d["case_results"][0];compare(q,expected["analytic"] if name=="analytic" else expected["parity"][cfg]["case"])
        summaries[name]=d;proofs[name]=compact(q)
    # Actual mixed unresolved result must be retained, not a successful p1.
    d=run("mixed",ROOT/"examples/production/mixed_request.json",4)
    assert d["counts"]["accepted"]==2 and d["counts"]["unresolved"]==1
    q=next(x for x in d["case_results"] if x["case_id"]=="B13")
    assert q["result"]["modes"]["p1"]["frequency"]["value"] is None
    assert q["result"]["modes"]["p1"]["reason"]=="NO_IDENTIFIED_PREDECESSOR"
    summaries["mixed"]=d
    # Use a copy adjacent to original configs, retaining relative input paths.
    bad=read(ROOT/"examples/production/smooth_request.json")
    bad["cases"][0]["request"]["central"]["quantity"]["unit"]="kg"
    path=ROOT/"examples/production/invalid_unit_control.json";write(path,bad)
    summaries["invalid_unit"]=run("invalid_unit",path,2)
    summaries["missing_compiler"]=run("missing_compiler",ROOT/"examples/production/smooth_request.json",3,{"FC":str(ROOT/"nonexistent-gfortran")})
    assert summaries["missing_compiler"]["case_results"][0]["result"]["build_sha256"] is None
    def resume(name,case):
        dest=runs/case
        call(name,[cli,"resume","--run-dir",dest])
        return read(dest/"latest.json")
    q=resume("identical_resume","rapid");assert q["counts"]["executed"]==0 and q["counts"]["reused"]==1
    summaries["identical_resume"]=q
    first=runs/"rapid"/summaries["rapid"]["case_results"][0]["attempt"]
    (first/"commit.json").rename(first/"test_withheld_commit.json")
    q=resume("interrupted_resume","rapid")
    assert q["counts"]["executed"]==1 and q["counts"]["interrupted"]==1 and q["counts"]["reused"]==0
    assert (first/"test_withheld_commit.json").is_file()
    compare(q["case_results"][0],expected["parity"]["sharp"]["case"]);summaries["interrupted_resume"]=q
    q=resume("after_interrupt_resume","rapid");assert q["counts"]["reused"]==1 and q["counts"]["executed"]==0
    summaries["after_interrupt_resume"]=q
    markers=[];builds={}
    for p in sorted(runs.glob("*/cases/*/g*")):
        marker=p/"commit.json"
        if not marker.exists():
            marker=p/"test_withheld_commit.json"
            if not marker.exists():continue
        m=read(marker);assert len(m["files"])==13
        for n,h in m["files"].items():assert sha(p/n)==h,(p,n)
        r=read(p/"receipt.json");b=read(p/"build_selection.json")
        assert r["identity"]["solver_commit"]==payload["source_commit"] and r["identity"]["code_sha256"]==payload["code_sha256"]
        assert r["source_identity"]["verification"]=="external_checkout_receipt_verified_against_runtime_bytes"
        if b:
            lib=Path(b["path"]);assert lib.is_relative_to(ROOT/"native-cache") and sha(lib)==b["sha256"]
            assert sha(p/"build_manifest.json")==b["manifest_sha256"]
            builds[b["sha256"]]=dict(path=str(lib),manifest=str(p/"build_manifest.json"),manifest_sha256=b["manifest_sha256"],key=b["key"])
        markers.append(dict(path=str(marker.relative_to(ROOT)),sha256=sha(marker),identity=m["identity"]))
    write(OUT,dict(schema="ns_cowling.n13.reproduction.v1",status="PASS_SCOPED",source_commit=payload["source_commit"],source_tree=payload["source_tree"],
                   code_sha256=payload["code_sha256"],installed=loc,source_read_only=True,exact_N11_science=True,claims={"smooth":True,"rapid":True,"slow":True},
                   proofs=proofs,summaries=summaries,commands=cmds,markers=markers,builds=builds,scope="fresh extracted wheel installed with pinned dependency hashes; local profile only"))
    print("REPRODUCTION_COMPLETE",len(cmds),len(markers),len(builds),flush=True)
if __name__=="__main__":main()
