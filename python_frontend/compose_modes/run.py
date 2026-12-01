"""Transactional, append-only local case execution and verified resume.

Reuses the existing legacy atomic write/read utilities WITHOUT modifying
their implementation. Each changed case executes in a fresh worker.
"""
import os,sys,fcntl,signal,subprocess,time
from pathlib import Path
from .contracts import *
from .api import preflight,fail
from .provenance import runtime_identity,environment_identity,ensure_build,BuildError
from compose_cowling._run_io import digest,digest_obj,read_json,write_json,write_bytes

RUN_STATE="ns_cowling.full_gr.run_state.v1"
COMMIT="ns_cowling.full_gr.case_commit.v1"
BATCH="ns_cowling.full_gr.batch_result.v1"
FILES=("request.json","identity.json","worker_request.json","result.json","process.json","stdout.txt","stderr.txt")
def path_ok(p):
    p=Path(p);need(not p.is_symlink(),"symlink receipt path")
    return p
def run_request(config,output_dir):
    if isinstance(config,(str,Path)):
        config=load_json(Path(config).read_bytes())
    validate_config(config)
    root=Path(output_dir).absolute()
    path_ok(root);root.mkdir(parents=True,exist_ok=True)
    with path_ok(root/"run.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        # A different configuration is a new generation in the same local
        # run directory; previous case attempts and generation files survive.
        write_json(root/"run.json",dict(schema=RUN_STATE,config=config))
        return _execute(config,root)
def resume_run(run_dir):
    root=Path(run_dir).absolute();need(root.is_dir() and not root.is_symlink(),"run directory")
    with path_ok(root/"run.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        state=read_json(root/"run.json");fields(state,("schema","config"));need(state["schema"]==RUN_STATE,"run state schema")
        return _execute(validate_config(state["config"]),root)
def inspect_run(run_dir):
    root=Path(run_dir).absolute();q=read_json(root/"latest.json")
    need(q["schema"]==BATCH,"batch schema")
    for r in q["results"]:
        p=root/r["attempt"]
        need(p.is_relative_to(root/"cases") and ".." not in Path(r["attempt"]).parts,"attempt path")
        m=read_json(p/"commit.json")
        need(_reuse(p,m["identity"],require_completed=False)==r["result"],"latest attempt invalid")
    return q

def identity(c,src,env,build,build_error):
    # Expose the dependency graph even though v1 reexecutes a complete case;
    # changing one case does not invalidate unchanged cases in the batch.
    bg=digest_obj(dict(background=c["background"],source=src["code_sha256"],environment=env,
        backend=c["accuracy"]["backend"],native=None if build is None else build["sha256"]))
    op=digest_obj(dict(background=bg,perturbation=c["perturbation"],accuracy=c["accuracy"],
        native=None if build is None else build["key"]))
    dom=digest_obj(dict(operator=op,domain=c["spectral_domain"],operation=c["operation"]))
    return dict(case_sha256=digest_obj(c),source_sha256=src["code_sha256"],environment=env,
        background_key=bg,operator_key=op,domain_key=dom,build_key=None if build is None else build["key"],
        binary_sha256=None if build is None else build["sha256"],build_error=build_error)
def _reuse(p,ident,require_completed=True):
    try:
        if p.is_symlink():return None
        marker=read_json(p/"commit.json")
        need(marker["schema"]==COMMIT and marker["identity"]==ident and set(marker["files"])==set(FILES),"stale/incomplete marker")
        for n,h in marker["files"].items():
            f=p/n;need(f.is_file() and not f.is_symlink() and digest(f)==h,"changed artifact")
        need(read_json(p/"identity.json")==ident,"identity sidecar")
        req=read_json(p/"request.json");need(digest_obj(req)==ident["case_sha256"],"request hash")
        worker=read_json(p/"worker_request.json");need(worker["case"]==req,"worker request mismatch")
        r=read_result((p/"result.json").read_bytes()).as_dict()
        if require_completed:
            need(r["execution"]["status"] in ("COMPLETED","UNSUPPORTED_MODEL","REJECTED_INPUT"),"failure not reusable")
        process=read_json(p/"process.json")
        if r["execution"]["status"]=="COMPLETED":
            need(process["exit_code"]==0 and not process["timed_out"] and r["provenance"]["request_sha256"]==ident["case_sha256"],"worker status mismatch")
            need(r["provenance"]["source"]["code_sha256"]==ident["source_sha256"] and r["provenance"]["environment"]==ident["environment"],"runtime provenance mismatch")
            rb=r["provenance"]["build"];need((None if rb is None else rb["sha256"])==ident["binary_sha256"],"kernel provenance mismatch")
        return r
    except (OSError,ValueError,KeyError,TypeError):return None
def _process(req_path,result_path,attempt,timeout):
    env=dict(os.environ);package_parent=str(Path(__file__).resolve().parents[1])
    env["PYTHONPATH"]=package_parent
    if sys.flags.no_user_site:env["PYTHONNOUSERSITE"]="1"
    else:env.pop("PYTHONNOUSERSITE",None)
    for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):env[k]="1"
    argv=[sys.executable,"-m","compose_modes._worker",str(req_path),str(result_path)]
    t=time.monotonic();p=None;timed=False
    try:
        with (attempt/"stdout.txt").open("xb") as out,(attempt/"stderr.txt").open("xb") as err:
            p=subprocess.Popen(argv,env=env,cwd=attempt,stdout=out,stderr=err,start_new_session=True)
            try:code=p.wait(timeout=timeout)
            except subprocess.TimeoutExpired:
                timed=True;os.killpg(p.pid,signal.SIGKILL);code=p.wait()
        return dict(exit_code=code,timed_out=timed,worker_pid=p.pid,wall_seconds=time.monotonic()-t,argv=argv)
    except OSError as e:
        if p is not None and p.poll() is None:os.killpg(p.pid,signal.SIGKILL);p.wait()
        if not (attempt/"stdout.txt").exists():write_bytes(attempt/"stdout.txt",b"")
        write_bytes(attempt/"stderr.txt",str(e).encode())
        return dict(exit_code=None,timed_out=False,worker_pid=None,wall_seconds=time.monotonic()-t,argv=argv)
def _execute(config,root):
    src=runtime_identity();env=environment_identity()
    cases=path_ok(root/"cases");cases.mkdir(exist_ok=True)
    generations=path_ok(root/"generations");generations.mkdir(exist_ok=True)
    g=max([int(p.name[1:]) for p in generations.iterdir() if p.is_dir() and p.name.startswith("g") and p.name[1:].isdigit()],default=0)+1
    gen=generations/f"g{g:06d}";gen.mkdir()
    write_json(gen/"config.json",config);rows=[];used=0
    # One campaign-level declared cap in addition to per-case budgets.
    need(sum(c["accuracy"]["operator_budget"] for c in config["cases"])<=200000,"batch operator cap")
    for c in config["cases"]:
        a=c["accuracy"];b=None;err=None
        if preflight(c) is None and a["backend"]=="fortran_native":
            try:b=ensure_build(root/"native",a.get("profile","gfortran/O2"),a.get("kernel_sha256"))
            except (BuildError,OSError,ValueError) as e:err=str(e)
        ident=identity(c,src,env,b,err)
        parent=path_ok(cases/c["case_id"]);parent.mkdir(exist_ok=True)
        old=sorted([p for p in parent.iterdir() if p.is_dir() and not p.is_symlink() and p.name.startswith("a") and p.name[1:].isdigit()],reverse=True)
        hit=None
        for p in old:
            r=_reuse(p,ident)
            if r is not None:hit=(p,r);break
        if hit:
            rows.append(dict(case_id=c["case_id"],attempt=str(hit[0].relative_to(root)),disposition="REUSED",result=hit[1]))
            continue
        n=max([int(p.name[1:]) for p in old],default=0)+1
        attempt=parent/f"a{n:06d}";attempt.mkdir()
        write_json(attempt/"request.json",c);write_json(attempt/"identity.json",ident)
        request=dict(case=c,build=b,source=src,environment=env)
        write_json(attempt/"worker_request.json",request)
        if err is not None:
            result=fail("BLOCKED_ENV",err,a["backend"],dict(source=src,environment=env,request_sha256=ident["case_sha256"])).as_dict()
            proc=dict(exit_code=None,timed_out=False,worker_pid=None,wall_seconds=0.,argv=[])
            write_bytes(attempt/"stdout.txt",b"");write_bytes(attempt/"stderr.txt",err.encode())
        else:
            proc=_process(attempt/"worker_request.json",attempt/"result.json",attempt,a["timeout_seconds"])
            try:
                need(proc["exit_code"]==0 and not proc["timed_out"],"worker timeout/failure")
                result=read_result((attempt/"result.json").read_bytes()).as_dict()
                need(result["provenance"]["source"]==src and result["provenance"]["environment"]==env and
                    result["provenance"]["request_sha256"]==ident["case_sha256"],"worker provenance mismatch")
                need((None if result["provenance"]["build"] is None else result["provenance"]["build"]["sha256"])==ident["binary_sha256"],"worker kernel mismatch")
            except (OSError,ValueError,KeyError,TypeError) as e:
                result=fail("WORKER_FAILED",str(e),a["backend"],dict(source=src,environment=env,request_sha256=ident["case_sha256"]),evaluations=None).as_dict()
        write_json(attempt/"result.json",result);write_json(attempt/"process.json",proc)
        used+=result["execution"]["evaluations"] or 0
        if runtime_identity()!=src or environment_identity()!=env:raise ContractError("runtime drift before commit")
        marker=dict(schema=COMMIT,identity=ident,files={n:digest(attempt/n) for n in FILES})
        write_json(attempt/"commit.json",marker)
        need(_reuse(attempt,ident,require_completed=False)==result,"committed result readback")
        rows.append(dict(case_id=c["case_id"],attempt=str(attempt.relative_to(root)),disposition="EXECUTED",result=result))
    status={}
    for row in rows:
        k=row["result"]["execution"]["status"];status[k]=status.get(k,0)+1
    q=dict(schema=BATCH,generation=g,config_sha256=digest_obj(config),results=rows,
        counts=dict(executed=sum(r["disposition"]=="EXECUTED" for r in rows),reused=sum(r["disposition"]=="REUSED" for r in rows),
                    status=status,reported_operator_evaluations=used,unknown_evaluation_cases=sum(r["disposition"]=="EXECUTED" and r["result"]["execution"]["evaluations"] is None for r in rows)),
        exit_code=0 if set(status)<={"COMPLETED"} else 2,
        scope="execution status independent of numerical accuracy, labels, and region completeness; case-level reexecution only")
    write_json(gen/"batch_result.json",q);write_json(root/"latest.json",q)
    return q
