"""Versioned public native Cowling run/resume adapter.

One physical request per case. Fresh native worker per executed case.
No silent numerical fallback or unqualified mode name. The N01 validator
owns the semantic request/result contract; this module binds actual files,
build, science receipts and restart identities.
"""
from __future__ import annotations
import fcntl,hashlib,io,json,math,os,platform,re,shlex,signal,subprocess,sys,time,zipfile
from pathlib import Path
from compose_eos.production_contract import (validate_request,validate_result,ContractError,
    UNCERTAINTY_COMPONENTS,convert)
from compose_eos.native import build_support,project_root,NativeExecutionError
from ._run_io import canonical,digest,digest_obj,strict_json,read_json,write_bytes,write_json
from ._run_authority import AUTHORITY_SHA256

RUN_SCHEMA="ns_cowling.production.run.v1"
BATCH_SCHEMA="ns_cowling.production.batch_result.v1"
PROFILES={"gfortran/O2":"-O2 -fPIC -shared -ffree-line-length-none",
          "gfortran/checked-O0":"-O0 -fcheck=all -fPIC -shared -ffree-line-length-none -fno-fast-math"}
MAX_INPUT=128*1024*1024
CASE_ID=re.compile(r"[A-Za-z0-9_-]{1,64}\Z")
BASE_FILES=("case.json","input.bin","representation.json","identity.json","build_selection.json",
            "build_manifest.json","build.stdout.txt","build.stderr.txt","stdout.txt","stderr.txt",
            "worker_result.json","receipt.json","result.json")

def require(ok,msg):
    if not ok:raise ContractError("INVALID_CONTRACT",msg)

def _fields(x,keys,label):
    require(type(x) is dict and set(x)==set(keys),label+": unexpected or missing fields")

def validate_case(c):
    _fields(c,("case_id","source","request"),"case")
    require(type(c["case_id"]) is str and CASE_ID.fullmatch(c["case_id"]) is not None,"invalid case_id")
    s=c["source"];_fields(s,("kind","path","members","fixture_id"),"source locator")
    require(s["kind"] in ("representation","analytic_fixture"),"invalid source kind")
    require(type(s["path"]) is str and bool(s["path"].strip()),"source path required")
    require(type(s["members"]) is list and len(s["members"])<=2 and all(type(x) is str and x and not x.startswith("/") and ".." not in Path(x).parts for x in s["members"]),"invalid ZIP member chain")
    require((s["kind"]=="representation" and s["fixture_id"] is None) or (s["kind"]=="analytic_fixture" and s["members"]==[] and s["fixture_id"] in ("B03_cut","B04_cut","B05","B06")),"invalid analytic selector")
    r=validate_request(c["request"]);ctl=r["controls"]
    require(ctl["compiler_profile"] in PROFILES,"unqualified compiler profile")
    require(129<=ctl["geometry_samples"]<=1000000 and 129<=ctl["source_samples"]<=1000000,"sample count outside qualified native domain")
    require(1e-13<=ctl["tov_rtol"]<=1e-3 and 0<ctl["source_restart_relative_jump"]<1,"TOV/source-restart control outside supported domain")
    # N01 smooth match fraction is not a sharp matching coordinate. The
    # native sharp algorithm uses phase fraction .5; require legacy placeholder.
    require(not r["crossed_jump_count"] or ctl["match_h_fraction"]==.15,"sharp path fixes phase match fraction=.5; N01 smooth field must remain .15")
    return r

def validate_batch(config):
    _fields(config,("schema","cases"),"run")
    require(config["schema"]==RUN_SCHEMA,"unsupported run schema")
    require(type(config["cases"]) is list and 1<=len(config["cases"])<=128,"bounded nonempty case list required")
    ids=[]
    for c in config["cases"]:
        require(type(c) is dict and type(c.get("case_id")) is str and CASE_ID.fullmatch(c["case_id"]) is not None,"invalid case_id")
        ids.append(c["case_id"])
    require(len(ids)==len(set(ids)),"duplicate case_id")
    return config

def _source_bytes(case,base):
    s=case["source"];p=(Path(base)/s["path"]).expanduser().resolve()
    require(p.is_file() and 0<p.stat().st_size<=MAX_INPUT,"source file missing or exceeds input bound")
    raw=p.read_bytes();require(0<len(raw)<=MAX_INPUT,"source byte length")
    rep=raw
    for member in s["members"]:
        try:
            with zipfile.ZipFile(io.BytesIO(rep)) as z:
                require(z.namelist().count(member)==1,"missing/duplicate ZIP member")
                info=z.getinfo(member);require(0<info.file_size<=MAX_INPUT,"ZIP member exceeds input bound")
                rep=z.read(info)
        except (zipfile.BadZipFile,KeyError,RuntimeError,OSError) as exc:raise ContractError("INVALID_CONTRACT","source archive read failed: "+str(exc)) from exc
    return p,raw,rep

def _code_files():
    import compose_eos,compose_cowling
    root=project_root();h=build_support(root);files={}
    for pkg in (compose_eos,compose_cowling):
        d=Path(pkg.__file__).resolve().parent
        for p in sorted(d.rglob("*.py")):
            files["python_frontend/"+pkg.__name__+"/"+p.relative_to(d).as_posix()]=p
    for name in h.source_paths(root,"cowling"):files[name]=root/name
    return root,files

def export_source_identity(receipt=None):
    """Create from actual checkout, or verify installed bytes against an
    explicit checkout receipt. An external receipt is not a signed attestation.
    """
    root,files=_code_files()
    hashes={k:digest(v) for k,v in files.items()}
    if receipt is not None:
        q=read_json(receipt) if not isinstance(receipt,dict) else receipt
        require(q.get("schema")=="ns_cowling.production.source_identity.v1","invalid source identity receipt")
        require(q.get("files")==hashes and q.get("code_sha256")==digest_obj(hashes),"source receipt does not match actual solver code")
        require(all(type(q.get(k)) is str and re.fullmatch("[0-9a-f]{40}",q[k]) for k in ("solver_commit","solver_tree")),"source receipt git identity")
        return dict(q,verification="external_checkout_receipt_verified_against_runtime_bytes")
    require((root/".git").exists(),"installed run requires --source-receipt exported from matching checkout")
    def git(*args):
        return subprocess.check_output(["git","-C",str(root),*args],stderr=subprocess.PIPE,text=True).strip()
    commit=git("rev-parse","HEAD");tree=git("rev-parse","HEAD^{tree}")
    # Actual bytes may be dirty during development; mark this explicitly.
    same=True
    for k,p in files.items():
        z=subprocess.run(["git","-C",str(root),"show",commit+":"+k],capture_output=True)
        if z.returncode or hashlib.sha256(z.stdout).hexdigest()!=hashes[k]:same=False;break
    return dict(schema="ns_cowling.production.source_identity.v1",solver_commit=commit,solver_tree=tree,
        files=hashes,code_sha256=digest_obj(hashes),working_tree_matches_commit=same,verification="local_git_and_runtime_bytes")

def _environment(env):
    import numpy,scipy
    return dict(python=sys.version,executable=str(Path(sys.executable).resolve()),platform=platform.platform(),
        numpy=numpy.__version__,scipy=scipy.__version__,environment={k:env.get(k) for k in
        ("FC","COWLING_FFLAGS","COWLING_LDFLAGS","COWLING_LIBS","LD_LIBRARY_PATH","LD_PRELOAD","LIBRARY_PATH","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS")})

def _env_for(r):
    # The worker imports the actual same package root as the public caller.
    # Do not let the caller's relative PYTHONPATH change meaning on resume.
    env=dict(os.environ);env["PYTHONPATH"]=str(Path(__file__).resolve().parents[1])
    env["COWLING_FFLAGS"]=PROFILES[r["controls"]["compiler_profile"]]
    env["COWLING_LDFLAGS"]="";env["COWLING_LIBS"]="-lblas"
    for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):env[k]="1"
    return env

def _process(argv,env,timeout):
    t=time.monotonic();p=None;timed_out=False
    try:
        p=subprocess.Popen(argv,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,start_new_session=True)
        try:stdout,stderr=p.communicate(timeout=timeout)
        except subprocess.TimeoutExpired:
            timed_out=True
            os.killpg(p.pid,signal.SIGKILL)
            stdout,stderr=p.communicate()
        return dict(argv=argv,exit_code=p.returncode,wall_seconds=time.monotonic()-t,stdout=stdout,stderr=stderr,timed_out=timed_out)
    except OSError as exc:
        if p is not None and p.poll() is None:
            p.kill();p.communicate()
        return dict(argv=argv,exit_code=None,wall_seconds=time.monotonic()-t,stdout=b"",stderr=str(exc).encode(),timed_out=False)

def _save_process(attempt,record,prefix):
    write_bytes(attempt/(prefix+"stdout.txt"),record["stdout"]);write_bytes(attempt/(prefix+"stderr.txt"),record["stderr"])
    return {k:v for k,v in record.items() if k not in ("stdout","stderr")}|{"stdout_sha256":digest(attempt/(prefix+"stdout.txt")),"stderr_sha256":digest(attempt/(prefix+"stderr.txt"))}

def _prepare_build(r,env):
    h=build_support();root=project_root()
    argv=[sys.executable,str(root/"fortran_eos/build_support.py"),"ensure","cowling","--root",str(root)]
    p=_process(argv,env,180)
    if p["exit_code"]!=0:return None,p,None
    try:
        lines=p["stdout"].decode().splitlines();require(len(lines)==1,"unexpected build output")
        lib=Path(lines[0]);m=read_json(lib.parent/"build_manifest.json")
        require(lib.name=="libcowling.so" and m["key"]==h.digest(m["identity"]) and h.valid(lib.parent,"cowling",m["identity"]),"native artifact failed readback")
        require(digest(lib)==m["artifacts"][lib.name]["sha256"],"native artifact byte mismatch")
        abi=m["identity"]["abi"]
        # N10 certified local profile only. No claim for arbitrary Python/compiler.
        require(abi["python"]=="3.12.3" and abi["versions"]=={"numpy":"2.4.2","scipy":"1.17.0"} and abi["system"]=="Linux" and abi["machine"]=="x86_64" and "13.3.0" in m["identity"]["compiler_version"],"runtime profile not qualified by N10")
        return dict(key=m["key"],sha256=digest(lib),path=str(lib),manifest_sha256=digest(lib.parent/"build_manifest.json")),p,m
    except (OSError,ValueError,KeyError,TypeError) as exc:
        p["stderr"]+=("\n"+str(exc)).encode();p["exit_code"]=3
        return None,p,None

def _uncertainty(unit,root=None):
    out={}
    for k in UNCERTAINTY_COMPONENTS:
        status="UNKNOWN" if k in ("source_law","representation","surface_model","cowling_model","closure_model") else "NOT_EVALUATED"
        out[k]=dict(status=status,value=None,unit=unit,method_or_reason="not a measured component for this request; no zero or aggregate inferred")
    if root is not None:
        out["root_polishing"]=dict(status="ESTIMATED",value=root,unit=unit,method_or_reason="N06 local sampled residual/bracket estimate only")
    return out

def _observable(value,unit,reason=None,root=None):
    return dict(value=value,unit=unit,reason=reason,uncertainty=_uncertainty(unit,root))

def _result(case,identity,source,build,worker,execution,receipt_sha):
    r=case["request"];kind=worker["kind"];ok=kind=="science"
    bg=worker.get("background",{})
    status=bg["status"] if ok else "rejected" if kind=="source_rejection" else "unresolved" if kind=="numerical_failure" and execution["status"]=="completed" else "not_evaluated"
    good=status=="accepted";why=worker.get("reason","background not admitted")
    mass=bg.get("mass") if good else None;radius=bg.get("radius") if good else None
    C=convert(mass,"gravitational_mass","M_sun_nominal","geom_km")/radius if good else None
    background=dict(status=status,mass=_observable(mass,"M_sun_nominal",None if good else why),
        radius=_observable(radius,"km",None if good else why),compactness_GM_over_Rc2=C,two_GM_over_Rc2=2*C if good else None)
    modes={}
    for l in ("f","p1"):
        m=worker.get("modes",{}).get(l,dict(science_status="not_evaluated",root_status="not_evaluated",identity_status="not_evaluated",frequency_hz=None,reason=why))
        modes[l]={k:m[k] for k in ("science_status","root_status","identity_status","reason")}
        modes[l]["frequency"]=_observable(m["frequency_hz"],"Hz",m["reason"],m.get("root_estimate_hz") if m["science_status"]=="accepted" else None)
    d=dict(schema="ns_cowling.production.result.v1",solver_commit=source["solver_commit"],solver_tree=source["solver_tree"],
        input_sha256=identity["input_sha256"],config_sha256=identity["config_sha256"],environment_sha256=identity["environment_sha256"],
        build_sha256=None if build is None else build["sha256"],cache_identity=None if build is None else build["key"],
        execution=execution,background=background,modes=modes,profile_normalization="W/max_abs_W;V/max_abs_W[km^-1]",
        check_status="PASS_SCOPED" if execution["exit_code"]==0 else "FAIL",receipt_artifact_sha256=receipt_sha)
    for k in ("source_sha256","ell","closure","conversion","source_jump_count","crossed_jump_count","surface","frequency_window"):d[k]=r[k]
    return validate_result(d,r)

def _science_check(worker,case,build):
    if worker["kind"]!="science":return
    e=worker["evidence"];r=case["request"]
    require(e["source_sha256"]==r["source_sha256"] and e["loaded_sha256"]==build["sha256"] and e["build_key"]==build["key"] and e["backend"]=="fortran_native","science evidence identity mismatch")
    require(e["authority_sha256"]==AUTHORITY_SHA256,"mode authority mismatch")
    require(worker["background"]["status"]=="accepted" and e["background"] is not None,"missing admitted background evidence")
    require(e["actual_controls"]["source_evaluation"]==("fortran_state" if case["source"]["kind"]=="representation" else "analytic_fixture_algebraic"),"source fallback")
    require(e["actual_controls"]["geometry_samples"]==r["controls"]["geometry_samples"],"geometry control mismatch")
    ctl=r["controls"];tc=e["actual_controls"]["tov"];mc=e["actual_controls"]["mode"]
    require(all(tc[k]==ctl[v] for k,v in (("r0_km","center_radius_km"),("rtol","tov_rtol"),("atol","tov_atol"),("max_step_h","tov_max_step_h"),("native_samples","source_samples"))),"actual TOV control mismatch")
    require(all(mc[k]==ctl[v] for k,v in (("rtol","mode_rtol"),("atol","mode_atol"),("max_step_h","mode_max_step_h"),("root_xtol_hz","root_xtol_hz"),("match_h_fraction","match_h_fraction"))),"actual mode control mismatch")
    require(mc["ell"]==r["ell"] and mc["surface_h"]==tc["surface_h"],"actual mode background convention mismatch")
    if r["surface"]["policy"]=="finite_enthalpy_cutoff":require(tc["surface_h"]==r["surface"]["cutoff"]["value"],"actual cutoff mismatch")
    if r["crossed_jump_count"]:
        require(e["actual_controls"]["sharp_match_phase_fraction"]==.5 and e["actual_controls"]["source_restart_relative_jump"]==ctl["source_restart_relative_jump"],"actual sharp controls mismatch")
    if case["source"]["kind"]=="representation":
        require(e["background"]["config"]["source_jump_count"]==r["source_jump_count"] and e["background"]["config"]["crossed_jump_count"]==r["crossed_jump_count"],"background topology mismatch")

    cs=e["candidates"];require(len({c["candidate_id"] for c in cs})==len(cs),"duplicate candidate identity")
    for label,m in worker["modes"].items():
        if m["science_status"]!="accepted":
            require(m["frequency_hz"] is None and bool(m["reason"]),"nonadmitted mode has a value")
            continue
        sel=e["identity"][label];require(sel["status"]=="identified" and sel["candidate_id"]==m["candidate_id"],"accepted mode without identity")
        c=next((q for q in cs if q["candidate_id"]==m["candidate_id"]),None)
        require(c is not None and c["numerical_status"]=="LOCAL_ROOT_DIAGNOSTIC_ADMITTED" and c["frequency_hz"]==m["frequency_hz"] and c["signature"]==sel["seed"]["signature"],"accepted mode lacks exact candidate/seed evidence")
        require(set(c["resolutions"])=={"180","360","720"} and all(q["status"]=="evaluated" and q["signature"]==c["signature"] for q in c["resolutions"].values()),"accepted mode lacks stable three-level profiles")
        require(c["root_evidence"]["uncertainty_hz"]==m["root_estimate_hz"],"root estimate mismatch")
        require(c["root_evidence"]["status"]=="LOCAL_ROOT_DIAGNOSTIC_ADMITTED" and c["root_evidence"]["frequency_hz"]==m["frequency_hz"],"root receipt mismatch")
        require(type(m["root_estimate_hz"]) in (float,int) and math.isfinite(m["root_estimate_hz"]) and 0<=m["root_estimate_hz"]<=max(.1,1e-4*m["frequency_hz"]),"invalid local root estimate")
        require(all(max(abs(q["matching_residual"]),q["join"],q["surface"])<=1e-5 for q in c["resolutions"].values()),"physical profile gate failed")
        require(all(max(v["traction_relative_residual"],v["kinematic_relative_residual"])<=1e-9 for q in c["resolutions"].values() for v in q["interface_junctions"]),"interface gate failed")


def _reuse(attempt,case,identity):
    try:
        marker=read_json(attempt/"commit.json")
        require(marker["schema"]=="ns_cowling.production.case_commit.v1" and marker["identity"]==identity,"stale identity")
        require(set(marker["files"])==set(BASE_FILES),"incomplete commit marker")
        for name,h in marker["files"].items():
            p=attempt/name
            require(p.is_file() and not p.is_symlink() and digest(p)==h,"missing/changed committed artifact")
        require(read_json(attempt/"identity.json")==identity,"identity sidecar mismatch")
        result=validate_result(read_json(attempt/"result.json"),case["request"])
        require(result["execution"]["status"]=="completed","failed execution cannot be reused")
        require(result["receipt_artifact_sha256"]==digest(attempt/"receipt.json"),"result receipt mismatch")
        require(result["input_sha256"]==identity["input_sha256"] and result["config_sha256"]==identity["config_sha256"] and result["build_sha256"]==identity["build_sha256"],"result identity mismatch")
        require(read_json(attempt/"case.json")==case,"case sidecar mismatch")
        require(digest(attempt/"input.bin")==identity["input_sha256"] and digest(attempt/"representation.json")==identity["source_sha256"],"input snapshot identity")
        receipt=read_json(attempt/"receipt.json");worker=read_json(attempt/"worker_result.json");build=read_json(attempt/"build_selection.json")
        require(receipt["identity"]==identity and receipt["worker_result_sha256"]==digest(attempt/"worker_result.json") and receipt["build_manifest_sha256"]==digest(attempt/"build_manifest.json"),"receipt dependency mismatch")
        require(build["key"]==identity["cache_identity"] and build["sha256"]==identity["build_sha256"] and build["manifest_sha256"]==digest(attempt/"build_manifest.json"),"actual build identity mismatch")
        m=read_json(attempt/"build_manifest.json")
        require(m["key"]==build["key"] and m["artifacts"]["libcowling.so"]["sha256"]==build["sha256"],"manifest binary identity mismatch")
        for prefix,name in (("","worker_process"),("build.","build_process")):
            for stream in ("stdout","stderr"):require(receipt[name][stream+"_sha256"]==digest(attempt/(prefix+stream+".txt")),"process log identity")
        require(receipt["worker_process"]["exit_code"]==0,"uncompleted worker")
        _science_check(worker,case,build)
        e=result["execution"]
        require(e["stdout"]==(attempt/"stdout.txt").read_bytes().decode(errors="replace") and e["stderr"]==(attempt/"stderr.txt").read_bytes().decode(errors="replace") and e["command"]==shlex.join(receipt["worker_process"]["argv"]),"execution receipt mismatch")
        require(result==_result(case,identity,receipt["source_identity"],build,worker,e,digest(attempt/"receipt.json")),"result disagrees with worker evidence")
        return result
    except (OSError,ValueError,KeyError,TypeError,StopIteration):return None

def _attempt(case,root,gen,base,source,receipt):
    cid=case["case_id"];parent=root/"cases"/cid
    require(not (root/"cases").is_symlink() and not parent.is_symlink(),"symlink case directory")
    parent.mkdir(parents=True,exist_ok=True)
    previous=sorted(p for p in parent.glob("g[0-9]*") if p.is_dir())
    path=parent/gen
    action="executed";stale=False;interrupted=False
    raw=rep=None
    try:
        r=validate_case(case);p,raw,rep=_source_bytes(case,base)
        require(hashlib.sha256(rep).hexdigest()==r["source_sha256"],"actual source_sha256 does not match declared input")
    except (OSError,ValueError,TypeError,KeyError) as exc:
        path.mkdir();write_json(path/"case.json",case);write_json(path/"diagnostic.json",dict(exit_code=2,reason=str(exc)))
        if raw is not None:write_bytes(path/"input.bin",raw)
        if rep is not None:write_bytes(path/"representation.json",rep)
        return dict(case_id=cid,action=action,attempt=str(path.relative_to(root)),exit_code=2,result=None,reason=str(exc),stale=bool(previous and (previous[-1]/"commit.json").exists()),interrupted=False)
    env=_env_for(r);environment=_environment(env)
    try:build,buildproc,manifest=_prepare_build(r,env)
    except (NativeExecutionError,OSError,ValueError,RuntimeError,KeyError,TypeError) as exc:
        build=manifest=None
        buildproc=dict(argv=[sys.executable,"native_build_preflight"],exit_code=None,wall_seconds=0.,stdout=b"",stderr=str(exc).encode(),timed_out=False)
    identity=dict(input_sha256=hashlib.sha256(raw).hexdigest(),source_sha256=r["source_sha256"],config_sha256=digest_obj(case),
        solver_commit=source["solver_commit"],solver_tree=source["solver_tree"],code_sha256=source["code_sha256"],
        physics_authority_sha256=AUTHORITY_SHA256,environment_sha256=digest_obj(environment),
        build_sha256=None if build is None else build["sha256"],cache_identity=None if build is None else build["key"])
    if previous:
        old=previous[-1];marked=(old/"commit.json").is_file()
        if marked and build is not None:
            result=_reuse(old,case,identity)
            if result is not None:
                return dict(case_id=cid,action="reused",attempt=str(old.relative_to(root)),exit_code=result["execution"]["exit_code"],result=result,reason=result["execution"]["reason"],stale=False,interrupted=False)
        stale=marked;interrupted=not marked
    path.mkdir();write_json(path/"case.json",case);write_bytes(path/"input.bin",raw);write_bytes(path/"representation.json",rep)
    write_json(path/"identity.json",identity);write_json(path/"build_selection.json",build)
    if build is not None:
        raw_manifest=(Path(build["path"]).parent/"build_manifest.json").read_bytes()
        require(hashlib.sha256(raw_manifest).hexdigest()==build["manifest_sha256"] and strict_json(raw_manifest)==manifest,"build manifest changed before execution")
        write_bytes(path/"build_manifest.json",raw_manifest)
    else:write_json(path/"build_manifest.json",None)
    bp=_save_process(path,buildproc,"build.")
    if build is None:
        proc=dict(argv=buildproc["argv"],exit_code=buildproc["exit_code"],wall_seconds=0.,stdout=b"",stderr=buildproc["stderr"],timed_out=buildproc["timed_out"])
        worker=dict(kind="environment_failure",reason="native build/ABI/environment unavailable: "+buildproc["stderr"].decode(errors="replace")[-3000:])
    else:
        argv=[sys.executable,"-m","compose_cowling._run_worker",str(path)]
        proc=_process(argv,env,300)
        try:
            if proc["exit_code"]!=0:raise RuntimeError("native worker failed or timed out")
            worker=read_json(path/"worker_result.json")
            require(worker["kind"] in ("science","source_rejection","numerical_failure","request_error","environment_failure"),"unknown worker status")
            _science_check(worker,case,build)
        except (OSError,ValueError,RuntimeError,KeyError,TypeError) as exc:
            if (path/"worker_result.json").exists():(path/"worker_result.json").rename(path/"worker_result.invalid.json")
            worker=dict(kind="environment_failure",reason="worker output unavailable/invalid: "+str(exc))
    # Input and runtime code identity checked again; never admit a result
    # from an altered dependency or original source that changed during run.
    try:
        require(digest(p)==identity["input_sha256"],"source input changed during execution")
        require(export_source_identity(receipt)["code_sha256"]==source["code_sha256"],"solver source changed during execution")
        if build is not None:require(digest(build["path"])==build["sha256"],"native binary changed during execution")
    except (OSError,ValueError,TypeError,KeyError) as exc:
        if (path/"worker_result.json").exists():(path/"worker_result.json").rename(path/"worker_result.stale.json")
        worker=dict(kind="environment_failure",reason=str(exc))
    write_json(path/"worker_result.json",worker);ep=_save_process(path,proc,"")
    # Preserve actual build, execution logs and source identity in a receipt
    # whose hash is referenced by the versioned physical result.
    receipt_record=dict(schema="ns_cowling.production.case_receipt.v1",identity=identity,source_identity=source,
        input_path=str(p),environment=environment,build_process=bp,worker_process=ep,
        worker_result_sha256=digest(path/"worker_result.json"),build_manifest_sha256=digest(path/"build_manifest.json"))
    write_json(path/"receipt.json",receipt_record)
    kind=worker["kind"];completed=kind in ("science","source_rejection","numerical_failure")
    if kind=="science":
        code=0 if all(m["science_status"]=="accepted" for m in worker["modes"].values()) else 4
        reason=None if code==0 else "one or more requested mode identities unresolved"
    else:code=2 if kind=="request_error" else 3 if kind=="environment_failure" else 4;reason=worker["reason"]
    execution=dict(status="completed" if completed else "failed",exit_code=code,actual_backend="fortran_native" if completed else None,
        command=shlex.join(proc["argv"]),stdout=proc["stdout"].decode(errors="replace"),stderr=proc["stderr"].decode(errors="replace"),reason=reason)
    result=_result(case,identity,source,build,worker,execution,digest(path/"receipt.json"))
    write_json(path/"result.json",result)
    require(set(BASE_FILES)<=set(p.name for p in path.iterdir()),"incomplete result artifact set")
    write_json(path/"commit.json",dict(schema="ns_cowling.production.case_commit.v1",identity=identity,files={n:digest(path/n) for n in BASE_FILES}))
    return dict(case_id=cid,action=action,attempt=str(path.relative_to(root)),exit_code=code,result=result,reason=reason,stale=stale,interrupted=interrupted)

def _summary(rows,generation,error=None):
    codes={x["exit_code"] for x in rows}
    code=2 if error or 2 in codes else 3 if 3 in codes else 4 if 4 in codes or not rows else 0
    counts=dict(executed=sum(x["action"]=="executed" for x in rows),reused=sum(x["action"]=="reused" for x in rows),
        stale=sum(x["stale"] for x in rows),interrupted=sum(x["interrupted"] for x in rows),accepted=sum(x["exit_code"]==0 for x in rows),
        unresolved=sum(x["exit_code"]==4 for x in rows),failed=sum(x["exit_code"] in (2,3) for x in rows))
    return dict(schema=BATCH_SCHEMA,generation=generation,exit_code=code,counts=counts,case_results=rows,config_error=error)

def _generation(root,raw,base,config_path,source_receipt):
    require(not (root/"generations").is_symlink(),"symlink generation directory")
    dirs=sorted(p for p in (root/"generations").glob("g[0-9]*") if p.is_dir() and not p.is_symlink() and re.fullmatch("g[0-9]{6}",p.name))
    n=int(dirs[-1].name[1:])+1 if dirs else 1;gen=f"g{n:06d}"
    d=root/"generations"/gen;d.mkdir(parents=True);write_bytes(d/"config.original.json",raw)
    if isinstance(source_receipt,dict):
        write_json(d/"provided_source_receipt.json",source_receipt);source_receipt=d/"provided_source_receipt.json"
    write_json(d/"config_origin.json",dict(path=None if config_path is None else str(config_path),base=str(base),
        source_receipt=None if source_receipt is None else str(Path(source_receipt).resolve())))
    try:
        config=validate_batch(strict_json(raw));source=export_source_identity(source_receipt)
        write_json(d/"source_identity.json",source)
        rows=[]
        for c in config["cases"]:
            try:row=_attempt(c,root,gen,base,source,source_receipt)
            except (OSError,ValueError,RuntimeError,TypeError,KeyError,subprocess.SubprocessError) as exc:
                # Do not discard earlier successful cases on a later transport
                # failure. Leave every partial attempt for the next resume.
                ap=root/"cases"/c["case_id"]/gen;ap.mkdir(parents=True,exist_ok=True)
                write_json(ap/"transport_failure.json",dict(exit_code=3,reason=str(exc),type=type(exc).__name__))
                row=dict(case_id=c["case_id"],action="executed",attempt=str(ap.relative_to(root)),exit_code=3,result=None,reason=str(exc),stale=False,interrupted=False)
            rows.append(row)
        result=_summary(rows,gen)
    except (OSError,ValueError,RuntimeError,TypeError,KeyError,subprocess.SubprocessError) as exc:
        # Configuration/source-provenance failure before a qualified run.
        # Preserve completed attempt dirs even on unexpected transport error.
        result=_summary([],gen,str(exc))
    write_json(d/"batch_result.json",result);write_json(root/"latest.json",result)
    return result

def _new(root,raw,base,config_path,source_receipt):
    root=Path(root).expanduser().resolve()
    root.mkdir(parents=True,exist_ok=False)
    with (root/".run.lock").open("a+b") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        write_json(root/"run.json",dict(schema="ns_cowling.production.run_directory.v1",original_config_sha256=hashlib.sha256(raw).hexdigest()))
        return _generation(root,raw,base,config_path,source_receipt)

def run_request(config,*,output_dir,base_dir=None,source_receipt=None):
    """Public Python equivalent of run --config. Config is a run.v1 object."""
    return _new(output_dir,canonical(config),Path(base_dir or Path.cwd()).resolve(),None,source_receipt)

def run_file(config,*,output_dir,source_receipt=None):
    p=Path(config).expanduser().resolve()
    return _new(output_dir,p.read_bytes(),p.parent,p,source_receipt)

def resume_run(run_dir,*,config=None,source_receipt=None):
    root=Path(run_dir).expanduser().resolve()
    require(read_json(root/"run.json")["schema"]=="ns_cowling.production.run_directory.v1","invalid run directory")
    with (root/".run.lock").open("a+b") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        dirs=sorted(p for p in (root/"generations").glob("g[0-9]*") if p.is_dir())
        require(bool(dirs),"run has no recorded config")
        last=dirs[-1];old=read_json(last/"config_origin.json")
        p=Path(config).resolve() if config is not None else Path(old["path"]) if old["path"] else None
        raw=p.read_bytes() if p is not None else (last/"config.original.json").read_bytes()
        base=p.parent if p is not None else Path(old["base"])
        return _generation(root,raw,base,p,source_receipt if source_receipt is not None else old["source_receipt"])
