"""Bounded G02 validation, including explicit G02-only smaller allocation.

Default L/S behavior is preserved. See G02/resume/allocation_policy.json.
The reduced S allocation executes the same scientific commands, with a
strictly smaller enforced memory/time budget. Never mutates DAG status.
"""
from pathlib import Path
import argparse, hashlib, json, os, platform, resource, subprocess, sys, time

ROOT=Path(__file__).resolve().parents[3]
def read(p):return json.loads(p.read_text())
def write(p,d):p.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def allocation_preflight(dag,profile,mem,memory_gib=None):
    """Pure allocation decision, no host setting change and no override of
    observed available memory. The only approved smaller allocation is the
    G02-specific two-GiB serial execution, previously measured under L.
    """
    if dag["nodes"][2]["id"]!="G02" or dag["nodes"][2]["resource_profile"]!="S":
        raise ValueError("wrong G02 allocation context")
    if profile not in ("L","S") or type(mem) is not int or mem<0:
        raise ValueError("invalid resource profile or available memory")
    original=dict(dag["resource_profiles"][profile])
    if original["memory_gib"]!=({"L":2,"S":8}[profile]):
        raise ValueError("unexpected frozen memory ceiling")
    effective=dict(original)
    if memory_gib is not None:
        if profile!="S" or type(memory_gib) is not int or memory_gib!=2:
            raise ValueError("only G02 S with explicit 2 GiB allocation is authorized")
        effective["memory_gib"]=2
        effective["wall_seconds"]=min(original["wall_seconds"],600)
        effective["max_processes"]=1
    limit=effective["memory_gib"]*2**30
    return dict(requested=profile,required_node_profile="S",mem_available_bytes=mem,
                required_half_available_bytes=2*limit,profile_limits=original,effective_limits=effective,
                allocation_policy="G02_REDUCED_S_2GIB" if memory_gib is not None else "ORIGINAL_DEFAULT",
                preflight="PASS" if 2*limit<=mem else "BLOCKED_RESOURCE")

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--profile",choices=("L","S"),default="S")
    ap.add_argument("--memory-gib",type=int,choices=(2,),help="explicit G02-only smaller S allocation; default is unchanged")
    ap.add_argument("--output",type=Path,required=True)
    args=ap.parse_args();out=args.output.resolve();out.mkdir(parents=True,exist_ok=False)
    dag=read(ROOT/"specs/full_gr/dag_lock.json")
    assert dag["nodes"][2]["id"]=="G02" and dag["nodes"][2]["resource_profile"]=="S"
    mem=int(next(x for x in open("/proc/meminfo") if x.startswith("MemAvailable:")).split()[1])*1024
    profile=allocation_preflight(dag,args.profile,mem,args.memory_gib)
    ctl=profile["effective_limits"];limit=ctl["memory_gib"]*2**30
    profile.update(source_commit=subprocess.check_output(["git","-C",str(ROOT),"rev-parse","HEAD"],text=True).strip(),
         dag_sha256=sha(ROOT/"specs/full_gr/dag_lock.json"),platform=platform.platform(),python=sys.version,
         scope="one serial worker; per-process RLIMIT_AS; no stellar solve; L result does not admit G02 S")
    if args.memory_gib is not None:
        policy=ROOT/"artifacts/full_gr/G02/resume/allocation_policy.json"
        d=read(policy)
        if d["node"]!="G02" or d["original_dag_sha256"]!=profile["dag_sha256"] or d["effective_memory_gib"]!=2:
            raise ValueError("invalid reduced allocation policy")
        profile["allocation_policy_sha256"]=sha(policy)
    write(out/"preflight.json",profile);print("PREFLIGHT",json.dumps(profile),flush=True)
    if profile["preflight"]!="PASS":
        write(out/"campaign_result.json",dict(status="BLOCKED_RESOURCE",profile=args.profile,executed_commands=[],reason="locked half-MemAvailable preflight"))
        return 3
    env=dict(os.environ,PYTHONPATH=str(ROOT/"python_frontend"),COMPOSE_EOS_NATIVE_CACHE=str(out/"cache"),
       G02_NATIVE_KERNEL=str(out/"native/libmaterial_contract.so"),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",
       MKL_NUM_THREADS="1",PYTEST_DISABLE_PLUGIN_AUTOLOAD="1",FC="gfortran",
       COWLING_FFLAGS="-O2 -fPIC -shared -ffree-line-length-none",COWLING_LDFLAGS="",COWLING_LIBS="-lblas")
    for k in ("COMPOSE_EOS_FORTRAN_ROOT","COMPOSE_EOS_FORTRAN_EXE","COMPOSE_EOS_NATIVE_BUILD_DIR"):env.pop(k,None)
    native=out/"native";native.mkdir()
    records=[];start=time.monotonic()
    def cap():
        resource.setrlimit(resource.RLIMIT_AS,(limit,limit))
    def call(name,cmd,cwd=ROOT):
        t=time.monotonic();remain=ctl["wall_seconds"]-(t-start)
        if remain<=0:raise TimeoutError("campaign wall cap")
        log=out/(name+".log")
        with log.open("wb") as f:
            r=subprocess.run(list(map(str,cmd)),cwd=cwd,env=env,stdout=f,stderr=subprocess.STDOUT,
                             preexec_fn=cap,timeout=remain)
        rec=dict(name=name,argv=list(map(str,cmd)),cwd=str(cwd),exit_code=r.returncode,
                 wall_s=time.monotonic()-t,log=log.name,sha256=sha(log),
                 child_maxrss_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
                 inherited_RLIMIT_AS_bytes=limit)
        records.append(rec);write(out/"commands.json",records);print(name,r.returncode,rec["wall_s"],flush=True)
        if r.returncode!=0:raise RuntimeError(name+" failed")
    try:
        call("compile",["gfortran","-O2","-fPIC","-shared","-Wall","-Wextra","-Werror","-fcheck=all",
                       "-ffpe-trap=invalid,zero,overflow",ROOT/"fortran_modes/src/material_contract.f90",
                       "-o",native/"libmaterial_contract.so"],native)
        call("pytest",[sys.executable,"-m","pytest","-q","-rs","--basetemp",out/"pytest",
           "python_frontend/tests/full_gr/test_material.py",
           "python_frontend/tests/full_gr/test_conventions.py","python_frontend/tests/full_gr/test_g00_acceptance.py",
           "python_frontend/tests/production/test_units_and_contract.py"])
        call("audit",[sys.executable,ROOT/"artifacts/full_gr/G02/finite_audit.py",out/"finite_audit.json"])
    except (OSError,RuntimeError,subprocess.TimeoutExpired,TimeoutError) as exc:
        write(out/"campaign_result.json",dict(status="FAILED_OR_UNRESOLVED",profile=args.profile,executed_commands=records,reason=str(exc)))
        return 1
    libs=list((out/"cache/cowling").glob("*/libcowling.so"));assert len(libs)==1
    binaries=[dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size) for p in
             [native/"libmaterial_contract.so",libs[0],libs[0].parent/"build_manifest.json"]]
    status=("PASS_L_PREPARATORY" if args.profile=="L" else
            "PASS_S_CAMPAIGN_REDUCED_ALLOCATION" if args.memory_gib is not None else "PASS_S_CAMPAIGN")
    write(out/"campaign_result.json",dict(status=status,
         profile=args.profile,allocation=profile,executed_commands=records,binaries=binaries,wall_s=time.monotonic()-start,
         scope=profile["scope"],compiler=subprocess.check_output(["gfortran","--version"],text=True).splitlines()[0],
         source_files={str(p.relative_to(ROOT)):sha(p) for p in [ROOT/"fortran_modes/src/material_contract.f90",
             ROOT/"python_frontend/compose_modes/material.py",ROOT/"python_frontend/compose_modes/conventions.py",
             ROOT/"python_frontend/tests/full_gr/test_material.py",ROOT/"specs/full_gr/material.schema.json",
             ROOT/"artifacts/full_gr/G02/finite_audit.py",Path(__file__).resolve()]},
         audit_sha256=sha(out/"finite_audit.json")))
    return 0
if __name__=="__main__":raise SystemExit(main())
