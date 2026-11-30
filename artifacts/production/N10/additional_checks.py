"""N10 additional installed process, typed failures, direct shell cache checks."""
import json,os,sys,subprocess,time,hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parents[3];A=ROOT/"artifacts/production/N10"
ext=Path((A/"install_scratch_path.txt").read_text().strip());py=ext/"wheel/bin/python"
env=dict(os.environ,COMPOSE_EOS_NATIVE_CACHE=str(ext/"cache-wheel"),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",PYTHONNOUSERSITE="1",COMPOSE_EOS_BUILD_PYTHON=str(py))
for name in ("PYTHONPATH","COMPOSE_EOS_FORTRAN_ROOT","COMPOSE_EOS_FORTRAN_EXE","COMPOSE_EOS_NATIVE_BUILD_DIR"):env.pop(name,None)
def read(p):return json.loads(Path(p).read_text())
def run(cmd,name,env0=env,timeout=180):
    t=time.perf_counter();r=subprocess.run(list(map(str,cmd)),cwd=ext/"cwd",env=env0,capture_output=True,text=True,timeout=timeout)
    rec=dict(argv=list(map(str,cmd)),exit_code=r.returncode,stdout=r.stdout,stderr=r.stderr,wall_s=time.perf_counter()-t)
    (A/(name+".json")).write_text(json.dumps(rec,indent=2)+"\n")
    assert r.returncode==0,(name,r.stdout,r.stderr)
    return rec
base=read(A/"wheel-smoke.json")
def smoke(name,env0=env):
    out=A/(name+"-smoke.json")
    run([py,"-I",ext/"installed_smoke.py",ext/"fixture",out,"--installed"],name+"-command",env0)
    return read(out)
serial=[smoke("serial"+str(j)) for j in range(2)]
with ThreadPoolExecutor(max_workers=2) as pool:
    parallel=list(pool.map(smoke,["parallel0","parallel1"]))
assert all(q["smooth"]==base["smooth"] and q["invalid_bracket"]==base["invalid_bracket"] for q in serial+parallel)
# Missing compiler is a structured installed-environment failure even with
# a populated cache; there is no silent cached-library fallback.
code="""import json
from compose_eos.stellar_cowling_native import _native_library
from compose_eos.native import NativeExecutionError
try:_native_library()
except NativeExecutionError as e:
 print(json.dumps({'category':e.category,'operation':e.operation,'message':str(e)}))
 assert e.category=='BLOCKED_ENV' and e.operation=='native_build'
else:raise AssertionError('absent compiler accepted')
"""
missing=run([py,"-I","-c",code],"installed-missing-compiler",dict(env,FC=str(ext/"missing-fc")))
# Explicit shell --signature and --ensure use same verified manifest on
# an existing complete EOS artifact.
eos=Path(next(p for p in base["legacy"]["targets"] if p.endswith("/compose_eos_fortran")))
script=Path(base["profile"]["source_root"])/"fortran_eos/build.sh"
before=hashlib.sha256((eos.parent/"build_manifest.json").read_bytes()).hexdigest()
sig=run(["bash",script,"--signature"],"shell-signature")
assert sig["stdout"].strip()==base["legacy"]["manifests"]["eos"]["key"]
hit=run(["bash",script,"--ensure",eos.parent],"shell-ensure")
assert hashlib.sha256((eos.parent/"build_manifest.json").read_bytes()).hexdigest()==before
# A second arithmetic profile is explicitly qualified only if its actual
# smooth and both sharp anchor comparisons meet the pre-existing bounds.
alt=dict(env,COWLING_FFLAGS="-O0 -fcheck=all -fPIC -shared -ffree-line-length-none -fno-fast-math",COMPOSE_EOS_NATIVE_CACHE=str(ext/"cache-O0"))
q=smoke("checked-O0",alt)
anchor_dir=A/"checked-O0-anchor"
run([py,"-I",ext/"fixture/artifacts/production/baseline_replay/replay_anchors.py",anchor_dir],"checked-O0-anchor-command",alt)
delta={l:abs(q["smooth"]["modes"][l]["frequency_hz"]-base["smooth"]["modes"][l]["frequency_hz"]) for l in ("f","p1")}
assert max(delta.values())<=.005
assert q["invalid_bracket"]==base["invalid_bracket"]
assert all(abs(q["smooth"][k]/base["smooth"][k]-1)<=2e-7 for k in ("M_geom_km","R_km"))
result=dict(serial_parallel_science_and_failure_exact=True,serial_jobs=2,parallel_jobs=2,workers=2,installed_missing_compiler=json.loads(missing["stdout"]),
    shell_signature=sig["stdout"].strip(),shell_ensure_unchanged_manifest=True,alternative_profile=dict(status="PASS_NUMERICAL_EQUIVALENCE",smooth_deltas_hz=delta,
    shared_key=q["native_shared"]["manifest"]["key"],shared_sha256=q["native_shared"]["sha256"],
    anchors=read(anchor_dir/"comparison.json"),scope="same Python/NumPy/SciPy, checked O0 shared library only, not byte-parity claim"))
(A/"additional_results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print("ADDITIONAL",result,flush=True)
