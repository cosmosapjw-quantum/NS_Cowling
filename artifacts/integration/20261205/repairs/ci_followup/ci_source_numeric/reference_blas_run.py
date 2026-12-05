from pathlib import Path
import subprocess, os, json, time, hashlib
R=Path("/home/cosmosapjw/ns_cowling_wt/integration_main_20261205")
S=Path(str(R)+"_state")
D=S/"ci_source_numeric"; D.mkdir(exist_ok=True)
py=S/"qualified_venv/bin/python"
env=dict(os.environ, PYTHONPATH=str(R/"python_frontend")+":"+str(R)+":"+str(R/"scripts"),
    PYTEST_DISABLE_PLUGIN_AUTOLOAD="1",PYTHONDONTWRITEBYTECODE="1",
    OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1",
    COMPOSE_EOS_NATIVE_CACHE=str(D/"native_cache"),TMPDIR=str(D/"tmp"))
(D/"tmp").mkdir(exist_ok=True)
env["LD_LIBRARY_PATH"]="/usr/lib/x86_64-linux-gnu/blas"
env["COWLING_LIBS"]="/usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.0"
files=["python_frontend/tests/production/test_native_source_state.py",
"python_frontend/tests/production/test_public_solver_contract.py",
"fortran_eos/src/compose_eos_source_state.f90","python_frontend/compose_eos/stellar_background.py",
"python_frontend/compose_eos/whole_crust.py","python_frontend/compose_eos/stellar_sharp.py"]
hashes={f:hashlib.sha256((R/f).read_bytes()).hexdigest() for f in files}
cmd=[str(py),"-m","pytest","-q","-s","python_frontend/tests/production/test_native_source_state.py::test_conformance",
"python_frontend/tests/production/test_public_solver_contract.py::test_real_partial_success_no_promoted_B13",
"--basetemp",str(D/"reference_blas_tmp"),"-o","cache_dir="+str(D/"pytest_cache"),"--junitxml="+str(D/"reference_blas_original.xml")]
start=time.time()
with (D/"reference_blas_original.log").open("w") as out:
 p=subprocess.run(cmd,cwd=R,env=env,stdout=out,stderr=subprocess.STDOUT)
rec=dict(command=cmd,cwd=str(R),environment={k:env[k] for k in ["PYTHONPATH","PYTEST_DISABLE_PLUGIN_AUTOLOAD","PYTHONDONTWRITEBYTECODE","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS","COMPOSE_EOS_NATIVE_CACHE","TMPDIR","LD_LIBRARY_PATH","COWLING_LIBS"]},
 source_hashes=hashes,exit_code=p.returncode,runtime_seconds=time.time()-start,
 changed_inputs=[f for f in files if hashlib.sha256((R/f).read_bytes()).hexdigest()!=hashes[f]],
 log=str(D/"reference_blas_original.log"),junit=str(D/"reference_blas_original.xml"))
(D/"reference_blas_original_receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
print(json.dumps(rec,indent=2),flush=True)
print((D/"reference_blas_original.log").read_text()[-5000:],flush=True)
