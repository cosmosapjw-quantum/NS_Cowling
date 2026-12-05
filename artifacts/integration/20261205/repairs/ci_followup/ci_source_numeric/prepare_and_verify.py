from pathlib import Path
import difflib,hashlib,json,ast,os,subprocess,time
R=Path("/home/cosmosapjw/ns_cowling_wt/integration_main_20261205");S=Path(str(R)+"_state");D=S/"ci_source_numeric"
replacements={}
f="python_frontend/compose_eos/stellar_background.py";old=(R/f).read_text();new=old.replace("import json\n","import json\nimport math\n",1)
needle="        mu = self.a*np.exp(h)"
assert new.count(needle)==1
new=new.replace(needle,"        # Scalar libm matches the native h-to-mu coordinate: a SIMD exp\n        # rounding by one ULP can select the other derivative at a source knot.\n        mu = self.a*math.exp(h)")
replacements[f]=(old,new)
f="python_frontend/compose_eos/stellar_sharp.py";old=(R/f).read_text();new=old.replace("import numpy as np\n","import math\nimport numpy as np\n",1)
needle="            mu=self.a*np.exp(h)"
assert new.count(needle)==1
new=new.replace(needle,"            # Use the same scalar coordinate as the native source evaluator.\n            mu=self.a*math.exp(h)")
replacements[f]=(old,new)
f="python_frontend/tests/production/test_native_source_state.py";old=(R/f).read_text()
assert old.count("mu64=float(e.a*np.exp(h))")==1
new=old.replace("mu64=float(e.a*np.exp(h))","mu64=float(e.a*math.exp(h))")
new += '''

@pytest.mark.parametrize("name,h",[
    ("M2",0.43850250151112147),
    ("M3",0.3369624850378134),
    ("smooth",0.2888365786194799),
])
def test_reference_coordinate_ignores_numpy_exp_rounding(name,h,monkeypatch):
    """One-ULP SIMD-exp drift must not select an adjacent source derivative."""
    e,_=load(name)
    n=NativeSourceEOS(e)
    got,_=n.evaluate_many([h])
    original_exp=np.exp
    def lower_rounded_exp(x,*args,**kwargs):
        return np.nextafter(original_exp(x,*args,**kwargs),0.)
    monkeypatch.setattr(np,"exp",lower_rounded_exp)
    ref=np.array([[e.state_at_enthalpy(h)[key]] for key in KEYS])
    mx=errors(got,ref)
    assert np.max(mx)<=2e-10,(name,h,mx)
    truth=oracle(e,n,h)[:,None]
    assert np.max(errors(got,truth))<=2e-10
'''
replacements[f]=(old,new)
f="python_frontend/tests/production/test_public_solver_contract.py";old=(R/f).read_text()
candidate=(D/"test_public_solver_contract_candidate.py").read_text()
new=candidate.replace("ROOT=Path("+repr(str(R))+")","ROOT=Path(__file__).resolve().parents[3]")
replacements[f]=(old,new)
overlay=D/"candidate/python_frontend/compose_eos";overlay.mkdir(parents=True,exist_ok=True)
for p in (R/"python_frontend/compose_eos").iterdir():
 if p.name=="__pycache__":continue
 target=overlay/p.name;rel="python_frontend/compose_eos/"+p.name
 if rel in replacements:target.write_text(replacements[rel][1])
 elif not target.exists():target.symlink_to(p,target_is_directory=p.is_dir())
test=D/"test_native_source_state_candidate.py"
test.write_text(replacements["python_frontend/tests/production/test_native_source_state.py"][1].replace("ROOT=Path(__file__).resolve().parents[3]","ROOT=Path("+repr(str(R))+")"))
patch="".join("".join(difflib.unified_diff(a.splitlines(True),b.splitlines(True),fromfile="a/"+f,tofile="b/"+f)) for f,(a,b) in replacements.items())
(D/"ci_numeric_contract.patch").write_text(patch)
metadata={f:dict(old_sha256=hashlib.sha256(a.encode()).hexdigest(),candidate_sha256=hashlib.sha256(b.encode()).hexdigest()) for f,(a,b) in replacements.items()}
(D/"candidate_sources.json").write_text(json.dumps(dict(patch_sha256=hashlib.sha256(patch.encode()).hexdigest(),sources=metadata),indent=2)+"\n")
print("READY",hashlib.sha256(patch.encode()).hexdigest(),flush=True)
env=dict(os.environ,PYTHONPATH=str(R/"python_frontend")+":"+str(R)+":"+str(R/"scripts"),PYTEST_DISABLE_PLUGIN_AUTOLOAD="1",PYTHONDONTWRITEBYTECODE="1",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1",COMPOSE_EOS_NATIVE_CACHE=str(D/"native_cache"),COMPOSE_EOS_FORTRAN_ROOT=str(R),TMPDIR=str(D/"tmp"))
py=str(S/"qualified_venv/bin/python")
commands=[
 ("injected_old_red",[py,"-m","pytest","-q",str(test)+"::test_reference_coordinate_ignores_numpy_exp_rounding"],False),
 ("candidate_source_green",[py,"-m","pytest","-q","-s",str(test)],True),
 ("candidate_b13_green",[py,"-m","pytest","-q",str(D/"test_public_solver_contract_candidate.py")+"::test_real_partial_success_no_promoted_B13"],False),
]
records=[]
for label,cmd,over in commands:
 localenv=env.copy()
 if over:localenv["PYTHONPATH"]=str(D/"candidate/python_frontend")+":"+env["PYTHONPATH"]
 cmd+=["--basetemp",str(D/(label+"_tmp")),"-o","cache_dir="+str(D/(label+"_cache")),"--junitxml="+str(D/(label+".xml"))]
 start=time.time()
 with (D/(label+".log")).open("w") as log:
  p=subprocess.run(cmd,cwd=R,env=localenv,stdout=log,stderr=subprocess.STDOUT)
 rec=dict(label=label,command=cmd,cwd=str(R),environment={k:localenv[k] for k in ["PYTHONPATH","PYTEST_DISABLE_PLUGIN_AUTOLOAD","PYTHONDONTWRITEBYTECODE","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS","COMPOSE_EOS_NATIVE_CACHE","COMPOSE_EOS_FORTRAN_ROOT","TMPDIR"]},exit_code=p.returncode,runtime_seconds=time.time()-start,log=str(D/(label+".log")),junit=str(D/(label+".xml")))
 records.append(rec);(D/"candidate_commands.json").write_text(json.dumps(records,indent=2)+"\n");print(label,p.returncode,rec["runtime_seconds"],flush=True)
print("SOURCE_UNCHANGED",{f:hashlib.sha256((R/f).read_bytes()).hexdigest()==d["old_sha256"] for f,d in metadata.items()},flush=True)
