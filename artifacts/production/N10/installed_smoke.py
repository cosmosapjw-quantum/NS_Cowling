"""Scientific installed-package smoke. Input fixture root is external."""
import argparse,hashlib,json,math,os,subprocess,sys,time
from pathlib import Path
import numpy as np
import scipy
import compose_eos,compose_cowling
from compose_eos.native import project_root,executable,build_support,NativeExecutionError
from compose_eos import stellar_cowling_native as native
from compose_eos.stellar_cowling_tov_native import solve_background_native
from compose_eos.stellar_cowling import CowlingSettings
from compose_eos.stellar_background import MEV_FM3_TO_PA
from compose_cowling.solver import _compile_solver,solve_cowling_spectrum
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
class Rest:
    def enthalpy_at_density(self,h):return float(h)
    def state_at_enthalpy(self,h):
        rho=299792458.**2/.02*math.expm1(h);p=.01*rho*rho;e=rho*299792458.**2+p
        return dict(p=p/MEV_FM3_TO_PA,epsilon=e/MEV_FM3_TO_PA,cs2_over_c2=2*p/(e+p))
def main():
    p=argparse.ArgumentParser();p.add_argument("fixture",type=Path);p.add_argument("output",type=Path);p.add_argument("--installed",action="store_true");p.add_argument("--legacy",action="store_true");a=p.parse_args()
    root=project_root();helper=build_support(root)
    assert not os.environ.get("COMPOSE_EOS_FORTRAN_ROOT") and not os.environ.get("COMPOSE_EOS_FORTRAN_EXE")
    if a.installed:
        assert root==Path(sys.prefix)/"share"/"compose-eos",root
        assert Path(compose_eos.__file__).is_relative_to(Path(sys.prefix))
        assert not (root/"build").exists()
    t=time.perf_counter();lib=Path(native._native_library()._name);cold=time.perf_counter()-t
    t=time.perf_counter();assert native._native_library()._name==str(lib);pinned=time.perf_counter()-t
    t=time.perf_counter();assert helper.ensure(root,"cowling")/"libcowling.so"==lib;warm=time.perf_counter()-t
    b=solve_background_native(Rest(),math.log1p(.1),r0_km=.0003,surface_h=1e-4,native_samples=8193,rtol=2e-10,atol=2e-12,max_step_h=.001,source_backend="python_reference")
    s=native.NativeCowlingDVODE(b,CowlingSettings(surface_h=1e-4,rtol=2e-10,atol=2e-13,max_step_h=.001,root_xtol_hz=1e-6),samples=8193)
    smooth={}
    for label,br,n in (("f",(1513.,1574.),0),("p1",(3368.,3429.),1)):
        q=s.solve_mode(br,profile_points=360)
        assert q["W_nodes"]==q["V_nodes"]==n
        smooth[label]={k:q[k] for k in ("frequency_hz","W_nodes","V_nodes","matching_residual","relative_join_mismatch","surface_BC_relative")}
    # A genuine invalid input failure is kept separate from build success.
    try:s.solve_mode((0.,0.),profile_points=360)
    except (RuntimeError,ValueError) as exc:negative=dict(type=type(exc).__name__,reason=str(exc))
    else:raise AssertionError("invalid bracket accepted")
    out=dict(profile=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,prefix=sys.prefix,package=compose_eos.__file__,source_root=str(root)),
             native_shared=dict(path=str(lib),sha256=sha(lib),manifest=json.loads((lib.parent/"build_manifest.json").read_text()),loaded_libraries=helper.check_loaded(lib),
                                cold_s=cold,verified_warm_s=warm,in_process_pinned_s=pinned),
             smooth=dict(M_geom_km=b.mass_geom_km,R_km=b.radius_km,modes=smooth),invalid_bracket=negative)
    if a.legacy:
        eos=executable();driver,cell=_compile_solver()
        x=compose_eos.read_compose(a.fixture/"BBB_BHF2")
        q=solve_cowling_spectrum(x,200.*MEV_FM3_TO_PA)
        assert q["status"]=="ok" and q["backend"]=="Fortran" and 0<q["f_hz"]<q["p1_hz"]
        nml=a.output.with_suffix(".nml")
        nml.write_text("&generation\n model='GM_GM1'\n family='core'\n n_points=3\n n_min=.1\n n_max=.4\n/\n")
        gen=a.output.parent/(a.output.stem+"_generated")
        run=subprocess.run([str(root/"fortran_eos/run-generator.sh"),str(nml),str(gen)],env=dict(os.environ,COMPOSE_EOS_BUILD_PYTHON=sys.executable),capture_output=True,text=True,timeout=300)
        assert run.returncode==0,(run.stdout,run.stderr)
        gr=json.loads((gen/"RESULT.json").read_text());assert gr["rows"]==3 and gr["backend"]=="fortran"
        out["legacy"]=dict(science=q,generator=gr,generator_stdout=run.stdout,generator_stderr=run.stderr,
            targets={str(p):sha(p) for p in (eos,eos.parent/"compose_eos_generate",driver,cell)},
            manifests={k:json.loads((v.parent/"build_manifest.json").read_text()) for k,v in (("eos",eos),("solver",cell))})
    a.output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("SMOKE",a.output,smooth,flush=True)
if __name__=="__main__":main()
