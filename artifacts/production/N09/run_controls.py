"""N09 bounded 6 x 16 actual native controls; no reference frequency fitting."""
import sys,os,json,hashlib,math,time,subprocess,traceback,tempfile
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT/"python_frontend/tests/production"))
from test_native_source_state import load
from compose_eos import stellar_cowling_native as native
from compose_eos.stellar_cowling_native import NativeCowlingDVODE
from compose_eos.stellar_sharp_native import NativeSharpCowlingDVODE
from compose_eos.stellar_cowling_tov_native import solve_tov_contract,solve_background_native
from compose_eos.stellar_cowling import CowlingSettings
from compose_eos.stellar_background import MEV_FM3_TO_PA
from compose_eos.mode_identity import prepare_profile,phase_signature,profile_arrays,legacy_shape
from compose_eos.root_conditioning import derivative_diagnostics,sharp_batch
import gzip
A=ROOT/"artifacts/production";O=Path(sys.argv[1]).resolve();profile=sys.argv[2]
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(p,d):
    tmp=p.with_suffix(".tmp");tmp.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n");tmp.replace(p)
M=read(ROOT/"specs/production/benchmark_matrix.json");cases={x["id"]:x for x in M["cases"]}
R=read(A/"N08/native_comparison.json")["cases"]
I=read(A/"N07/mode_identity.json")["fixed_matrix_cases"]
P=json.loads(gzip.decompress((A/"N07/profiles.json.gz").read_bytes()))
base=dict(center_r0_km=.001,TOV_rtol_atol=[3e-10,3e-11],TOV_geometry_samples=2049,source_auxiliary_sampling=4097,
          mode_rtol_atol=[1e-9,1e-12],root_xtol_hz=1e-5,arithmetic_profile="reference_O2_no_fast_math")
axes=M["accuracy_design"]["axes"]
for axis in axes:assert base[axis["control"]]==axis["levels"][1]
controls=[("baseline",base)]
for axis in axes:
    for k in (0,2):controls.append((axis["control"]+":"+str(k),dict(base,**{axis["control"]:axis["levels"][k]})))
controls.append(("combined_refined",{a["control"]:a["levels"][2] for a in axes}))
assert len(controls)==16
# Prebuild in private scratch. Reuse exact loader's byte key and binding
# machinery, but never write to shared production cache.
scratch=Path(tempfile.mkdtemp(prefix="ns_n09_"+profile+"_",dir=str(O)))
os.environ["TMPDIR"]=str(scratch);tempfile.tempdir=str(scratch)
key=hashlib.sha256(b"".join(p.read_bytes() for p in native._SOURCES)+b"gfortran -O2 -fPIC -lblas").hexdigest()[:18]
directory=scratch/"ns_cowling_native_dvode";directory.mkdir()
lib=directory/("libcowling_"+key+".so")
flags={"checked_O0_no_fast_math":["-O0","-fcheck=all","-fno-fast-math"],"reference_O2_no_fast_math":["-O2","-fno-fast-math"],"O2_ffp_contract_off":["-O2","-fno-fast-math","-ffp-contract=off"]}[profile]
cmd=["gfortran",*flags,"-fPIC","-shared","-ffree-line-length-none",*map(str,native._SOURCES),"-lblas","-o",str(lib)]
p=subprocess.run(cmd,cwd=scratch,text=True,capture_output=True,timeout=120)
build=dict(profile=profile,command=cmd,exit_code=p.returncode,stdout=p.stdout,stderr=p.stderr,compiler=subprocess.check_output(["gfortran","--version"],text=True).splitlines()[0],source_hashes={str(x.relative_to(ROOT)):sha(x) for x in native._SOURCES},sha256=sha(lib) if p.returncode==0 else None)
write(O/("build_"+profile+".json"),build)
if p.returncode==0:
    assert Path(native._native_library()._name)==lib
    import shutil
    shutil.copy2(lib,O/("binary_"+profile+".so"))
class Analytic:
    def __init__(self,kind):self.kind=kind
    def enthalpy_at_density(self,h):return float(h)
    def state_at_enthalpy(self,h):
        if self.kind=="energy":
            e=1e35*math.expm1(h/2);p=e*e/1e35;chi=2*e/1e35
        else:
            rho=299792458.**2/.02*math.expm1(h);p=.01*rho*rho;e=rho*299792458.**2+p;chi=2*p/(e+p)
        return dict(p=p/MEV_FM3_TO_PA,epsilon=e/MEV_FM3_TO_PA,cs2_over_c2=chi)
def prep(cid):
    if cid in ("B03","B04","B05"):
        k=cid+"_cut" if cid!="B05" else cid;ref=R[k];b=ref["reference_background"];br={}
        for label,j in [("f",0),("p1",1)]:
            z=[x for x in ref["native"][-1]["candidates"] if x.get("native_profile_nodes")==[j,j]]
            assert len(z)==1;br[label]=z[0]["bracket_hz"]
        return dict(eos=Analytic("energy" if cid!="B05" else "rest"),nc=b["hc"],hs=b["surface_h"],law=None,source_sha=sha(ROOT/"validation/reference/analytic_fixtures.json"),br=br,identity={x:True for x in br},reference_key=k)
    spec=cases[cid]["parameters"];e,d=load(spec["model"]);i=I[cid];br={};ids={};baseline={}
    for label in ("f","p1"):
        z=i["labels"][label];ids[label]=z["status"]=="identified"
        if ids[label]:
            q=next(q for q in i["candidates"] if q["candidate_id"]==z["candidate_id"]);br[label]=q["bracket_hz"]
            pk=q["resolutions"]["360"]["profile_key"];a=P[pk];rows=a["profile"]
            baseline[label]=profile_arrays([x["phase_index"] for x in rows],a["canonical_radius_km"],[x["W"] for x in rows],[x["V_km_inverse"] for x in rows],a["weight_geom_km2"],expected_phases=2,background_id=q["background_id"])
        else:
            # B13 p1 lacks an identified predecessor: evaluate the N06
            # control-sensitive local bracket without relabeling it.
            br[label]=[2300.,2350.]
    return dict(eos=e,nc=spec["n_c_fm3"],hs=spec["surface_h"],law=spec["conversion"],source_sha=d,br=br,identity=ids,baseline=baseline,reference_key=cid)
def run(cid,tag,c,p):
    t=time.perf_counter();row=dict(case=cid,tag=tag,control=c,source_sha256=p["source_sha"],surface_h=p["hs"],conversion=p["law"],reference_key=p["reference_key"],build_sha256=build["sha256"],modes={})
    if build["exit_code"]!=0:row.update(status="environment_failure",reason="compiler failure",wall_s=time.perf_counter()-t);return row
    try:
        kw=dict(r0_km=c["center_r0_km"],rtol=c["TOV_rtol_atol"][0],atol=c["TOV_rtol_atol"][1],surface_h=p["hs"],max_step_h=.004,native_samples=c["source_auxiliary_sampling"])
        b=solve_tov_contract(p["eos"],p["nc"],**kw) if p["law"] else solve_background_native(p["eos"],p["nc"],source_backend="python_reference",**kw)
        st=CowlingSettings(surface_h=p["hs"],rtol=c["mode_rtol_atol"][0],atol=c["mode_rtol_atol"][1],max_step_h=.002,root_xtol_hz=c["root_xtol_hz"])
        s=NativeSharpCowlingDVODE(b,st,samples=c["TOV_geometry_samples"],coefficient_backend="native_source_cs2",source_restart_relative_jump=.01) if p["law"] else NativeCowlingDVODE(b,st,samples=c["TOV_geometry_samples"])
        row.update(status="evaluated",M_geom_km=b.mass_geom_km,R_km=b.radius_km,hc=b.h_c,hstart=b.h_start,interface_r_km=b.interfaces[0]["r_km"] if getattr(b,"interfaces",[]) else None,actual_tov_config=b.config)
        for label,br in p["br"].items():
            q=dict(bracket_hz=br,status="unresolved",frequency_hz=None,upstream_identity=p["identity"][label])
            try:
                m=s.solve_mode(br,conversion=p["law"],profile_points=360,root_backend="fortran_source_exact") if p["law"] else s.solve_mode(br,profile_points=360)
                f=m["frequency_hz"];q["trial_frequency_hz"]=f
                sig=None;shape=None
                if p["law"]:
                    a=prepare_profile(b,m["profile"],background_id=cid+":"+tag)
                    sig=phase_signature(a);nodes=[sig["W_total"],sig["V_total"]]
                    if p["identity"][label]:shape=legacy_shape(p["baseline"][label],a)
                else:nodes=[m["W_nodes"],m["V_nodes"]]
                d=derivative_diagnostics(sharp_batch(s,p["law"]) if p["law"] else s.root_sample_diagnostics,f,[500.,6000.] if p["law"] else [0.,1e6])
                j=m["relative_join_mismatch"];res=abs(m["matching_residual"]);surface=m["surface_BC_relative"];inter=max([max(x["traction_relative_residual"],x["kinematic_relative_residual"]) for x in m.get("interface_junctions",[])],default=0.)
                q.update(nodes=nodes,signature=sig,shape_vs_N07=shape,join=j,det=res,surface=surface,interface=inter,derivative=d,profile=m["profile"],local_root_estimate_hz=max(c["root_xtol_hz"],max(j,res)*d["inverse_min_slope_hz"]) if d["valid"] else None)
                if not p["identity"][label]:q["reason"]="UPSTREAM_IDENTITY_UNRESOLVED"
                elif nodes!=[int(label=="p1")]*2:q["reason"]="NODE_SIGNATURE_MISMATCH"
                elif shape and min(shape["high"],shape["low"])<.95:q["reason"]="PHASE_OVERLAP_BELOW_THRESHOLD"
                elif not d["valid"]:q["reason"]="ROOT_DERIVATIVE_UNRESOLVED"
                elif max(j,res,surface)>1e-5 or inter>1e-9:q["reason"]="BOUNDARY_OR_JOIN_GATE"
                else:q.update(status="evaluated",frequency_hz=f,reason=None)
            except (ValueError,RuntimeError,ArithmeticError) as exc:q.update(reason=type(exc).__name__+": "+str(exc))
            row["modes"][label]=q
    except (ValueError,RuntimeError,ArithmeticError) as exc:row.update(status="numerical_unresolved",reason=type(exc).__name__+": "+str(exc))
    row["wall_s"]=time.perf_counter()-t
    return row
for cid in M["cohorts"]["accuracy"]:
    p=prep(cid)
    for tag,c in controls:
        if c["arithmetic_profile"]!=profile:continue
        file=O/(cid+"_"+tag.replace(":","_")+".json")
        # Resume only on exact immutable job identity, source, build.
        if file.exists():
            z=read(file)
            assert z["case"]==cid and z["tag"]==tag and z["control"]==c and z["source_sha256"]==p["source_sha"] and z["build_sha256"]==build["sha256"]
            continue
        z=run(cid,tag,c,p);write(file,z)
        print(cid,tag,z["status"],[(k,v["status"],v.get("frequency_hz"),v.get("reason")) for k,v in z["modes"].items()],flush=True)
print("DONE",profile,flush=True)
