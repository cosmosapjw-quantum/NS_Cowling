"""N06 local, bounded experiments and authenticated historical C20 comparison."""
import collections,ctypes as ct,copy,gzip,hashlib,json,math,sys,time,shutil
from pathlib import Path
from dataclasses import replace
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"python_frontend/tests/production"))
from test_native_source_state import load,NCS
from test_tov_contract import ConstantEnergy,RestMass
from compose_eos.stellar_background import MEV_FM3_TO_GEOM_KM2
from compose_eos.stellar_cowling import CowlingSettings,C_KM_S
from compose_eos.stellar_cowling_tov_native import solve_tov_contract,solve_background_native
from compose_eos.stellar_sharp_native import NativeSharpCowlingDVODE
from compose_eos.stellar_cowling_native import NativeCowlingDVODE
from compose_eos import stellar_cowling_native as native
from compose_eos.root_conditioning import (search_sharp_window,search_smooth_window,sharp_batch,sharp_polish,
    assess_candidate,derivative_diagnostics,independent_join,scan_window,GATE,reference_polish)
OUT=Path(sys.argv[1]);HIST=Path("/tmp/ns_c20_20261123")
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def write(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
def array_sha(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
base_settings=CowlingSettings(surface_h=3e-8,rtol=1e-9,atol=1e-12,max_step_h=.002,root_xtol_hz=1e-5)
laws={"M2":"rapid","M3":"slow"}
W=(500.,6000.)
def make_solver(name,factor,**bgkw):
    e,d=load(name)
    k=dict(surface_h=3e-8,native_samples=2049,rtol=3e-10,atol=3e-11,max_step_h=.004)
    k.update(bgkw)
    bg=solve_tov_contract(e,NCS[name]*factor,**k)
    return NativeSharpCowlingDVODE(bg,base_settings,samples=4097,coefficient_backend="native_source_cs2",
                                   source_restart_relative_jump=.01),d

# Authenticate original recorded artifacts before copying or analysing them.
first=read(HIST/"MIGRATION_FIRST.json")
final=read(ROOT/"data/cowling_c20_native_tov_pchip_20261123/MIGRATION_FINAL.json")
assert first["status"]=="FAIL_C19_C20_MIGRATION" and final["status"]=="PASS_SCOPED_C19_C20_MIGRATION"
histdir=OUT/"historical"
histdir.mkdir(exist_ok=False)
shutil.copy2(HIST/"MIGRATION_FIRST.json",histdir/"MIGRATION_FIRST.json")
shutil.copy2(HIST/"MIGRATION_FIRST.log",histdir/"MIGRATION_FIRST.log")
for stage in ("c19_baseline_1p","c20_native_1p"):
    (histdir/stage).mkdir()
    for m in ("M2","M3"):
        p=HIST/stage/(m+".json");g=HIST/stage/(m+"_all_scan_points.json.gz")
        h=first["artifacts"][str(p)]
        assert sha(p)==h["json_sha256"] and sha(g)==h["scan_gzip_sha256"]
        for f in (p,g):shutil.copy2(f,histdir/stage/f.name)
flips=[];history={};groups={}
for m in ("M2","M3"):
    a=read(HIST/"c19_baseline_1p"/(m+".json"));b=read(HIST/"c20_native_1p"/(m+".json"))
    c=HIST/"c20_final_2p"/(m+".json")
    assert sha(c)==sha(HIST/"c19_baseline_1p"/(m+".json"))
    assert sha(HIST/"c20_final_2p"/(m+"_all_scan_points.json.gz"))==sha(HIST/"c19_baseline_1p"/(m+"_all_scan_points.json.gz"))
    sa=json.loads(gzip.decompress((HIST/"c19_baseline_1p"/(m+"_all_scan_points.json.gz")).read_bytes()))
    sb=json.loads(gzip.decompress((HIST/"c20_native_1p"/(m+"_all_scan_points.json.gz")).read_bytes()))
    history[m]=dict(c19_sha256=sha(HIST/"c19_baseline_1p"/(m+".json")),initial_c20_sha256=sha(HIST/"c20_native_1p"/(m+".json")),
                    repaired_c20_sha256=sha(c),repaired_byte_identity=True,candidates=0,branch_decisions=0)
    for r,t in zip(a["densities"],b["densities"]):
        factor=r["density_factor"];assert factor==t["density_factor"]
        assert r["local_branches"].keys()==t["local_branches"].keys()
        for label in r["local_branches"]:
            assert r["local_branches"][label]["status"]==t["local_branches"][label]["status"]
        history[m]["branch_decisions"]+=len(r["local_branches"])
        history[m]["candidates"]+=len(r["candidate_eigenvalues"])
        assert len(r["candidate_eigenvalues"])==len(t["candidate_eigenvalues"])
        key=f"{factor:.5f}"
        aa={x["frequency_hz"]:x for x in sa[key]};bb={x["frequency_hz"]:x for x in sb[key]}
        for x,y in zip(r["candidate_eigenvalues"],t["candidate_eigenvalues"]):
            br=x["bracket_hz"];assert br==y["bracket_hz"]
            if x["status"]==y["status"]:continue
            admit=x if x["status"]=="PHYSICAL_ROOT_ADMITTED" else y
            reject=y if admit is x else x
            assert "discontinuous or underresolved" in reject["reason"]
            assert abs(admit["normalized_signed_determinant"])<=GATE and admit["relative_join_mismatch"]<=GATE
            # This is a coarse secant, not the derivative at the root.
            e0=[aa[k] for k in br];e1=[bb[k] for k in br]
            assert all(z["status"]==0 for z in e0+e1)
            row=dict(model=m,factor=factor,bracket_hz=br,c19=x,initial_c20=y,
                 repaired_c20=x,historical_admitted_frequency_hz=admit["frequency_hz"],
                 historical_rejected_trial_frequency_hz=None,
                 c19_endpoints=e0,initial_c20_endpoints=e1,
                 c19_secant_per_hz=(e0[1]["determinant"]-e0[0]["determinant"])/(br[1]-br[0]),
                 initial_c20_secant_per_hz=(e1[1]["determinant"]-e1[0]["determinant"])/(br[1]-br[0]),
                 cause="roundoff-triggered native Brent residual-at-bracket-collapse gate; exact micro-operation per flip not uniquely identified",
                 historical_rejected_trial_note="C19/C20 legacy rejection did not export last trial residual/frequency; not reconstructed from guesses")
            flips.append(row);groups.setdefault((m,factor),[]).append(row)
assert len(flips)==44 and sum(x["candidates"] for x in history.values())==287
assert sum(x["branch_decisions"] for x in history.values())==80

# Three exact old probes: arrays and identities, not just summary prose.
probes={}
for m,factor in (("M2",.55),("M3",.495),("M3",.75)):
    filename=f"{m}_{factor}.npz";p0=HIST/"probe_c19"/filename;p1=HIST/"probe_c20_compatible"/filename;p2=HIST/"probe_c20_final"/filename
    with np.load(p0,allow_pickle=False) as a,np.load(p1,allow_pickle=False) as b,np.load(p2,allow_pickle=False) as c:
        assert set(a.files)==set(b.files)==set(c.files)
        rows={}
        for k in a.files:
            av,bv,cv=a[k],b[k],c[k]
            assert av.shape==cv.shape==bv.shape
            assert np.array_equal(av,cv)
            rows[k]=dict(shape=list(av.shape),c19_array_sha256=array_sha(av),final_array_sha256=array_sha(cv),final_array_equal=True,
                        intermediate_max_abs=float(np.max(abs(av-bv))),intermediate_equal=bool(np.array_equal(av,bv)))
    probes[m+":"+str(factor)]=dict(c19_path=str(p0),c19_file_sha256=sha(p0),intermediate_path=str(p1),intermediate_file_sha256=sha(p1),
                                  final_path=str(p2),final_file_sha256=sha(p2),arrays=rows)
for stage in ("probe_c19","probe_c20_compatible","probe_c20_final"):
    shutil.copy2(HIST/stage/"candidates.json",histdir/(stage+"_candidates.json"))
# Recheck all 44 affected brackets on current N06 source; use a three-step
# derivative stencil even for collapsed rejected trials, never promote them.
for (m,factor),rs in groups.items():
    solver,d=make_solver(m,factor);used=0
    for r in rs:
        q=assess_candidate(solver,r["bracket_hz"],laws[m],W)
        used+=q["compatibility_polish"]["determinant_evaluations"]+q.get("derivative",{}).get("evaluations",0)+int(q["compatibility_polish"]["status"]==0)
        r["current_N06"]=q;r["source_sha256"]=d
    assert used<=2048
    print("FLIPS",m,factor,len(rs),"current statuses",dict(collections.Counter(q["current_N06"]["status"] for q in rs)),"shots",used,flush=True)
    for r in rs:r["current_group_shots"]=used
write(OUT/"historical_admission_analysis.json",dict(schema="ns_cowling.n06.historical_admission.v1",history=history,flips=flips,probe_arrays=probes,
     original_metrics=first["metrics"],repaired_metrics=final["metrics"],
     count=len(flips),directions=dict(collections.Counter(x["c19"]["status"]+" -> "+x["initial_c20"]["status"] for x in flips)),
     status="PASS_SCOPED",note="original and repaired C20 payload byte identities checked; all 44 original decisions preserved; fresh trial evidence not historical reconstruction"))

# Current finite-window search, including the three explicit sensitive cases.
cases={}
selected=[("M2",1.,"B09"),("M3",1.,"B10"),("M2",.55,"B11"),("M3",.495,"B12"),("M3",.75,"B13")]
for m,factor,id in selected:
    solver,d=make_solver(m,factor)
    start=time.perf_counter()
    cov=search_sharp_window(solver,W,conversion=laws[m],frequency_unit="Hz",initial_step_hz=50.,refinement_levels=2,max_points=2048)
    cov.update(case=id,model=m,density_factor=factor,source_sha256=d,conversion=laws[m],
        central_density_fm3=solver.background.central_density_fm3,interface_r_km=solver.background.interfaces[0]["r_km"],
        timing_wall_seconds=time.perf_counter()-start)
    cases[id]=cov
    print("COVERAGE",id,"levels",[(x["unique_scan_points"],len(x["brackets_hz"])) for x in cov["levels"]],
          "shots",cov["determinant_shots"],"admitted",sum(q["status"]=="LOCAL_ROOT_DIAGNOSTIC_ADMITTED" for q in cov["candidates"]),
          "unresolved",cov["unresolved_candidate_count"],flush=True)
# Fixed analytic/no-crossed-jump window in sigma_bar, explicitly converted.
# B02 incompressible is test-only; B05 rest-mass polytrope is a distinct fixture.
class WeakUniform:
    C=1e-5;R=12.
    e=3*C/(4*math.pi*R**2)
    hc=-math.log((3-1/math.sqrt(1-2*C))/2)
    def enthalpy_at_density(self,n):return float(n)
    def state_at_enthalpy(self,h):return dict(p=self.e*math.expm1(h)/MEV_FM3_TO_GEOM_KM2,epsilon=self.e/MEV_FM3_TO_GEOM_KM2,cs2_over_c2=1e100)
def smooth_case(id):
    if id=="B02":
        e=WeakUniform();hs=1e-10
        bg=solve_background_native(e,e.hc,surface_h=hs,source_backend="python_reference",rtol=1e-11,atol=1e-13,native_samples=4097,max_step_h=1e-8)
        st=CowlingSettings(surface_h=hs,rtol=1e-10,atol=1e-13,max_step_h=1e-8)
    elif id=="B05":
        e=RestMass(id);hs=1e-4
        bg=solve_background_native(e,e.hc,surface_h=hs,source_backend="python_reference",rtol=1e-11,atol=1e-13,native_samples=8193,max_step_h=.001)
        st=CowlingSettings(surface_h=hs,rtol=1e-9,atol=1e-12,max_step_h=.002)
    else:
        name={"B07":"M2","B08":"M3"}[id];e,d=load(name);hs=3e-8
        bg=solve_tov_contract(e,.9*e.transitions[0]["n_low"],surface_h=hs,native_samples=2049)
        assert not bg.interfaces
        st=base_settings
    return NativeCowlingDVODE(bg,st,samples=4097)
for id in ("B02","B05","B07","B08"):
    try:
        solver=smooth_case(id);bg=solver.background
        hz=C_KM_S/(2*math.pi)*math.sqrt(bg.mass_geom_km/bg.radius_km**3)
        window=(.2*hz,8*hz);step=np.nextafter((window[1]-window[0])/128,np.inf)
        cov=search_smooth_window(solver,window,frequency_unit="Hz",initial_step_hz=step,refinement_levels=1,max_points=2048)
        cov.update(case=id,sigma_bar_window=[.2,8.],Hz_per_sigma_bar=hz,initial_points=129,
                   mass_geom_km=bg.mass_geom_km,radius_km=bg.radius_km,surface_h=bg.surface_h)
        assert cov["levels"][0]["unique_scan_points"]==129
        if id=="B02":
            target=math.sqrt(2)*hz
            found=[q["frequency_hz"] for q in cov["candidates"] if q["status"]=="LOCAL_ROOT_DIAGNOSTIC_ADMITTED"]
            assert found and min(abs(f/target-1) for f in found)<=1e-3
            cov["analytic_Cowling_f_hz"]=target
        cases[id]=cov
        print("SMOOTH_COVERAGE",id,cov["determinant_shots"],[(q["status"],q.get("frequency_hz")) for q in cov["candidates"]],flush=True)
    except (ValueError,RuntimeError) as exc:
        cases[id]=dict(case=id,status="NUMERICALLY_UNRESOLVED",reason=str(exc),sigma_bar_window=[.2,8.],frequency_hz=None)
        if id=="B02":raise
        print("SMOOTH_UNRESOLVED",id,str(exc),flush=True)
write(OUT/"root_coverage.json",dict(schema="ns_cowling.n06.root_coverage.v1",status="PASS_SCOPED",
     cases=cases,completeness="NOT_CERTIFIED",scope="bounded scans only, no new mode label; unsuccessful intervals retained",
     shot_definition="scheduled sample + native attempted Brent iterations + derivative stencils + independent reconstruction attempts per search; separate bounded historical replay/perturbation experiments"))
