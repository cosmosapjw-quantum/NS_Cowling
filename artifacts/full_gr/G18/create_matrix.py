"""Freeze cohort before execution. Source data comes from prior locked audits."""
import copy,hashlib,json,math
from pathlib import Path
from compose_modes.campaign import validate_matrix
from compose_cowling._run_io import digest_obj
from compose_modes.operators import C_KM
A=Path("artifacts/full_gr")
g14=json.loads((A/"G14/finite_audit.json").read_text())
g16=json.loads((A/"G16/finite_audit.json").read_text())
g17=json.loads((A/"G17/campaign_result.json").read_text())
g13=json.loads((A/"G13/finite_audit.json").read_text())
cfg=json.loads(Path("examples/full_gr/mixed_request.json").read_text())
prior={c["case_id"]:c for c in cfg["cases"]}
def q(r,i,u):return dict(real=r,imag=i,unit=u)
def load(c):return copy.deepcopy(prior[c])
def refpath(n):return f"artifacts/full_gr/{n}/finite_audit.json"
def source(path,locator):return dict(path=path,sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),locator=locator)
def phys(req):
    b={k:v for k,v in req["background"].items() if k not in ("rtol","max_step_h")}
    return digest_obj(dict(background=b,perturbation=req["perturbation"]))
def ref_model(bg):return dict(eos_identity=bg["model"]["identity"],central_h=bg["central_h"],radius_km=bg["radius_km"],mass_geom_km=bg["mass_geom_km"],surface_h=bg["surface_h"])
def rr(idx,req):
    r=g14["radial"][idx];R=r["reference_R_km"];lam=r["reference_lambda"][0];scale=C_KM/R
    re=math.sqrt(max(lam,0))*scale;im=math.sqrt(max(-lam,0))*scale
    error=abs(r["comparison"]["reference_refinement"][0])*scale**2/(2*max(re,im))
    bg=g16["backgrounds"]["KR3"] if idx==0 else None
    # Independent Ritz geometry from G14, nominal GM_sun/c^2.
    bgref=dict(eos_identity=g16["backgrounds"]["KR3"]["model"]["identity"],central_h=None,radius_km=R,
               mass_geom_km=r["reference_M_msun"]*1.3271244e20/(299792458.**2*1000),surface_h=0.)
    return dict(model=phys(req),background=bgref,real=re,imag=im,real_target=max(2*math.pi*.1,1e-4*re),
                imag_target=.01*im if im else 0.,real_ref_error=error if re else 0.,imag_ref_error=error if im else 0.,
                source=source(refpath("G14"),f"radial[{idx}].reference_lambda/R"),kind="independent Ritz; fixed-density KR n=1")
def budgetref(name,req):
    v=g16["spectral"][name];d=v["decision"];b=v["budget"]
    bg=g16["backgrounds"]["KR3" if name.startswith("KR3") else "analytic"]
    return dict(model=phys(req),background=ref_model(bg),real=b["omega_real"],imag=b["omega_imag"],
                real_target=d["target_real"],imag_target=d["target_imag"],real_ref_error=d["total_real"],imag_ref_error=d["total_imag"],
                source=source(refpath("G16"),f"spectral/{name}"),kind="G16 empirical multi-control reference; shared equations and partly shared implementation")
cases=[]
def add(id,bs,route,req,res,acc,expected,src):
    cases.append(dict(id=id,benchmarks=bs,route=route,source=src,request=req,accuracy=acc,expected_disposition=expected,reserved=res))
def public(id,bs,req,res,acc,exp,route="public"):
    req["case_id"]=id;req["accuracy"]["operator_budget"]=res if route!="resume" else res//2
    add(id,bs,route,req,res,acc,exp,source("artifacts/full_gr/G17/campaign_result.json",id))
def diag(id,bs,req,res,acc,exp,src):
    add(id,bs,"diagnostic",req,res,acc,exp,src)
stable=load("radial_stable");public("radial_F",["B03","B31"],stable,6500,rr(0,stable),["REFERENCE_TARGET_MATCHED"])
ax=load("axial_pole");public("axial_local",["B07","B31"],ax,31500,budgetref("KR3_axial_local",ax),["REFERENCE_TARGET_MATCHED"])
un=load("radial_unstable");public("radial_unstable",["B04"],un,8500,rr(2,un),["REFERENCE_TARGET_MATCHED"])
ne=load("radial_neutral");public("radial_neutral",["B04"],ne,8500,dict(kind="neutral_screen",source=source(refpath("G16"),"radial/neutral")),["NEUTRAL_UNRESOLVED"])
analytic=dict(kind="analytic",central_h=.15,quartic_mev=0.,susceptibility_mev=300.,max_step_h=.01)
p=dict(sector="polar",ell=2,m=0,closure="equilibrated",boundary="retarded_outgoing")
dip=dict(background=analytic,perturbation=dict(p,sector="dipole",ell=1,boundary="COM_fixed"),bracket_khz=[1.7451,1.7454])
f=g14["dipole"]["reference_f_khz"][-1]*1000
acc=dict(model=phys(dip),background=ref_model(g16["backgrounds"]["analytic"]),real=f*2*math.pi,imag=0.,real_target=max(.1,1e-4*f)*2*math.pi,imag_target=0.,real_ref_error=abs(g14["dipole"]["reference_f_khz"][-1]-g14["dipole"]["reference_f_khz"][-2])*2000*math.pi,imag_ref_error=0.,
    source=source(refpath("G14"),"dipole/reference_f_khz"),kind="independent GL6 same dipole equations")
diag("dipole_COM",["B05"],dip,5000,acc,["REFERENCE_TARGET_MATCHED","NUMERICALLY_UNRESOLVED"],acc["source"])
v=load("polar_pole")
# Actual local root with fixed seed; no region completeness claim.
acc=budgetref("KR3_fluid_A",v)
r=next(x for x in g14["spectral"] if x["id"]=="fluid_A");scale=C_KM/g16["backgrounds"]["KR3"]["mass_geom_km"]
acc.update(real=r["reference"][-1]["k"][0]*scale,imag=r["reference"][-1]["k"][1]*scale,
           real_ref_error=r["comparison"]["reference_refinement"][0]*scale,imag_ref_error=r["comparison"]["reference_refinement"][1]*scale,
           source=source(refpath("G14"),"spectral/fluid_A/reference[-1]"),kind="independent GL6 LD and exterior collocation")
diag("polar_local",["B06"],v,6000,acc,["REFERENCE_TARGET_MATCHED","NUMERICALLY_UNRESOLVED"],acc["source"])
for name,id,bs,closure in [("analytic_low_g","low_g_probe",["B10","B16"],"frozen_composition"),("analytic_high_p","high_p_probe",["B16","B17"],"equilibrated")]:
    k=g16["spectral"][name]["base"]["k"]
    req=dict(background=analytic,perturbation=dict(p,closure=closure),k=k,controls=g16["spectral"][name]["base"]["controls"])
    diag(id,bs,req,4000,dict(kind="fixed_frequency_probe",prior=g16["spectral"][name]["decision"]["damping_status"]),
         ["DIAGNOSTIC_ONLY","NUMERICALLY_UNRESOLVED"],source(refpath("G16"),"spectral/"+name))
css=dict(background=dict(kind="css",central_h=.35,surface_energy=200.,surface_density=.2,transition_h=[.1,.2],energy_jumps=[60.,90.],sound_speeds=[.3,.6,.8],h_max=1.),perturbation=dict(p,conversion=["slow","rapid"]),omega=[2*math.pi*2400,-2*math.pi*12])
diag("css_junctions",["B12","B13","B14","B15"],css,2000,dict(kind="fixed_frequency_transfer_trace",geometry_target=2e-8),["DIAGNOSTIC_ONLY","NUMERICALLY_UNRESOLVED"],source(refpath("G09"),"two-jump CSS"))
z=load("zero");z["background"]["max_step_h"]=.01
public("zero_resume",["B11","B30"],z,5200,dict(kind="stationary_rank_and_marker"),["DIAGNOSTIC_ONLY"],route="resume")
diag("radial_n8_FE",["B17"],dict(background=stable["background"],perturbation=stable["perturbation"],mesh=512,n=8),3500,
     dict(kind="FE_n8",reference_hz=g16["radial"]["high_n"]["reference_frequency_hz"],target_hz=g16["radial"]["high_n"]["target_hz"]),["TARGET_MISSED"],source(refpath("G16"),"radial/high_n"))
diag("analytic_fixtures",["B00","B01"],dict(kind="analytic"),128,dict(kind="exact_fixture"),["DIAGNOSTIC_ONLY"],source(refpath("G11"),"fixtures"))
# Exercise public negative routes separately from actual lower-level computation.
u=load("axial_incomplete");u["perturbation"]=dict(u["perturbation"],sector="dipole",ell=1,m=0,boundary="COM_fixed")
public("dipole_public",["B05"],u,10,dict(kind="unsupported"),["UNSUPPORTED_MODEL"])
u=load("radial_stable");u["background"]=dict(kind="css",central_h=.35)
public("jump_public",["B14","B15"],u,10,dict(kind="unsupported"),["UNSUPPORTED_MODEL"])
u=load("unsupported");public("rotation_public",["B20","B29"],u,10,dict(kind="unsupported"),["UNSUPPORTED_MODEL"])
u=load("rejected");public("invalid_EOS",["B29"],u,10,dict(kind="invalid"),["REJECTED_INPUT"])
u=load("timeout");public("worker_timeout",["B29","B30"],u,1000,dict(kind="timeout"),["WORKER_FAILED"])
# G13 profile comparison: no new solve or invented multiplicity.
rows=g13["physical"]["enthalpy"]["coarse_profiles"]["rows"][:2]
def group(row):
    return [dict(id=x["root_id"],omega=q(*x["omega"],"rad/s"),error=x["error"],profile=[q(*v,"1") for v in x["profile"]],comparison_space=x["provenance"]["comparison_space"],root_status=x["root_status"],multiplicity=x["multiplicity"],local_rank_one_indicator=x["provenance"]["local_rank_one_indicator"]) for x in row["roots"] if x["sector"]=="polar"]
r=dict(case_id="branch_track",operation="track",background=analytic,perturbation=p,spectral_domain=dict(kind="branch_samples",previous=group(rows[0]),current=group(rows[1])),accuracy=dict(stable["accuracy"],backend="python_reference",operator_budget=1))
public("branch_track",["B18"],r,10,dict(kind="prior_profiles"),["DIAGNOSTIC_ONLY"])
# obligations remain exact original list; no post-hoc removal or new future nodes.
base=json.loads(Path("specs/full_gr/benchmark_matrix.json").read_text())
prioronly={"B02":"G03 exact geometry prior only","B08":"G14 polar spacetime prior only","B09":"G08 trapped geometry prior only","B19":"G15 IVP and tail prior only"}
obs=[]
for x in base["cases"]:
    ids=[c["id"] for c in cases if x["id"] in c["benchmarks"]]
    obs.append(dict(id=x["id"],name=x["name"],contract=x["fixture_contract"],case_ids=ids,
        absent_reason=None if ids else prioronly.get(x["id"],"NOT_RUN: later DAG sector/model inputs; no fresh numerical support")))
schedule=[dict(id="serial0",workers=1,cases=["radial_F","axial_local"]),
          dict(id="parallel0",workers=2,cases=["radial_F","axial_local"]),
          dict(id="parallel1",workers=2,cases=["radial_F","axial_local"]),
          dict(id="serial1",workers=1,cases=["radial_F","axial_local"]),
          dict(id="coverage",workers=1,cases=[c["id"] for c in cases if c["id"] not in ("radial_F","axial_local")])]
m=dict(schema="ns_cowling.full_gr.G18.campaign.v1",authority=source("specs/full_gr/benchmark_matrix.json","B00-B31"),
    source_commit="70220e405c6f21ea7a2915c0e08eae392fb07b3e",source_tree="d787500df8a4b6bbeb1ad5aea09a93ff6d37620e",
    caps=dict(cases=64,evaluations=200000,wall_seconds=7200,cpu_seconds=14400,workers=2,worker_limit_gib=2,allocation_gib=4.5,threads=1),
    obligations=obs,cases=cases,schedule=schedule,scope="finite representative G18 cohort; exact targets retained; no global coverage; timing pair repeats identical requests with fresh case directories")
validate_matrix(m)
Path("specs/full_gr/campaign_matrix.json").write_text(json.dumps(m,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
print("cases",len(cases),"attempts",sum(len(s["cases"]) for s in schedule),"reserved",sum(next(c["reserved"] for c in cases if c["id"]==v) for s in schedule for v in s["cases"]))
