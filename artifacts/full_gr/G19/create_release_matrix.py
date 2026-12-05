"""Freeze representative G19 re-extraction experiment before executing it."""
import copy,hashlib,json,math
from pathlib import Path
A=Path("artifacts/full_gr")
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def rec(p,loc):return dict(path=p,sha256=sha(p),locator=loc)
g17=read("examples/full_gr/mixed_request.json");g18=read("specs/full_gr/campaign_matrix.json");g16=read(A/"G16/finite_audit.json");g14=read(A/"G14/finite_audit.json")
old={v["case_id"]:v for v in g17["cases"]};cohort={v["id"]:v for v in g18["cases"]}
pub=[]
for k,cap in [("radial_stable",6500),("radial_unstable",8500),("radial_neutral",8500),("axial_pole",31500),("polar_pole",71500),("axial_incomplete",6500),("axial_response",4500),("unsupported",10),("rejected",10)]:
 c=copy.deepcopy(old[k]);c["accuracy"]["operator_budget"]=cap;pub.append(c)
for k in ("dipole_public","jump_public"):pub.append(copy.deepcopy(cohort[k]["request"]))
zero=copy.deepcopy(old["zero"]);zero["accuracy"]["operator_budget"]=3500
restart=dict(initial=zero,changed=copy.deepcopy(zero))
restart["changed"]["background"]["rho_c_1e15"]=3.1
analytic=copy.deepcopy(cohort["dipole_COM"]["request"]["background"])
diagnostics=[
 dict(id="dipole_COM",budget=15000,request=copy.deepcopy(cohort["dipole_COM"]["request"]),reference=copy.deepcopy(cohort["dipole_COM"]["accuracy"]),kind="dipole"),
 dict(id="css_two_jump",budget=16500,request=copy.deepcopy(cohort["css_junctions"]["request"]),kind="css",reference=dict(model=g16["interface"]["background"]["model"],background=g16["interface"]["background"],laws=[dict(law=x["law"],seed=x["rows"][-1]["lambda_value"],frequency_hz=x["frequency_hz"],known_lambda_indicator=x["known_lambda_indicator"],target_hz=max(.001,1e-4*x["frequency_hz"])) for x in g16["interface"]["cases"]])),
 dict(id="low_g_probe",budget=4000,kind="fixed_probe",request=copy.deepcopy(cohort["low_g_probe"]["request"]),reference=copy.deepcopy(g16["spectral"]["analytic_low_g"]["decision"])),
 dict(id="high_p_probe",budget=4500,kind="fixed_probe",request=copy.deepcopy(cohort["high_p_probe"]["request"]),reference=copy.deepcopy(g16["spectral"]["analytic_high_p"]["decision"])),
 dict(id="radial_n8_FE",budget=3500,kind="radial_FE",request=copy.deepcopy(cohort["radial_n8_FE"]["request"]),reference=copy.deepcopy(cohort["radial_n8_FE"]["accuracy"]))]
diagnostics[1]["request"]["background"]["max_step_h"]=.003
# Include a fixed frequency polar interface interior reconstruction after the radial checks.
diagnostics[1]["request"]["polar_interior_budget"]=5000
diagnostics[1]["budget"]+=5000
reserve=sum(c["accuracy"]["operator_budget"] for c in pub)+2*zero["accuracy"]["operator_budget"]+sum(d["budget"] for d in diagnostics)
assert reserve<=200000,reserve
claims=[
 ("radial_F","radial F stable",True,"fixed KR n=1 rho=3e15; n=0 signed root and finite frequency agreement"),
 ("radial_growth","radial unstable F",True,"fixed KR n=1 rho=5.7e15; n=0 growth and signed root"),
 ("radial_neutral","neutral disposition",True,"fixed G16 near-neutral density; no claimed exact stability threshold"),
 ("polar_local","smooth polar local pole",True,"KR3 ell=2, finite disk, counted multiplicity and independent G14 comparison; family unclassified"),
 ("axial_local","smooth axial local pole",True,"KR3 ell=2, finite disk and G16 empirical comparison; independent time response lower resolution"),
 ("finite_incomplete","finite contour incompleteness",True,"budget-limited disk; no root absence inference"),
 ("zero_constraint","local stationary constraint",True,"local zero-frequency diagnostic, not global nullspace"),
 ("dipole_COM","COM-fixed ell=1 physical fluid pole",True,"installed lower-level solver plus public adapter and integrated uncertainty needed"),
 ("interface_radial","slow/rapid two-jump radial modes",True,"fixed CSS self-bound, ideal no-shell; public adapter and integrated uncertainty needed"),
 ("interface_polar","interface polar radiative spectrum",True,"actual complex radiative eigenproblem; fixed-frequency interior alone insufficient"),
 ("stratified_g","stratified low-frequency modes",True,"frozen closure; low-frequency real and imaginary error budget required"),
 ("high_p","high p candidate / overtones",True,"high-frequency candidate and integrated error; fixed probe not root certification"),
 ("radial_high","high radial n=8",True,"FE and independent phase at locked target"),
 ("polar_w","polar spacetime branch",True,"G14 prior local reference; fresh candidate and integrated envelope needed"),
 ("global_stationary","global stationary nullspace",True,"global solution basis, not local rank"),
 ("damping_api","integrated radiative damping returned by API",True,"no automatic G16 accuracy inheritance"),
 ("forced_response","prescribed axial derivative-jump response",False,"fixed off-cut source points; not continuum inversion"),
 ("finite_empty","verified empty finite disk",False,"G17 prior count 0, not freshly rerun in G19")
]
refs=[rec("artifacts/full_gr/"+p,"complete prior record") for p in ["G09/finite_audit.json","G11/finite_audit.json","G12/finite_audit.json","G14/finite_audit.json","G15/finite_audit.json","G16/finite_audit.json","G17/campaign_result.json","G18/finite_audit.json","G18/compact_index.json","G18/installed_source.json","G18/distribution_sha256.txt"]]
refs.extend([rec("specs/full_gr/"+p,"immutable epoch authority") for p in ["baseline.json","dag_lock.json","benchmark_matrix.json","capabilities.json","source_registry.json","error_budget_matrix.json","campaign_matrix.json"]])
m=dict(schema="ns_cowling.full_gr.G19.matrix.v1",source_commit="812a0134f51c32a34eba00588da00fb429cf47f4",
 source_tree="a730b41aca4bfe7569821d2f850887ffb410d892",references=refs,
 public=dict(schema=g17["schema"],cases=pub),restart=restart,diagnostics=diagnostics,
 targets=dict(radial_stable=cohort["radial_F"]["accuracy"],radial_unstable=cohort["radial_unstable"]["accuracy"],
    polar_pole=cohort["polar_local"]["accuracy"],axial_pole=cohort["axial_local"]["accuracy"]),
 claims=[dict(id=i,capability=c,mandatory=m,scope=s) for i,c,m,s in claims],
 caps=dict(evaluations=200000,reservation=reserve,cases=64,workers=1,worker_limit_gib=2,wall_seconds=7200,threads=1),
 scope="fixed fresh candidate representative re-execution; prior validation preserved; local candidate, not global family certification")
Path("specs/full_gr/spherical_release_matrix.json").write_text(json.dumps(m,indent=2,allow_nan=False)+"\n")
print("G19 reserved",reserve,"public",len(pub),"diagnostic",len(diagnostics),"mandatory",sum(x[2] for x in claims))
