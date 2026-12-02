"""G16 finite-control accounting for the leakage estimate and external public comparison."""
import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys
import hashlib

from compose_modes.error_budget import ErrorBudget, ErrorComponent, PhysicalDomain, compare_reference, evaluate_budget

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
p=argparse.ArgumentParser()
p.add_argument("folder",type=Path);p.add_argument("--public",type=Path)
p.add_argument("--output",type=Path,required=True)
a=p.parse_args()
high=a.folder.name=="g19_high_p"
key="analytic_high_p" if high else "analytic_low_g"
name="high_p_probe" if high else "low_g_probe"
fixture=next(r["request"] for r in json.loads((ROOT/"specs/full_gr/spherical_release_matrix.json").read_text())["diagnostics"] if r["id"]==name)
data=json.loads((a.folder/"transfer.json").read_text())
old=json.loads((ROOT/"artifacts/full_gr/G16/finite_audit.json").read_text())["spectral"][key]
base=data["base"]
def omega(r):return complex(*r["quartic_root"])*r["scale"]
center=omega(base); delta={n:omega(r)-center for n,r in data.items()}
components={}
def term(name, z, method):
    components[name]=ErrorComponent(name,abs(z.real),abs(z.imag),"MEASURED",method,"transfer.json")
for n in ("eos_representation","interface"):
    components[n]=ErrorComponent(n,None,None,"NOT_APPLICABLE","smooth analytic fixture, zero material interfaces","G19 frozen fixture")
for n in ("background","center","surface","exterior"):
    term(n,delta[n],"one-control re-solve (paired far cut/tolerance for exterior)")
term("interior",complex(max(abs(delta[n].real) for n in ("mesh96","mesh192")),
                        max(abs(delta[n].imag) for n in ("mesh96","mesh192"))),
     "max shifts between 96, 144 and 192 radial elements per side")
expected=sum(delta[n] for n in ("background","center","surface","mesh192","exterior"))
term("interaction",delta["joint"]-expected,"observed joint displacement minus signed constituent shifts")
# High-p does not assume that a real standing wave's damping is well conditioned.
# Compare complex quartic root against first-order real and complex Newton corrections.
term("search",complex(max(abs(r["quartic_root"][0]-r["k"])*r["scale"]+r["residual_real_k"]*r["scale"] for r in data.values()),
                       max(r["derivative_refinement_rad_s"]+r["quartic_vs_linear_imag_rad_s"]+
                           r["complex_linear_imag_shift_rad_s"] for r in data.values())),
     "oriented derivative refinements, residual of standing-wave root and complex leakage linearization tests")
term("roundoff",complex(max(r["residual_real_k"]*r["scale"] for r in data.values()),
                         max(r["matching_arithmetic_rad_s"] for r in data.values())),
     "finite 16/45-digit determinant on same binary64 endpoint matrices; residual floor (no full-multiprecision claim)")
physical=hashlib.sha256(json.dumps(fixture["background"],sort_keys=True).encode()).hexdigest()
domain=PhysicalDomain(physical,fixture["perturbation"]["closure"],"polar",2,"retarded_outgoing",
                      "retarded_right_upper_ray","rad/s",-1,key,"asymptotic_time_infinity")
assert all(abs(r["dFdk"])>0 and r["far_flux"]["far_flux"]>0 for r in data.values())
b=ErrorBudget(center.real,center.imag,components,old["budget"]["conditioning"],domain,model_scope={
    "frequency":"fixed smooth G19 numerical anchor; G16 prior simple-root conditioning",
    "identity":"no physical overtone identification","method":"real frequency leakage and analytic stencil continuation"})
tr=old["decision"]["target_real"]; ti=old["decision"]["target_imag"]
decision=evaluate_budget(b,target_real=tr,target_imag=ti)
out=dict(fixture=name,omega_rad_s=[center.real,center.imag],domain=asdict(domain),
         components={k:asdict(v) for k,v in components.items()},decision=asdict(decision),
         historical_complex_omega_rad_s=old["base"]["omega"],
         historical_target_rad_s=[tr,ti],quantified_precision="finite empirical tests; see transfer methods")
if a.public is not None:
    packet=json.loads(a.public.read_text());r=packet["result"]
    same=packet["case"]["background"]==fixture["background"] and packet["case"]["perturbation"]==fixture["perturbation"]
    assert same
    region=r["regions"][0] if r["regions"] else {}
    out.update(public_evidence=dict(file=a.public.name,sha256=hashlib.sha256(a.public.read_bytes()).hexdigest(),
               run=r["execution"],installed_import=packet["import_file"],status=region.get("status"),
               count=region.get("count"),recovered=region.get("recovered")))
    if len(r["modes"])==1 and region["status"]=="COUNT_MATCHED_NUMERICALLY":
        m=r["modes"][0];q=m["omega"];v=complex(q["real"],q["imag"])
        out["public_comparison"]=compare_reference(domain,domain,v,center,real_error=5*decision.total_real,
            imag_error=5*decision.total_imag,method="real-axis flux plus independent GL6-LD",
            correlation="shared TOV, common endpoint conventions and surface master map; separate interior discretization and outgoing scheme",
            real_target=tr,imag_target=ti)
        out["public_comparison"].update(omega_rad_s=[v.real,v.imag],identity=m["identity_status"],public_rate=m["rate_status"])
    else:out["public_comparison"]={"status":"NO_COUNTED_CANDIDATE"}
a.output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print(key,decision.frequency_status,decision.damping_status,decision.total_real,decision.total_imag,
      out.get("public_comparison",{}).get("status"))
