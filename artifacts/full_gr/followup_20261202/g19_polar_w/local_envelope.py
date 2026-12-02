"""Apply existing G16 one-factor and joint error-budget construction to a counted mode."""
import argparse
from dataclasses import asdict
import json
from pathlib import Path

import numpy as np
from compose_modes.api import plain, prepare, matcher
from compose_modes.contours import SpectralWindow
from compose_modes.error_budget import (
    ErrorBudget, ErrorComponent, PhysicalDomain, evaluate_budget, simple_root_diagnostic
)
from compose_modes.operators import C_KM

D=Path(__file__).parent


def local(inp, star, patch, seed, base=False):
    a=dict(inp["accuracy"], **patch)
    sw=inp["spectral_domain"]
    k=complex(sw["center"]["real"],sw["center"]["imag"])
    win=SpectralWindow(k,sw["radius"],2,"polar")
    o=matcher(star,inp["perturbation"],a,win,None,a["operator_budget"])
    z=seed
    h=1.e-6
    d=(o.determinant(z+h)-o.determinant(z-h))/(2*h)
    for _ in range(3):
        dz=-o.determinant(z)/d
        z+=dz
        if abs(dz)<1.e-12:
            break
    r=o.residual(z)
    assert abs(z-seed)<.001 and r["svd_relative"]<1.e-7 and r["outgoing_mismatch"]<2.e-6
    rec=dict(k=z, omega=z*o.scale, scale=o.scale, residual=r, accuracy=a,
             correction=abs(o.determinant(z)/d)*o.scale, background=star.identity)
    if base:
        rec["conditioning"]=simple_root_diagnostic(o.matching_matrix,z,h,separation_radius=win.radius,
                                 column_scale=np.linalg.norm(o.matching_matrix(z),axis=0))
    rec["evaluations"]=o._used()
    return rec


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--matrix",required=True,type=Path)
    args=p.parse_args()
    original=json.loads((D/"baseline.json").read_text())
    inp=original["input"]
    seed=complex(*original["component_errors"][0]["k"])
    assert original["result"]["regions"][0]["status"]=="COUNT_MATCHED_NUMERICALLY"
    a=inp["accuracy"]
    star=prepare(inp["background"],a,None)
    fine=prepare(dict(inp["background"],rtol=2.e-12,max_step_h=.0015),a,None)
    changes=dict(background={},center={"center":.00075},surface={"surface":.00005},
                 interior={"rtol":5.e-9,"step":.025,"mesh":64},exterior_grid={"collocation_points":96},
                 ray={"method":"complex_contour"},match={"match":.4})
    joint={key:val for name,patch in changes.items() if name!="ray" for key,val in patch.items()}
    rows={"base":local(inp,star,{},seed,base=True)}
    for name,patch in dict(**changes,joint=joint).items():
        rows[name]=local(inp,fine if name in ("background","joint") else star,patch,seed)
    om=rows["base"]["omega"]
    diffs={name:r["omega"]-om for name,r in rows.items()}
    comp={}
    def measure(name,real,imag,method,status="MEASURED"):
        comp[name]=ErrorComponent(name,real,imag,status,method,"local_envelope.json variants")
    for name in ("eos_representation","interface"):
        measure(name,None,None,"analytic energy polytrope; no material interfaces","NOT_APPLICABLE")
    for name in ("background","center","surface"):
        measure(name,abs(diffs[name].real),abs(diffs[name].imag),"single-factor paired shift in rad/s")
    for name,parts in [("interior",["interior","match"]),("exterior",["exterior_grid","ray"])]:
        fn=sum if name=="interior" else max
        measure(name,fn(abs(diffs[k].real) for k in parts),fn(abs(diffs[k].imag) for k in parts),
                "integrator and matching-point absolute sum" if name=="interior" else "grid / alternate ray componentwise maximum")
    inter=diffs["joint"]-sum(diffs[k] for k in changes if k!="ray")
    measure("interaction",abs(inter.real),abs(inter.imag),"joint minus signed sum of factors; primary exterior grid")
    correction=max(r["correction"] for r in rows.values())
    measure("search",correction,correction,"max residual / local derivative across variants","ESTIMATED")
    cond=rows["base"]["conditioning"]
    floor=cond["roundoff_floor"]*rows["base"]["scale"]
    measure("roundoff",floor,floor,"G16 centered matrix sensitivity × 64 binary64 eps","ESTIMATED")
    domain=PhysicalDomain("KR n=1 K=100 e_c/c^2=3e15 g/cm3","equilibrated","polar",2,"retarded_outgoing",
        "retarded_right_upper_ray","rad/s",-1,"G14 spacetime_polar numerical anchor","infinity")
    budget=ErrorBudget(om.real,om.imag,comp,cond,domain,model_scope={"material":"smooth fixed barotrope","family":"unclassified"})
    limits=json.loads(args.matrix.read_text())["accuracy"]
    decision=evaluate_budget(budget,target_real=limits["w_real_relative"]*abs(om.real),
                         target_imag=limits["w_imag_relative"]*abs(om.imag),safety=limits["sign_factor"])
    out=dict(variants=rows,counted_public_frequency=seed*C_KM/star.mass_geom_km,
             G14_reference_frequency=complex(*original["reference"]["k"])*C_KM/star.mass_geom_km,budget=asdict(budget),
             decision=asdict(decision),targets=limits)
    (D/"local_envelope.json").write_text(json.dumps(plain(out),indent=2,allow_nan=False)+"\n")
    print(cond["status"],decision.frequency_status,decision.damping_status,decision.total_real,decision.total_imag)
