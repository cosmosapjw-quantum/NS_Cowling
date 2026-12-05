"""Finite numerical budgets for the installed two-jump CSS roots."""
import json, math, sys
from dataclasses import asdict
from pathlib import Path

import numpy as np
from scipy.optimize import root
from compose_modes.api import plain, solve_spectrum
from compose_modes.css_spectrum import _PolarFrame, OperatorBudget, background
from compose_modes.contours import SpectralWindow
from compose_modes.error_budget import (PhysicalDomain, ErrorBudget, ErrorComponent,
    evaluate_budget, simple_root_diagnostic)
from compose_modes.exterior import ExteriorProblem, line_distance
from compose_modes.interfaces import LayeredPolar, InterfaceLaw
from compose_modes.operators import C_KM
from radial_reference import solve as ritz

HERE=Path(__file__).resolve().parent
matrix=json.loads(Path("specs/full_gr/spherical_release_matrix.json").read_text())
criteria=json.loads(Path("specs/full_gr/error_budget_matrix.json").read_text())["accuracy"]
spec=next(s for s in matrix["diagnostics"] if s["id"]=="css_two_jump")
installed=json.loads((HERE/"installed.json").read_text())["cases"]
res={}


def pole_reference(b,laws,k,*,center,rtol,points):
    op=LayeredPolar(b,"equilibrated",2)
    ext=ExteriorProblem.from_background(b,2,"polar")
    def project(z):
        omega=z*C_KM/b.mass_geom_km
        s=op.solve_layered(omega,laws,center_fraction=center,rtol=rtol,max_step_fraction=.012)
        E=ext.collocation(omega,b.radius_km,theta=.9,points=points,scale=18.)["state"].copy()
        E[1]/=b.compactness
        I=s["master"]
        assert min(abs(I[0])/np.linalg.norm(I),abs(E[0])/np.linalg.norm(E))>.02
        return I[1]/I[0]-E[1]/E[0],s,line_distance(I,E)
    z=k
    for _ in range(5):
        f,s,dist=project(z)
        if dist<2e-11:break
        slope=(project(z+1e-7)[0]-f)/1e-7
        z-=f/slope
    assert dist<1e-9 and abs(z-k)<.0001
    # One common phase only, preserving relative signs at both material jumps.
    v=np.concatenate([np.r_[q["left"],q["right"],q["eta"]] for q in s["interfaces"]])
    v=v/np.linalg.norm(v)
    return z*C_KM/b.mass_geom_km,v,dict(k=z,outgoing_line=dist,interface_max=max(
        max(q[n] for n in ("geometry_relative","flux_relative","fluid_relative")) for q in s["interfaces"]),
        surface=s["surface"]["geometry_relative"])


def polar(row,joint):
    b,p,s,a=row["request"]
    star=background(b,a,None); fine=background(dict(b,rtol=1e-11,max_step_h=.0014),a,None)
    k=complex(s["center"]["real"],s["center"]["imag"])
    W=SpectralWindow(k,s["radius"],2,"polar")
    changes=dict(background={},center=dict(center=.001),interior=dict(mesh=128),
                 exterior=dict(method="complex_contour"))
    allpatch={v:w for d in changes.values() for v,w in d.items()}
    def probe(name,patch,bg):
        acc=dict(a,**patch)
        laws=[InterfaceLaw.from_background(bg,i,t) for i,t in enumerate(p["conversion"])]
        fr=_PolarFrame(bg,laws,acc,W,None,OperatorBudget(200000,70))
        matrix=lambda z:fr.matrix(z,fr.method)
        mat=lambda z:np.linalg.det(matrix(z))
        z=k
        slope=(mat(z+1e-6)-mat(z-1e-6))/2e-6
        for _ in range(3):z-=mat(z)/slope
        diag=None
        if name=="base":diag=simple_root_diagnostic(matrix,z,1e-6,separation_radius=W.radius)
        return dict(omega=z*C_KM/bg.mass_geom_km,root_correction=abs(mat(z)/slope)*C_KM/bg.mass_geom_km,
                    conditioning=diag,calls=fr.budget.frequencies,evaluations=fr.budget.evaluations)
    rows={"base":probe("base",{},star)}
    for key,patch in changes.items():rows[key]=probe(key,patch,fine if key=="background" else star)
    rows["joint"]=probe("joint",allpatch,fine)
    z=rows["base"]["omega"];delta={k:r["omega"]-z for k,r in rows.items()}
    refs=[]
    for bg,cent,rt,points in [(star,.002,2e-8,72),(fine,.0008,5e-11,112)]:
        laws=[InterfaceLaw.from_background(bg,i,t) for i,t in enumerate(p["conversion"])]
        refs.append(pole_reference(bg,laws,k,center=cent,rtol=rt,points=points))
    overlap=float(np.clip(abs(np.vdot(refs[0][1],refs[1][1])),0,1))
    def component(key,real,imag,method,status="MEASURED"):
        return ErrorComponent(key,real,imag,status,method,"paired CSS control experiment")
    C={}
    for key in ["eos_representation","surface"]:
        C[key]=component(key,None,None,"exact piecewise analytic EOS and finite-density surface X=0","NOT_APPLICABLE")
    for key in changes:C[key]=component(key,abs(delta[key].real),abs(delta[key].imag),"one-factor shift")
    refdiff=refs[1][0]-z;refgrid=refs[1][0]-refs[0][0]
    C["interface"]=component("interface",max(abs(refdiff.real),abs(refgrid.real)),max(abs(refdiff.imag),abs(refgrid.imag)),
                             "alternative enthalpy multiple shooting with two explicit interface-displacement rows; includes shared bulk discrepancies conservatively")
    d=delta["joint"]-sum(delta[k] for k in changes)
    C["interaction"]=component("interaction",abs(d.real),abs(d.imag),"joint minus signed sum")
    corr=max(r["root_correction"] for r in rows.values())
    C["search"]=component("search",corr,corr,"residual over local derivative","ESTIMATED")
    diag=rows["base"]["conditioning"];floor=diag["roundoff_floor"]*C_KM/star.mass_geom_km
    C["roundoff"]=component("roundoff",floor,floor,"binary64 fixed-frame backward sensitivity","ESTIMATED")
    domain=PhysicalDomain("G19 CSS two jumps "+str(p["conversion"]),"equilibrated","polar",2,"free surface + outgoing",
                          W.sheet,"rad/s",-1,"numerical pole in fixed 0.001 disk","infinity")
    B=ErrorBudget(z.real,z.imag,C,diag,domain,model_scope=dict(family="unclassified",physics="fixed ideal CSS law"))
    D=evaluate_budget(B,target_real=max(2*math.pi*criteria["low_g_interface_f_Hz_floor"],criteria["fluid_real_relative"]*abs(z.real)),
                      target_imag=criteria["fluid_imag_relative"]*abs(z.imag),safety=criteria["sign_factor"])
    installed_w=[complex(m["omega"]["real"],m["omega"]["imag"]) for r in [row,joint] for m in r["result"]["modes"]]
    assert overlap>.99999 and all(D.real_interval[0]<=u.real<=D.real_interval[1] and D.imag_interval[0]<=u.imag<=D.imag_interval[1] for u in installed_w)
    return dict(controls=rows,independent=[dict(omega=t,interface_state=v,diagnostics=d) for t,v,d in refs],
                interface_profile_overlap=overlap,budget=asdict(B),decision=asdict(D))


def radial(row,joint):
    b,p,s,a=row["request"]
    star=background(b,a,None);fine=background(dict(b,rtol=1e-11,max_step_h=.0014),a,None)
    f=row["result"]["modes"][0]["observables"]["frequency_hz"]
    def run(b,a):
        z=solve_spectrum(b,p,s,a).as_dict()
        assert z["execution"]["status"]=="COMPLETED"
        return z["modes"][0]["observables"]["frequency_hz"]
    shifts=dict(background=run(dict(b,rtol=1e-11,max_step_h=.0014),a)-f,center=run(b,dict(a,center=.001))-f,
                ivp=run(b,dict(a,rtol=4e-10,step=.015))-f)
    joint_delta=joint["result"]["modes"][0]["observables"]["frequency_hz"]-f
    shifts["interaction"]=joint_delta-sum(shifts.values())
    r=[ritz(bg,p["conversion"],m,q) for bg,m,q in [(star,16,6),(fine,32,8),(fine,64,10)]]
    refs=[z["frequencies_Hz"][0] for z in r]
    hist=next(x for x in spec["reference"]["laws"] if x["law"]==row["law"])
    lam=row["result"]["modes"][0]["evidence"]["signed_lambda"]
    root_tol_hz=f*(2e-10+1e-10*lam)/(2*lam)
    driver_hz=max(abs(x["alternate_driver_f0_Hz"]-x["frequencies_Hz"][0]) for x in r)
    half=5*(sum(abs(v) for v in shifts.values())+abs(f-refs[-1])+abs(refs[-1]-refs[-2])+abs(f-hist["frequency_hz"])+root_tol_hz+driver_hz)
    distance=float(np.linalg.norm(np.array(r[-1]["profile"])-r[-2]["profile"])/np.linalg.norm(r[-1]["profile"]))
    return dict(public_hz=f,shifts_hz=shifts,search_tolerance_Hz=root_tol_hz,driver_change_Hz=driver_hz,ritz=r,ritz_profile_relative_change=distance,
                g09_hz=hist["frequency_hz"],halfwidth_hz=half,target_hz=hist["target_hz"],
                accepted=bool(half<=hist["target_hz"] and distance<1e-3))


for kind,fn in [("radial",radial),("polar",polar)]:
    for law in ("slow","rapid"):
        rows=[r for r in installed if r["kind"]==kind and r["law"]==law]
        item=fn(*rows);res[kind+"_"+law]=item
        print(kind,law,item.get("halfwidth_hz"),item.get("accepted"),item.get("decision",{}).get("frequency_status"),flush=True)
        (HERE/"controls.json").write_text(json.dumps(plain(res),indent=2,allow_nan=False)+"\n")
