"""Odd-in-spin equilibrium dragging and angular momentum at fixed central h."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss
from scipy.optimize import brentq
from compose_modes.background import solve_background
from compose_modes.background_adapters import EquilibriumAdapter, sha
from compose_modes.rotating_modes import RestMassPolytrope
from compose_modes.slow_rotation import SlowRotationBackground

from build_fields import ROOT


def angular_momentum_tests(b):
    u, w = leggauss(44)
    mu = (u+1)/2
    # Volume total: J = integral T^t_phi sqrt(-g) dr dtheta dphi.
    srf = np.array([b.surface_root(float(m)) for m in mu])
    r = (u[:,None]+1)*srf/2
    s = r/(b.re+r)
    rho,gam,alpha,om = b.potentials(s,mu)
    H,_,v = b.enthalpy_at(s,mu)
    h = np.exp(H)
    n = np.expm1(H)/(2*b.K)
    lapse=np.exp((gam+rho)/2)
    B=np.exp((gam-rho)/2)
    ut2=1./((1-v*v)*lapse**2)
    Ttphi=n*h*ut2*(b.Oc-om)*B**2*r**2*(1-mu**2)
    vol=lapse*np.exp(2*alpha)*B*r**2*srf/4*np.outer(w,w)
    Jvolume=4*np.pi*np.sum(vol*Ttphi)
    # Komar angular momentum: exact exterior Killing integral at fixed radial sphere.
    komar=[]
    for mult in (3.,5.,8.):
        r=mult*b.re
        s=r/(b.re+r)
        rho,gam,_,_=b.potentials(s,mu)
        dw=b.potentials(s,mu,ds=1)[3] * b.re/(r+b.re)**2
        integrand=np.exp(gam-2*rho)*r**4*(1-mu**2)*dw
        komar.append(-np.dot(w,integrand)/8)
    return Jvolume,komar


def isobars(b):
    x,w=leggauss(24)
    mu=(x+1)/2
    weight=w/2
    result={}
    for level in (.25,.5,.75):
        radii=[]
        for u in mu:
            upper=b.surface(float(u))
            f=lambda r: float(b.enthalpy_at(r/(b.re+r),u)[0])-b.hc*level
            radii.append(brentq(f,0.,float(upper),xtol=2e-13))
        r=np.array(radii)
        omega=b.potentials(r/(b.re+r),mu)[3]/b.Oc
        for ell in (1,3):
            # <P'_l, P'_j>_(1-mu^2) on the even northern hemisphere.
            shape=Legendre.basis(ell).deriv()(mu)
            result[f"h{level:g}_ell{ell}"]=float((2*ell+1)/(ell*(ell+1))*np.dot(weight,(1-mu**2)*shape*omega))
    return result


def audit(input_dir):
    rows=[]
    T = json.loads((ROOT/"artifacts/full_gr/G23_development/spin/sequence_response.json").read_text())
    mat=json.loads((ROOT/"specs/full_gr/rotating_mode_matrix.json").read_text())
    indices=json.loads((Path(__file__).parent/"index.json").read_text())
    references={}
    for a in T['models']:
        m=a["background"]
        model=round(1000*m["compactness"])
        star=solve_background(RestMassPolytrope(mat["model"]["K_km2"]),central_h=m["h"],rtol=2e-11,max_step_h=.003)
        rotation=SlowRotationBackground.solve(star,rtol=3e-11,step=.02)
        refs=dict(center_drag=1-rotation.fields(0.)["w"],I_over_R3=rotation.inertia)
        for level in (.25,.5,.75):
            x=brentq(lambda x:star.state_at_radius(x*star.radius_km).h-star.central_h*level,.0001,.99999)
            refs[f"h{level:g}_ell1"]=1-rotation.fields(x)["w"]
            refs[f"h{level:g}_ell3"]=0.
        references[model]=refs
    for row in sorted(indices,key=lambda k:k["model"]):
        p=input_dir/(row["model"]+".json")
        if sha(p) != row["manifest"]:
            raise ValueError(str(p))
        b=EquilibriumAdapter.load(p,interpolation="parity_even")
        C=b.manifest["spherical_C"]
        ns=len(b.s)
        eta=b.manifest["eta"]
        R=b.manifest["spherical_radius_km"]/b.L
        datum=dict(id=row["model"],C_label=round(1000*C),N=ns,eta=eta)
        if not b.Oc:
            rows.append(dict(**datum,status="STATIC" if b.manifest["globals"]["axis_ratio"]==1 else "SPIN_UNRESOLVED_BY_RNSID"))
            continue
        vol,kom=angular_momentum_tests(b)
        J=b.manifest["globals"]["J"]
        values=dict(center_drag=float(b.data["omega"][0,0]/b.Oc),
                    I_over_R3=J/(b.Oc*R**3),**isobars(b))
        datum.update(status="ROTATING",total_J=J,volume_J=vol,komar_J=kom,values=values)
        rows.append(datum)
    fits=[]
    for model,ref in references.items():
        for N in (101,201,401):
            for eta_max,degree in ((.009,1),(.017,2),(.035,2),(.061,3),(.12,3)):
                group=[r for r in rows if r["N"]==N and r["C_label"]==model and 0<r["eta"]<=eta_max]
                # A free intercept avoids division of a static-grid offset by eta.
                eta=np.array([r["eta"] for r in group])
                vals={}
                for key in ref:
                    y=np.array([r["values"][key] for r in group])
                    coef=np.polynomial.polynomial.polyfit(eta/eta_max,y,degree)
                    pred=np.polynomial.polynomial.polyval(eta/eta_max,coef)
                    vals[key]=dict(intercept=coef[0],b=coef[1]/eta_max,
                                   hartle=ref[key],max_fit_residual=float(max(abs(y-pred))))
                fits.append(dict(C_label=model,N=N,eta_max=eta_max,degree=degree,n=len(group),values=vals))
    return dict(eta="Omega^2 R_TOV^3/(G M_TOV), fixed central enthalpy",case_count=len(rows),
                interpolation="parity_even",rows=rows,fits=fits)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packets",type=Path)
    parser.add_argument("results",type=Path)
    args=parser.parse_args()
    res=audit(args.packets)
    args.results.write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")
