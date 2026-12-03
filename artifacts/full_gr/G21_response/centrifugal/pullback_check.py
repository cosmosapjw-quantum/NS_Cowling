"""Independent differential of the isobar and circumferential chart in RNS packets."""
import argparse
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import lstsq

from circulation import ROOT, EQ, EquilibriumAdapter, RestMassPolytrope, sha, solve_background
from kinetic import hartle, SlowRotationBackground, KEYS


def row(bg,state,x,R,points):
    mu=np.r_[0.,(leggauss(points)[0]+1)/2]
    sn=np.sqrt(1-mu*mu)
    h=np.array([s.h for s in state])
    hx=-np.array([s.dPhi_dr*R*bg.L for s in state])[:,None]
    phi=np.array([s.Phi for s in state])[:,None]
    lo=np.zeros((len(x),len(mu)))
    hi=np.broadcast_to(bg.surface(mu),lo.shape).copy()
    for _ in range(47):
        mid=(lo+hi)/2
        inside=bg.enthalpy_at(mid/(bg.re+mid),mu)[0]>h[:,None]
        lo,hi=np.where(inside,mid,lo),np.where(inside,hi,mid)
    r=.5*(lo+hi)
    sp=r/(r+bg.re)
    rho,gamma,alpha,om=bg.potentials(sp,mu)
    dr,dg,_,dw=[q*bg.re/(r+bg.re)**2 for q in bg.potentials(sp,mu,ds=1)]
    tr,tg,_,tw=[-sn*q for q in bg.potentials(sp,mu,dm=1)]
    circ=np.exp((gamma-rho)/2)*r*sn
    v=(bg.Oc-om)*r*sn*np.exp(-rho)
    ut=np.exp(-(gamma+rho)/2)/np.sqrt(1-v*v)
    # log(circ) and H derivatives in packet (r,theta), including meridional lapse gradients.
    cr=1/r+(dg-dr)/2
    ct=mu/sn+(tg-tr)/2
    vr=v*(1/r-dr)-dw*r*sn*np.exp(-rho)
    vt=v*(mu/sn-tr)-tw*r*sn*np.exp(-rho)
    hr=-(dg+dr)/2+v*vr/(1-v*v)
    ht=-(tg+tr)/2+v*vt/(1-v*v)
    sinT=circ/circ[:,:1]
    cosT=np.sqrt(np.maximum(0.,1-sinT**2))
    eq_grad=cr[:,:1]*hx/hr[:,:1]
    # Remove the equator where the circumferential angle is a degenerate scalar coordinate.
    hr,ht,cr,ct,sinT,cosT,r,alpha,ut,v=[a[:,1:] for a in (hr,ht,cr,ct,sinT,cosT,r,alpha,ut,v)]
    det=hr*ct-ht*cr
    cotT=cosT/sinT
    rx=(ct*hx-ht*eq_grad)/det
    tx=(hr*eq_grad-cr*hx)/det
    rT=-ht*cotT/det
    tT=hr*cotT/det
    N=np.exp(-2*phi)
    mer=ut**2*np.exp(2*alpha)/(R*R*N)
    xx=mer*(rx**2+r*r*tx**2)
    xt=mer*(rx*rT+r*r*tx*tT)/x[:,None]
    tt=mer*(rT*rT+r*r*tT*tT)/(x*x)[:,None]
    pp=ut**2/N*(circ[:,:1]/(R*x[:,None]))**2/(1-v*v)
    out=[]
    for i,c in enumerate(cosT):
        design=np.stack((np.ones_like(c),(3*c*c-1)/2),axis=1)
        # Endpoints amplify numerical cancellation in the inverse coordinate differential.
        hold=(c>.075)&(c<.96)
        coeff=lambda y:lstsq(design[hold],y[hold])[0]
        a,b=coeff(xx[i]);d,e=coeff(tt[i]);f,g=coeff(pp[i])
        basis=sinT[i,hold]*c[hold]
        cross=basis@xt[i,hold]/(basis@basis)
        out.append((a,b,cross,d,e,f,g))
    return np.array(out)


def main(packets,output):
    matrix=json.loads((ROOT/"specs/full_gr/rotating_mode_matrix.json").read_text())
    ref=json.loads((ROOT/"artifacts/full_gr/G23_development/spin/sequence_response.json").read_text())
    index=json.loads((EQ/"index.json").read_text())
    x=np.linspace(.08,.985,38)
    models=[]
    for m in ref["models"]:
        star=solve_background(RestMassPolytrope(matrix["model"]["K_km2"]),
             central_h=m["background"]["h"],rtol=2e-11,max_step_h=.003)
        rot=SlowRotationBackground.solve(star,rtol=3e-11,step=.02)
        coarse=round(1000*star.compactness)
        states=[star.state_at_radius(float(t*star.radius_km)) for t in x]
        exact=hartle(rot,x)
        fits=[]
        for ns,limit in ((401,.035),(401,.017),(201,.035)):
            rows=[r for r in index if r["model"].startswith(f"C{coarse}_N{ns}_") and .00075<r["eta"]<limit]
            vals=[]
            eta=np.array([r["eta"] for r in rows])
            for j in rows:
                path=packets/(j["model"]+".json")
                if sha(path)!=j["manifest"]: raise ValueError("RNS identity")
                bg=EquilibriumAdapter.load(path,interpolation="parity_even")
                vals.append(row(bg,states,x,star.radius_km/bg.L,23).ravel())
            fit=np.polynomial.polynomial.polyfit(eta/max(eta),np.array(vals),2)[1].reshape(len(x),7)/max(eta)
            estimates=dict(zip(KEYS,fit.T))
            rel={k:float(np.linalg.norm(estimates[k]-exact[k])/np.linalg.norm(exact[k])) for k in KEYS}
            print(coarse,ns,limit,rel,flush=True)
            fits.append(dict(grid=ns,limit=limit,relative_l2=rel,
                slopes={k:v.tolist() for k,v in estimates.items()}))
        models.append(dict(compactness=star.compactness,x=x.tolist(),fits=fits))
    output.write_text(json.dumps(dict(scope="first variation of spatial velocity susceptibility measured independently from RNS metric pullback",
        models=models),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("packets",type=Path);ap.add_argument("output",type=Path)
    a=ap.parse_args()
    main(a.packets,a.output)
