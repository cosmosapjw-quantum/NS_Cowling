"""Fixed-H velocity susceptibility in the G21 circulation chart."""
import argparse
import json

import numpy as np
from numpy.polynomial.legendre import leggauss
from functools import lru_cache
from pathlib import Path
from scipy.special import gammaln, lpmv

from circulation import ROOT, Response, profile_fit
from compose_modes.background import solve_background
from compose_modes.rotating_modes import RestMassPolytrope, q_lm
from compose_modes.slow_rotation import SlowRotationBackground
from compose_modes.slow_rotation import q_at

KEYS = ("rr0","rr2","rt","tt0","tt2","pp0","pp2")


def hartle(rot,x,degree=12):
    """Coefficients normalized by N=e^-2Phi and spherical radii. See README."""
    t=np.linspace(.008,.999,100)
    vals=[rot.fields(float(z)) for z in t]
    C=rot.tov.compactness
    hc=rot.exterior_coefficients[2]
    s0,s2,d=[profile_fit(t,val,degree) for val in (
        [C*f["xi0"]/z for z,f in zip(t,vals)],
        [C*f["xi2"]/z for z,f in zip(t,vals)],
        [C*(f["xi2"]/z+f["k2"]) for z,f in zip(t,vals)])]
    out=[]
    for r in x:
        u,e,p,phi,g,de=q_at(rot.tov,float(r))
        f=rot.fields(float(r))
        B=1/(1-2*u/r)
        lamprime=(4*np.pi*r*e-u/r**2)*B
        z=r*r
        a,b,sh=s0(z),s2(z),d(z)
        ap,bp=a+2*z*s0.deriv()(z),b+2*z*s2.deriv()(z)
        cent=-2*C*hc
        vel=C*np.exp(-2*phi)*z*f["w"]**2
        out.append((B*(cent+2*(lamprime*r*a+C*f["m0"]/(r-2*u)+ap)),
                    2*B*(lamprime*r*b+C*f["m2"]/(r-2*u)+bp),
                    -3*B*b-3*z*d.deriv()(z),
                    cent+2*a+sh,-2*sh,
                    cent+2*a-sh+2*vel/3,-2*vel/3))
    return dict(zip(KEYS,np.array(out).T))


@lru_cache(maxsize=2048)
def coefficients(out_l,kind,j,m):
    mu,wt=leggauss(40)
    ss=1-mu**2;s=np.sqrt(ss)
    def Y(l):
        n=np.sqrt((2*l+1)/2*np.exp(gammaln(l-m+1)-gammaln(l+m+1)))
        v=n*lpmv(m,l,mu)
        old=n*lpmv(m,l-1,mu) if l>m else 0.
        return v,(l*mu*v-(l+m)*old)/(-ss)
    y,dy=Y(out_l)
    v,dv=Y(j)
    w,th,ph=np.zeros_like(mu),np.zeros_like(mu),np.zeros_like(mu)
    if kind=="U": th,ph=m*v/s,-dv
    if kind=="V": th,ph=-s*dv,m*v/ss
    if kind=="W": w=v
    P2=(3*mu**2-1)/2
    # For each radial coefficient: theta-phi, theta covector derivative and radial covector.
    A=np.zeros((7,3))
    for k, qr,qt,qp in ((0,w,0,0),(1,P2*w,0,0),(2,s*mu*th,s*mu*w,0),
                         (3,0,th,0),(4,0,P2*th,0),(5,0,0,ss*ph),(6,0,0,ss*P2*ph)):
        A[k]=(wt@(-dy*qp+m*y*qt/s), wt@(y*s*qt), -wt@((ss*dy-2*mu*y)*qr))
    return A


def mass(p,polys):
    x=p.x
    N=p.samples["e2nu"]
    val=np.array([polys[k](x*x) for k in KEYS])
    der=np.array([2*x*polys[k].deriv()(x*x)-2*p.samples["g"]*v for k,v in zip(KEYS,val)])
    labels=np.asarray(p.blocks)
    out=np.zeros_like(p.B)
    for l in p.ax:
        a=labels==f"theta_phi:{l}"
        b=labels==f"rtheta:{l}"
        for kind,j in p.fields:
            if kind=="h" or abs(l-j)>4: continue
            T,D,A=coefficients(l,kind,j,p.m).T
            v,dv,_=p.basis[kind,j]
            col=p.sl[kind,j]
            out[a,col]=(T@val)[:,None]*v/p.scales[a,None]
            out[b,col]=(N*(D@der+A@val/x))[:,None]*v/p.scales[b,None]+(N*(D@val))[:,None]*dv/p.scales[b,None]
    return out


def spherical_check(p):
    from numpy.polynomial import Polynomial
    # The spherical W coefficient in rtheta also has the H1 Einstein constraint.
    class Spherical:
        def __call__(self,z):
            return p.samples["e2l"]
        def deriv(self):
            return lambda z:(p.samples["gl"]-p.samples["g"])*p.samples["e2l"]/np.sqrt(z)
    polys={k:Polynomial([float(k in ("tt0","pp0"))]) for k in KEYS}
    polys["rr0"]=Spherical()
    out=mass(p,polys)
    ref=p.B.copy()
    labels=np.asarray(p.blocks)
    for l in p.ax:
        ref[:,p.sl["h",l]]=0.
        row=labels==f"rtheta:{l}"
        for j,ang in ((l-1,(l-1)*q_lm(l,p.m)),(l+1,-(l+2)*q_lm(l+1,p.m))):
            if j in p.pol:
                amp=ang*p.samples["e2nu"]*p.samples["e2l"]*16*np.pi*p.x*p.samples["H"]/(j*(j+1))
                ref[row,p.sl["W",j]]-=amp[:,None]*p.basis["W",j][0]/p.scales[row,None]
    err=float(abs(out-ref).max())
    if err>1.e-9: raise ValueError(("spherical susceptibility projection",err))
    return err


def main(output):
    ref=json.loads((ROOT/"artifacts/full_gr/G23_development/spin/sequence_response.json").read_text())
    cir=json.loads((Path(__file__).parent/"response.json").read_text())
    K=json.loads((ROOT/"specs/full_gr/rotating_mode_matrix.json").read_text())["model"]["K_km2"]
    rows=[]
    for input_model,m in zip(ref["models"],cir["models"]):
        star=solve_background(RestMassPolytrope(K),central_h=input_model["background"]["h"],rtol=2e-11,max_step_h=.003)
        rot=SlowRotationBackground.solve(star,rtol=3e-11,step=.02)
        x=np.linspace(.015,.998,85)
        vals=hartle(rot,x)
        poly={k:profile_fit(x,v,12) for k,v in vals.items()}
        xc=np.asarray(m["x"])
        f=m["fits"][0]
        terms=dict(total_dipole=(1,profile_fit(xc,f["normalized_circulation_dipole_slope"],8)),
                   octupole=(3,profile_fit(xc,f["normalized_circulation_octupole_slope"],8,True)))
        seeds=(.59017,.43319) if star.compactness<.16 else (.57911,.42265)
        runs=[]
        for L,n in ((10,12),(14,16),(18,18)):
            r=Response(rot,L,n)
            err=spherical_check(r.p)
            v=r.responses(terms,seeds,lambda p:mass(p,poly))
            v["spherical_mass_projection_error"]=err
            runs.append(v)
            print(star.compactness,L,[b["b_tangent"] for b in v["branches"]],flush=True)
        rows.append(dict(compactness=star.compactness,x=x.tolist(),profiles={k:v.tolist() for k,v in vals.items()},
                         profile_fit_linf=max(float(max(abs(poly[k](x*x)-v))) for k,v in vals.items()),runs=runs))
    output.write_text(json.dumps(dict(scope="uniform rotation normalized circulation plus fixed-enthalpy fluid velocity susceptibility only",
        models=rows),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    main(p.parse_args().output)
