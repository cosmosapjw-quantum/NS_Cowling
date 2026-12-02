"""Three locked spins; compare entire Cowling harmonic profiles to 2D fields."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import lpmv, gammaln
from compose_modes.background_adapters import EquilibriumAdapter
from spherical_limit import pencil, RestMassPolytrope, solve_background, SlowRotationBackground
from inertial_ritz import calc,points

HERE=Path(__file__).resolve().parent
M=2

def references(h):
    b=solve_background(RestMassPolytrope(160.7001460058232),central_h=h,rtol=2e-11,max_step_h=.003)
    rot=SlowRotationBackground.solve(b,rtol=3e-11,step=.02)
    table=[]
    # Lower-order/harmonic reference locates the mode before refinement.
    seed=(.416,.546) if h<.25 else (.404,.5313)
    for L,n in ((8,11),(12,15),(16,17)):
        x=(1-np.cos(np.pi*(np.arange(3*n)+.5)/(3*n)))/2
        p=pencil(rot,n,L,x)
        modes=[]
        for k0 in seed:
            k=minimize_scalar(lambda s:p.fit(s)[0],method="bounded",bounds=(k0-.0015,k0+.0015),options={"xatol":2e-13}).x
            err,v,_=p.fit(k)
            modes.append((k,v));table.append(dict(L=L,n=n,k=k,fit=err))
        seed=tuple(k for k,v in modes)
    return p, modes, table


def template(zerobg, pt, pencil_, v, sign):
    R,z=pt["R"],pt["z"]; r=np.hypot(R,z);mu=z/r; st=R/r
    # Transport along the fractional isotropic radius on each ray.
    nt=int(round(np.sqrt(len(R))))
    gr=r.reshape(nt,nt)
    roots=(np.polynomial.legendre.leggauss(nt)[0]+1)/2
    rbar=np.broadcast_to(roots[:,None],gr.shape).ravel()*zerobg.re
    s=rbar/(zerobg.re+rbar)
    rho,ga,_,_=zerobg.potentials(s,0*r,ds=0)
    drho,dga,_,_=zerobg.potentials(s,0*r,ds=1)
    B=np.exp((ga-rho)/2); ra=rbar*B
    Ra=zerobg.manifest["globals"]["Re"]
    xx=ra/Ra; dara=B*(1+rbar*(dga-drho)/2*(1-s)**2/zerobg.re)
    prof=pencil_.profile(v,xx)
    radial,ut,uap=np.zeros_like(r),np.zeros_like(r),np.zeros_like(r)
    for l in range(M,pencil_.lmax+1):
        norm=np.sqrt((2*l+1)/(4*np.pi)*np.exp(gammaln(l-M+1)-gammaln(l+M+1)))
        Y=norm*lpmv(M,l,mu)
        Yprev=norm*lpmv(M,l-1,mu) if l>M else 0.
        dY=(l*mu*Y-(l+M)*Yprev)/st
        if ("U",l) in prof:
            U=prof["U",l]
            ut+=sign*U*M*Y/st
            uap+=sign*U*dY
        else:
            V=prof["V",l]
            radial+=prof["W",l]*Y/xx/dara
            ut+=V*dY
            uap+=M*V*Y/st
    ut*=rbar/Ra/xx**2;uap*=rbar/Ra/xx**2
    return radial*st+ut*mu,radial*mu-ut*st,uap/R


def main(directory):
    targets=json.loads((HERE.parent/"equilibria/targets.json").read_text())
    result=[]
    for cs in (150,165):
        base=directory/"packets"/f"C{cs}_N401_q1000000.json"
        zero=EquilibriumAdapter.load(base,interpolation="parity_even")
        p,modes,leading=references(zero.hc)
        rows=[]
        for record in targets:
            if not record["model"].startswith(f"C{cs}_"): continue
            path=directory/"matched"/(record["model"]+".json")
            if hashlib.sha256(path.read_bytes()).hexdigest()!=record["manifest"]:
                raise ValueError("matched input mismatch")
            for rank,(kr,v) in enumerate(modes):
                for degree,q in [(3,32),(5,38),(6,44)]:
                    pt=points(path,q)
                    for sign in (-1,1):
                        basis=template(zero,pt,p,v,sign)
                        data=calc(pt,degree,True,template_fields=basis)
                        rows.append(dict(model=record["model"],eta=record["eta"],target=record["target"],degree=degree,
                                 family=("secondary","sectoral")[rank],leading_k=kr,axial_sign=sign,top=data["candidates"][:2]))
        result.append(dict(C=cs/1000,leading_harmonics=leading,rows=rows))
    (HERE/"matched_branches.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for model in result:
        for family in ("secondary","sectoral"):
            for s in (-1,1):
                r=[row for row in model["rows"] if row["degree"]==6 and row["family"]==family and row["axial_sign"]==s]
                vals=np.array([t["top"][0]["kappa"] for t in r])
                eta=np.array([t["eta"] for t in r])
                print(model["C"],family,s,vals, [t["top"][0]["overlap_sq"] for t in r],
                    "fit",np.polynomial.polynomial.polyfit(eta,vals,2),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("equilibria",type=Path)
    main(parser.parse_args().equilibria)
