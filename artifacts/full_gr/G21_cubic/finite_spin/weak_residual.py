"""Evaluate a finite-spin mode on independent quadrature and a richer test space."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import svd
from inertial_ritz import columns,points,calc

HERE=Path(__file__).resolve().parent


def check(path,d,q,flux):
    p0=points(path,q)
    k,c,ov=calc(p0,d,flux,return_mode=True)
    p=points(path,q+7)
    uc,zc,fc,dc=(a@c for a in columns(p,d,2,flux))
    R,Z,F,D=columns(p,d+1,2,flux)
    w,C,g,B,t,Om=(p[a] for a in ("weightD","C","g","B","t","Om"))
    hR,hz=p["gradell"]
    mc=B-t*t/C
    massnorm=np.sqrt(w@(g*(uc**2+zc**2)+mc*fc**2))
    kinetic=np.vstack((np.sqrt(w*g)[:,None]*R,np.sqrt(w*g)[:,None]*Z,np.sqrt(w*mc)[:,None]*F))
    u,s,vh=svd(kinetic,full_matrices=False)
    keep=s>s[0]*1e-10
    V=vh[keep].T/s[keep]
    # Sigma=-k*Omega in the dimensional weak Euler equation.
    sigma=-k*Om
    pressure=(dc+sigma*t*fc)/C
    cur=hR*uc+hz*zc
    residual=((D+sigma*t[:,None]*F).T@(w*pressure)
              -sigma*((hR[:,None]*R+hz[:,None]*Z).T@(w*fc)+F.T@(w*cur))
              -sigma**2*(R.T@(w*g*uc)+Z.T@(w*g*zc)+F.T@(w*B*fc)))
    # FULL B above, as the pressure factor already includes (sigma t)^2/C.
    # Positive acoustic-plus-kinetic trial norm on the same retained test space.
    # It weights compressional test functions by their sound-crossing scale.
    test_compression=(np.sqrt(w/C)[:,None]*D)@V/abs(sigma)
    _,sing,rotation=svd(np.vstack((np.eye(V.shape[1]),test_compression)),full_matrices=False)
    mass_dual=V.T@residual
    energy_dual=np.linalg.norm((rotation@mass_dual)/sing)
    energy_norm=np.sqrt(massnorm**2+np.sum(w/C*dc**2)/sigma**2)
    return dict(branch="sectoral",degree=d,quadrature=q,test_degree=d+1,test_quadrature=q+7,
                model=path.stem,kappa=float(k),overlap=ov,flux=flux,
                rich_weak_mass_dual_relative=float(np.linalg.norm(mass_dual)/(sigma**2*massnorm)),
                rich_weak_acoustic_kinetic_dual_relative=float(energy_dual/(sigma**2*energy_norm)))


def main(packets):
    rows=[]
    for cs in (150,165):
        for shape in ("994500","999600"):
            name=f"C{cs}_N401_q{shape}"
            for d in (2,4,6):
                rows.append(check(packets/(name+".json"),d,32+2*d,True))
            for d in (4,6,8):
                rows.append(check(packets/(name+".json"),d,64,False))
    (HERE/"weak_residual.json").write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
    for r in rows:
        print(r["model"],r["degree"],r["rich_weak_mass_dual_relative"])


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("packets",type=Path)
    main(p.parse_args().packets)
