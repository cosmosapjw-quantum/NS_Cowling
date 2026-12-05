"""Simultaneous continuity and normalized canonical momentum tangent in a common chart."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import lstsq
from scipy.optimize import minimize_scalar

from circulation import ROOT, Response, profile_fit, solve_background, RestMassPolytrope, SlowRotationBackground
from kinetic import hartle, mass
sys.path.insert(0,str(ROOT/"artifacts/full_gr/G23_transmission/g21_quad"))
from quadrupole_flux import FluxResponse, moments


def continuity(p,quad,mono):
    adjustment=FluxResponse.correction(p,quad).sum(axis=0)
    labels=np.asarray(p.blocks)
    rows=np.char.startswith(labels,"continuity:")
    for l in p.pol:
        mask=labels==f"continuity:{l}"
        weight=p.samples["H"]/max(p.samples["H"])
        factor=weight*2*p.x**2*mono.deriv()(p.x**2)/p.scales[mask]
        adjustment[(labels[rows]==f"continuity:{l}"),p.sl["W",l]]+=factor[:,None]*p.basis["W",l][0]
    return adjustment


def run(rot,L,n,terms,mu,geom,quad,seeds):
    flux=FluxResponse(rot,L,n)
    p,off=flux.p,flux.off
    A=Response.delta(p,terms[0],1)+Response.delta(p,terms[1],3)
    B=mass(p,geom)
    ao=Response.delta(off,terms[0],1)+Response.delta(off,terms[1],3)
    bo=mass(off,geom)
    D=continuity(p,quad,mu)
    do=continuity(off,quad,mu)
    off_rows=np.char.startswith(np.asarray(off.blocks),"continuity:")
    a,b=A[flux.dyn],B[flux.dyn]
    base=p.T
    def fit(k,d0,d1):
        M=d0+k*d1
        c=lstsq(M@p.reduced_Z,-M@p.reduced_fixed,cond=1e-13,lapack_driver="gelsy")[0]
        z=p.reduced_fixed+p.reduced_Z@c
        return np.linalg.norm(M@z)/np.sqrt(len(M)),z
    def solve(seed,eta,active=True):
        t=flux.projected(D,eta) if active and eta else base
        d0,d1=(flux.A+eta*a)@t,(flux.B+eta*b)@t
        r=minimize_scalar(lambda k:fit(k,d0,d1)[0],bounds=(seed-.0018,seed+.0018),method="bounded",options={"xatol":2e-14})
        if not r.success or abs(r.x-seed)>.00175: raise ValueError("joint branch bracket")
        err,z=fit(r.x,d0,d1)
        v=t@z
        chk=(off.A+eta*ao+r.x*(off.B+eta*bo))@v
        if active: chk[off_rows]+=eta*do@v
        return float(r.x),v,z,float(max(abs(chk)))
    branches=[]
    for seed in seeds:
        k,v,z,base_off=solve(seed,0.)
        jac=np.column_stack(((p.D0+k*p.D1)@p.reduced_Z,p.D1@z))
        # Differentiate (C_V^T C_V) V = -C_V^T C_free. The residual correction
        # retains the effect of overdetermined constraints at finite truncation.
        dvelocity=-flux.invV@(D@v)-flux.invV@flux.invV.T@(D[:,flux.v].T@(flux.constraint_residual@z))
        forcing=(flux.A+k*flux.B)[:,flux.v]@dvelocity
        truth=(a+k*b)@v
        tangent=lambda f:float(lstsq(jac,-f,cond=1e-13,lapack_driver="gelsy")[0][-1])
        steps=[]
        for eta in (.0015,.0005):
            kp,vp,_,op=solve(seed,eta)
            km,vm,_,om=solve(seed,-eta)
            kpc,*_=solve(seed,eta,False)
            kmc,*_=solve(seed,-eta,False)
            deriv=(kp-km)/(2*eta)
            isolated=(kpc-kmc)/(2*eta)
            steps.append(dict(eta=eta,kappa_plus=kp,kappa_minus=km,b_fd=deriv,
                pair_with_frozen_continuity_fd=isolated,continuity_difference_fd=deriv-isolated,
                offgrid_plus=op,offgrid_minus=om,overlap_plus=float((vp@v)**2/((vp@vp)*(v@v))),
                overlap_minus=float((vm@v)**2/((vm@vm)*(v@v)))))
        branches.append(dict(kappa0=k,offgrid_base=base_off,b_canonical=tangent(truth),
            b_flux=tangent(forcing),b_joint=tangent(truth+forcing),steps=steps))
    return dict(lmax=L,radial=n,branches=branches)


def main(output):
    path=Path(__file__).parent
    ref=json.loads((ROOT/"artifacts/full_gr/G23_development/spin/sequence_response.json").read_text())
    cir=json.loads((path/"response.json").read_text())
    fm=json.loads((ROOT/"artifacts/full_gr/G23_global/g21_link/results.json").read_text())
    fq=json.loads((ROOT/"artifacts/full_gr/G23_transmission/g21_quad/results.json").read_text())
    K=json.loads((ROOT/"specs/full_gr/rotating_mode_matrix.json").read_text())["model"]["K_km2"]
    out=[]
    for r,m,mon,quad in zip(ref["models"],cir["models"],fm["models"],fq["models"]):
        star=solve_background(RestMassPolytrope(K),central_h=r["background"]["h"],rtol=2e-11,max_step_h=.003)
        rot=SlowRotationBackground.solve(star,rtol=3e-11,step=.02)
        if max(abs(star.compactness-c) for c in (m["compactness"],mon["C"],quad["C"]))>1e-12:
            raise ValueError("compactness identity")
        x=np.linspace(.015,.998,85)
        geom={k:profile_fit(x,v,12) for k,v in hartle(rot,x).items()}
        f=m["fits"][0]
        xc=np.asarray(m["x"])
        terms=(profile_fit(xc,f["normalized_circulation_dipole_slope"],8),
               profile_fit(xc,f["normalized_circulation_octupole_slope"],8,True))
        mu=profile_fit(np.asarray(mon["x"]),np.asarray(mon["hartle_weight_slope"]),10)
        Q=moments(np.asarray(quad["x"]),np.asarray(quad["hartle_circumference_quadrupole"]),10)[0]
        seeds=(.59017,.43319) if star.compactness<.16 else (.57911,.42265)
        levels=[run(rot,L,n,terms,mu,geom,Q,seeds) for L,n in ((14,16),(18,18))]
        out.append(dict(compactness=star.compactness,runs=levels))
        print(star.compactness,[b["b_joint"] for b in levels[-1]["branches"]],flush=True)
    output.write_text(json.dumps(dict(scope="shared-chart projected circulation, fluid velocity susceptibility and baryon continuity only",
        branch_order=["sectoral","secondary"],models=out),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output",type=Path)
    main(ap.parse_args().output)
