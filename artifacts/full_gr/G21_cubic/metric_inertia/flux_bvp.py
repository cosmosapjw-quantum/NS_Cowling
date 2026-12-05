"""Differentiate the two radial Einstein flux equations at fixed leading currents."""
import argparse
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.chebyshev import chebval
from scipy.integrate import solve_bvp
from scipy.interpolate import CubicSpline
from scipy.linalg import lstsq

from interior import (HERE, ROOT, MetricFamily, RestMassPolytrope, SlowRotationBackground,
                      solve_background, vacuum)
from exterior_response import root


def tangent(p, ell, v, grid, material):
    u_coeff = v[p.sl["U",ell]]
    L = ell*(ell+1)
    surface = vacuum(ell,p.coeff.tov.compactness)
    robin = surface["R_h0prime_over_h0"]-2
    def background(t):
        S, N, B = material(t).T
        return S, t*t*N/(L-2), B
    def rhs(t,f):
        y,q,dy,dq=f
        S,a,B=background(t)
        u=chebval(2*t*t-1,u_coeff)
        g=(L-2)*B+4*t*S
        return np.array([(q-(ell-1)*y)/t,
                         ((t*S-ell-2)*q+g*y+4*t*S*u)/t,
                         (dq-a*q-(ell-1)*dy)/t,
                         ((t*S-ell-2)*dq+g*dy)/t])
    ar=background(np.array([1.]))[1][0]
    def boundaries(first,last):
        y,q,dy,dq=last
        return [first[1]-(ell-1)*first[0],first[3]-(ell-1)*first[2],
                q-robin*y,dq-robin*dy-(surface["Dz"]+ar*robin)*y]

    ref=p.profile(v,grid)["h",ell]/grid**(ell+1)
    guess=np.vstack((ref,(ell-1)*ref,np.zeros_like(grid),np.zeros_like(grid)))
    s=solve_bvp(rhs,boundaries,grid,guess,tol=3e-7,max_nodes=4000)
    if not s.success:
        raise ValueError(s.message)
    x=p.x
    y,q,dy,dq=s.sol(x)
    a=background(x)[1]
    h=y*x**(ell+1)
    hz=dy*x**(ell+1)
    dhz=2*hz/x+x**ell*(dq-a*q)
    old=p.basis["h",ell][0]@v[p.sl["h",ell]]
    return hz,dhz,float(np.linalg.norm(h-old)/max(1e-14,np.linalg.norm(old)))


def calculation(bg,L,n,centers):
    family=MetricFamily(SlowRotationBackground.solve(bg,rtol=3e-11,step=.02),L,n)
    p=family.p
    x=np.linspace(1e-7,1.,1001)
    states=[bg.state_at_radius(float(z*bg.radius_km)) if z<1 else bg.state_at_enthalpy(0.) for z in x]
    cols=np.array([((q.dPhi_dr+q.dLambda_dr)*bg.radius_km,np.exp(-2*q.Phi),np.exp(2*q.Lambda)) for q in states])
    mat=CubicSpline(x,cols)
    out=[]
    for center in centers:
        k=root(p,center)
        _,v,_=p.fit(k)
        forcing=np.zeros(len(p.blocks))
        profile_errors=[]
        for l in p.ax:
            hz,dhz,error=tangent(p,l,v,np.linspace(.00003,1.,151),mat)
            profile_errors.append(error)
            i=family.labels==f"theta_phi:{l}"
            forcing[i]=k*l*(l+1)*hz/p.scales[i]
            i=family.labels==f"rtheta:{l}"
            forcing[i]=p.m*k*p.samples["e2nu"]*(dhz-2*p.samples["g"]*hz)/p.scales[i]
        vfree=np.concatenate([v[p.sl[f]] for f in family.free])
        D=p.D0+k*p.D1
        J=np.column_stack((D@p.reduced_Z,p.D1@vfree))
        force=forcing[family.dynamic]
        ans,_,rank,_=lstsq(J,-force,cond=1e-13,lapack_driver="gelsy")
        if rank!=J.shape[1]:
            raise ValueError("linearized hybrid rank")
        out.append(dict(kappa=k,b_metric=float(ans[-1]*bg.compactness*(2-k)**2),
            static_metric_relative_by_ell=profile_errors,ell=p.ax,
            relative_linearized_residual=float(np.linalg.norm(J@ans+force)/np.linalg.norm(force))))
    return dict(lmax=L,degree=n,branches=out)


def main(output):
    model=json.loads((ROOT/"artifacts/full_gr/G23_development/spin/sequence_response.json").read_text())
    cfg=json.loads((ROOT/"specs/full_gr/rotating_mode_matrix.json").read_text())
    out=[]
    for m,seeds in zip(model["models"],([.59017,.43319],[.57911,.42265])):
        bg=solve_background(RestMassPolytrope(cfg["model"]["K_km2"]),central_h=m["background"]["h"],
                            rtol=2e-11,max_step_h=.003)
        rows=[calculation(bg,l,n,seeds) for l,n in ((10,12),(14,16))]
        out.append(dict(compactness=bg.compactness,rows=rows))
        print(out[-1],flush=True)
    output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("output",type=Path)
    main(a.parse_args().output)
