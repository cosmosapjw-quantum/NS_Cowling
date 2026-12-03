"""Project the diagonal J*omega boundary source through the spherical axial Cauchy map."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from mode_trace import (ROOT, extract, spin_y, root, solve_background, RestMassPolytrope,
                        SlowRotationBackground)
from exterior_response import BoundaryTiltPencil


def surface_map(C,ell,ds,trace):
    # g(1)=0, g'(1)=1 spans a unit slope change at fixed h(1).
    def rhs(x,y):
        f = 1-2*C/x
        return [y[1],((ell*(ell+1)-2)/f+2)*y[0]/x**2]
    right = solve_ivp(rhs,(1,1.02),(0,1),rtol=8e-14,atol=1e-16,dense_output=True)
    left = solve_ivp(rhs,(1,.98),(0,1),rtol=8e-14,atol=1e-16,dense_output=True)
    def independent_solution(x):
        return float((right.sol(x) if x>=1 else left.sol(x))[0])
    nodal = np.linspace(-.75,.86,5)
    angular = spin_y(ell,nodal)
    def projection(x,step,amp,radial):
        measured = np.array([extract(C,ell,x,mu,step,amp,radial) for mu in nodal]).real
        return angular@measured/(angular@angular)
    D0 = ds["D0"][ell-2]-4
    source = ds["D_aw"][ell-2]
    # Mode-independent unit transfer of the decaying companion, h_d(1)=1.
    pd = trace["unit_metric_transfer"][str(ell)][-1]["psi0"]
    rows = []
    for step in (.002,.001):
        amp=step*.005
        def cauchy(radial):
            psi=[projection(1+j*step,step,amp,radial) for j in (-2,-1,0,1,2)]
            return psi[2],(psi[0]-8*psi[1]+8*psi[3]-psi[4])/(12*step)
        pg,dg=cauchy(independent_solution)
        pd_check,dd=cauchy(None)
        sensitivity=dg-D0*pg
        residual=abs(dd/pd_check-D0)
        if residual>2e-5 or abs(pd_check/pd-1)>2e-6 or abs(sensitivity)<.01:
            raise ValueError(("singular or unresolved metric-curvature map",C,ell,residual,pd,pd_check,sensitivity))
        rows.append(dict(step=step,decaying_admittance_error=residual,psi_d=pd_check,
                         psi_g=pg,psi_gprime=dg,Robin_residual_per_unit_slope=sensitivity,
                         robin_tangent_per_aw=source*pd_check/sensitivity))
    return rows


def coefficient(bg,ellmax,n,centers,ds,transfer):
    coeff = SlowRotationBackground.solve(bg,rtol=3e-11,step=.02)
    x=(1-np.cos(np.pi*(np.arange(3*n)+.5)/(3*n)))/2
    def solve(shifts,center):
        return root(BoundaryTiltPencil(coeff,ellmax,n,x,shifts),center)
    out=[]
    for center in centers:
        k0=solve({},center)
        rate=ds["I_geom_over_R3"]*(2-k0)
        steps=[]
        for eta in (.01,.003):
            sides=[]
            for sign in (-1,1):
                tilts={}
                for ell in range(2,ellmax+1,2):
                    row=transfer[ell][-1]
                    delta=sign*eta*rate*ds["D_aw"][ell-2]
                    # Exact Möbius inverse for the change of curvature admittance.
                    tilts[ell]=delta*row["psi_d"]/(row["Robin_residual_per_unit_slope"]-delta*row["psi_g"])
                sides.append(solve(tilts,k0))
            steps.append(dict(eta=eta,kappa=sides,b=(sides[1]-sides[0])/(2*eta)))
        # Diagonal-source tangent must sum over individual even harmonics.
        eta=.003
        by_ell={}
        for ell in range(2,ellmax+1,2):
            slope=rate*transfer[ell][-1]["robin_tangent_per_aw"]
            plus=solve({ell:eta*slope},k0)
            minus=solve({ell:-eta*slope},k0)
            by_ell[ell]=(plus-minus)/(2*eta)
        sum_err=abs(sum(by_ell.values())-steps[-1]["b"])
        if sum_err>1e-8 or abs(steps[0]["b"]-steps[-1]["b"])>1e-8:
            raise ValueError(("boundary-source tangent mismatch",sum_err))
        out.append(dict(kappa0=k0,steps=steps,by_ell=by_ell,harmonic_sum_error=sum_err))
    return dict(L=ellmax,n=n,branches=out)


def main(output):
    here=Path(__file__).resolve().parent
    ds=json.loads((here/"results.json").read_text())
    trace=json.loads((here/"trace.json").read_text())
    seq=json.loads((ROOT/"artifacts/full_gr/G23_development/spin/sequence_response.json").read_text())
    cfg=json.loads((ROOT/"specs/full_gr/rotating_mode_matrix.json").read_text())
    rows=[]
    for d,t,s in zip(ds["models"],trace["models"],seq["models"]):
        C=d["compactness"]
        transform={l:surface_map(C,l,d,t) for l in range(2,15,2)}
        bg=solve_background(RestMassPolytrope(cfg["model"]["K_km2"]),
                            central_h=s["background"]["h"],rtol=2e-11,max_step_h=.003)
        centers=[r["kappa0"] for r in d["branches"]]
        runs=[coefficient(bg,L,n,centers,d,transform) for L,n in ((10,12),(14,16))]
        rows.append(dict(compactness=C,Cauchy_map=transform,runs=runs))
    output.write_text(json.dumps(dict(scope="diagonal mixed vacuum curvature row through a fixed Schwarzschild axial metric-to-Weyl map; remaining trace, multipole and interior derivatives excluded",models=rows),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    main(parser.parse_args().output)
