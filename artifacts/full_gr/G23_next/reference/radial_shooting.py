"""Independent direct-shooting comparison for rest-density BU0 and signed BU7/8."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from compose_modes.background import solve_background
from compose_modes.operators import C_KM
from compose_modes.rotating_modes import RestMassPolytrope

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]


def shoot(star, f, inner, outer, rtol):
    scale=(2*np.pi*star.radius_km/C_KM)**2
    lam=f*f*scale
    hc=star.central_h
    R=star.radius_km
    center=star.state_at_enthalpy(hc)
    Hc=center.epsilon+center.pressure
    qi=star.state_at_radius(R*inner)
    qs=star.state_at_enthalpy(outer*hc)
    hm=.45*hc
    x=qs.r_km/R
    g=R*qs.dPhi_dr
    grav=g*g+4*g/x-8*np.pi*qs.pressure*np.exp(2*qs.Lambda)*R*R
    v=grav+lam*np.exp(2*(qs.Lambda-qs.Phi))
    # H ~ const*(1-x), so traction at the outer cut is O((1-x)^2).
    ds=-(qs.epsilon+qs.pressure)/Hc*v*(1-x)/2
    count=0

    def rhs(h,y):
        nonlocal count
        count+=1
        q=star.state_at_enthalpy(float(h))
        x=q.r_km/R
        g=R*q.dPhi_dr
        ell=R*q.dLambda_dr
        H=(q.epsilon+q.pressure)/Hc
        chi=q.chi_eq
        grav=g*g+4*g/x-8*np.pi*q.pressure*np.exp(2*q.Lambda)*R*R
        u,d=y
        return -np.array([-d/(H*chi)-(2/x-g)*u,
                          -(ell+2*g)*d+H*(grav+lam*np.exp(2*(q.Lambda-q.Phi)))*u])/g

    def integrate(a,y):
        sol=solve_ivp(rhs,(a,hm),y,method="DOP853",rtol=rtol,atol=rtol*.01,
                      first_step=min(outer*hc,abs(a-hm)),max_step=hc*.0125)
        if not sol.success: raise ValueError(sol.message)
        return sol.y[:,-1]
    a=integrate(qi.h,[inner,-3*center.chi_eq])
    b=integrate(qs.h,[1.,ds])
    return (a[0]*b[1]-a[1]*b[0])/(np.linalg.norm(a)*np.linalg.norm(b)),count


def main(output):
    data=json.loads((HERE/"results.json").read_text())
    fine={x["q"]:x for x in data["rows"] if x["grid"]==401}
    spec=json.loads((ROOT/"specs/full_gr/axisymmetric_equilibrium_matrix.json").read_text())["model"]
    star=solve_background(RestMassPolytrope(100*spec["length_unit_km"]**2),central_h=spec["h_c"],rtol=3e-12,max_step_h=.002)
    f_ref=data["radial_anchor"]["runs"][-1]["frequency_Hz"]
    roots=[]
    for f in f_ref:
        rows=[]
        for inner,outer in [(0.002,1e-4),(0.001,2.5e-5),(.0005,6.25e-6)]:
            k=brentq(lambda hz:shoot(star,hz,inner,outer,2e-10)[0],f-10,f+10,xtol=1e-8)
            res,count=shoot(star,k,inner,outer,2e-10)
            rows.append(dict(center_r_frac=inner,surface_h_frac=outer,frequency_Hz=k,
                             signed_match_defect=res,comparison_ritz_delta_Hz=k-f,rhs_evals=count))
        roots.append(rows)
    # KK20 v2 Table VII frequencies carry signed counter label in its phase convention.
    # The sign changes opposite to ours; transform both branches before using the co-frame shift.
    kk={.65:[11.3,2188],.6:[-104,2199]} # BU7 300 ms stated 11.3; BU8 table value
    rows=[]
    for q,(counter,co) in kk.items():
        r=fine[q]
        spin=r["spin_Hz"]
        win=np.array([-counter,co])
        rows.append(dict(q=q,spin_Hz=spin,repo_m2_inertial_Hz=win.tolist(),
                         repo_m2_corotating_Hz=(win-2*spin).tolist(),
                         source_counter_Hz=counter, kinematic_CFS_candidate=bool(win[0]*(win[0]-2*spin)<0)))
    # Intermediate-value theorem supports a bracket if this is one continuous
    # branch. Secant is merely an estimate, sensitive to unknown curvature.
    qlo,qhi=.6,.65
    def secant(lo,hi,fl,fh):
        return lo-fl*(hi-lo)/(fh-fl)
    estimate=secant(qlo,qhi,kk[qlo][0],kk[qhi][0])
    # Published finest-grid and extrapolated BU8 values, KK20 Table VI / text.
    alternatives=[dict(BU8_counter_Hz=f,secant_axis_ratio=secant(qlo,qhi,f,kk[qhi][0]))
                  for f in (-104.4,-104.,-103.,-102.1)]
    d=dict(scope="rest-density BU0 radial shooting and same-family signed rapid reference; no new rotating full-GR poles",
           shooting=roots,kk20=dict(source="arXiv:2008.04127v2 Table VI–VII",rows=rows,
           conditional_zero_bracket_axis_ratio=[qlo,qhi],
           secant_axis_ratio=estimate,
           published_grid_sensitivity=alternatives))
    output.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    main(p.parse_args().output)
