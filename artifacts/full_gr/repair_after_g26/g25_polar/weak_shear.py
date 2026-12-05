"""Resolve finite-shear angular response near standing shear phases.

Run from the repository root with PYTHONPATH=python_frontend.
Searches use an interior shear transfer coefficient, with no elastic QNM target.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HIST=Path(__file__).resolve().parents[2]/"followup_20261202"/"g25"/"shell_window.py"
sys.path.insert(0,str(HIST.parent))
from shell_window import BackgroundEOS, FLUID, MaterialModel, ShellWindow, integrate, solve_background


def shear_pivot(model,k):
    om=k*model.match.scale
    w=model.inner.frequency(om)
    free=np.eye(6,dtype=complex)[:,4:5]
    return integrate(model.grids[1],model.matrices[1],w*w,free)[-1,5,0].real


def record_profile(model,seed,reference,reference_v,method):
    row,p,v,slip=model.profile(complex(seed),method)
    weight=1/np.linalg.norm(reference,axis=0)
    y=(p*weight).ravel()
    u=(reference*weight).ravel()
    alpha=np.vdot(y,u)/np.vdot(y,y)
    dv=alpha*v-reference_v
    row.update(joint_error=float(np.linalg.norm(alpha*y-u)/np.linalg.norm(u)),
               V_error=float(np.linalg.norm(dv)/np.linalg.norm(reference_v)),
               V_mean_error=float(abs(np.mean(dv))/np.sqrt(np.mean(abs(reference_v)**2))),
               slip=(np.abs(alpha*slip)/np.sqrt(np.mean(abs(reference_v)**2))).tolist())
    return row


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--n",required=True,type=int)
    parser.add_argument("--harmonic",required=True,type=int)
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--repeat",type=Path)
    args=parser.parse_args()
    b=solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
              completion="declared_analytic_to_zero"),central_h=.15,max_step_h=.01)
    def light(x):
        q=b.state_at_radius(float(x*b.radius_km))
        return math.exp(q.Lambda-q.Phi)
    phase=FLUID.real/b.compactness*quad(light,.8,.98)[0]
    def ratio(q): return (phase/(math.pi*q))**2
    fluid=ShellWindow(b,0,args.n)
    f0,p0,v0,_=fluid.profile(FLUID,"collocation")
    counter=[]
    j=args.harmonic
    def pivot(q):
        s=ratio(q)
        z=shear_pivot(ShellWindow(b,s,args.n),FLUID.real)
        counter.append(dict(cycles=q,ratio=s,pivot=float(z)))
        return z
    if args.repeat:
        roots=json.loads(args.repeat.read_text())
        tuned=roots["tuned_phase"]
    else:
        tuned=brentq(pivot,j-.45,j+.45,xtol=2e-10)
    out=dict(n=args.n,harmonic=j,optical_phase=phase,fluid=f0,tuned_phase=tuned,pivot_search=counter,
             historical_solver_sha256=hashlib.sha256(HIST.read_bytes()).hexdigest(),cases=[])
    for label,q in [("off",j+.5),("resonant",tuned)]:
        model=ShellWindow(b,ratio(q),args.n)
        # At the pivot zero the commonly used Schur complement cannot be formed.
        # The physical full matrix still exists. Search both roots in a local
        # disk using a centered quadratic determinant approximation for seeds.
        kf=complex(*f0["k"])
        spacing=kf.real/j
        h=.06*spacing
        values=[np.linalg.det(model.frames(kf+x*h,"collocation")[0]) for x in (-1,0,1)]
        low,center,high=values
        coef=[(low+high)/2-center,(high-low)/2,center]
        predictors=[kf+h*z for z in np.roots(coef)]
        seeds=sorted([z for z in predictors if abs(z-kf)<.25*spacing],key=lambda z:z.real)
        rows=[record_profile(model,z,p0,v0,"collocation") for z in seeds]
        radius=.15*spacing
        use_method="ray" if args.repeat else "collocation"
        disk=model.disk(kf,radius,use_method,samples=16)
        case=dict(label=label,phase_cycles=q,ratio=ratio(q),pivot=float(shear_pivot(model,FLUID.real)),
                kf=[kf.real,kf.imag],spacing=spacing,predictors=[[z.real,z.imag] for z in predictors],
                rows=rows,disk=disk)
        out["cases"].append(case)
        args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
        print(label,q,"count",disk["all"]["winding"], [(r["k"],r["V_error"],r["joint_error"]) for r in rows],flush=True)


if __name__=="__main__":
    main()
