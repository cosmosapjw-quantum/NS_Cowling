"""Hold out m=3 while testing the pressure-derivative discrepancy seen at m=2."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from compose_modes.background import solve_background
from compose_modes.rotating_modes import Pencil, RestMassPolytrope, SlowRotationBackground
from uniform_bridge import DropPressureDerivative, FrameDragging, grid


def make_background(c, index):
    if index == 0:
        return FrameDragging(c)
    eos = RestMassPolytrope(160.7001460058232)
    h = brentq(lambda h: solve_background(eos,central_h=h,rtol=5e-11,
                                          max_step_h=.005).compactness-c,
               .00002, .35, xtol=1e-13)
    star = solve_background(eos,central_h=h,rtol=1e-11,max_step_h=.002)
    return SlowRotationBackground.solve(star,rtol=2e-11,step=.02)


def branch_pair(bg, kind, lmax, n, seeds, width):
    p = kind(bg,3,lmax,n,grid(3*n,.5))
    other = kind(bg,3,lmax,n,grid(2*n+7,.37),project=False)
    result = []
    for seed in seeds:
        low, high = seed-width, seed+width
        k = minimize_scalar(lambda k:p.fit(k)[0],bounds=(low,high),
                            method="bounded",options={"xatol":2e-12}).x
        if min(k-low,high-k)<1e-5:
            raise RuntimeError("branch lost")
        rms,vec,rank = p.fit(k)
        fields = p.profile(vec,np.linspace(0,1,151))
        shape = np.concatenate([fields[f] for f in (("U",3),("U",5),("W",4),("V",4))])
        result.append((dict(kappa=k, rms=rms, rank=rank, offgrid=max(other.validate(k,vec).values())),shape))
    return result


def main():
    cs = [.002, .035, .070, .105, .14, .165]
    rows = []
    for index, k_newt in ((0,.3779), (1,.4126)):
        backgrounds = [make_background(c,index) for c in cs]
        for kind in (Pencil, DropPressureDerivative):
            history = []
            for i,(c,bg) in enumerate(zip(cs,backgrounds)):
                if i==0:
                    seeds = np.array([k_newt,.5])
                elif i==1:
                    seeds = history[-1]-.43*(c-cs[i-1])
                else:
                    seeds = history[-1]+(history[-1]-history[-2])*(c-cs[i-1])/(cs[i-1]-cs[i-2])
                pair = branch_pair(bg,kind,9,10,seeds,.009)
                vals = np.array([q["kappa"] for q,_ in pair])
                shapes = [s for _,s in pair]
                for j,(q,s) in enumerate(pair):
                    overlap = None if i==0 else float(last[j]@s/(np.linalg.norm(last[j])*np.linalg.norm(s)))
                    rows.append(dict(c=c, n_poly=index, row=kind.__name__, branch=("secondary","sectoral")[j],
                                     lmax=9, n_basis=10, overlap=overlap, **q))
                last = shapes
                history.append(vals)
            for lmax, n in ((13,14),(17,16)):
                pair = branch_pair(backgrounds[-1],kind,lmax,n,history[-1],.003)
                for j,(q,s) in enumerate(pair):
                    ref = ((.3057,.4278) if index==0 else (.3369,.4259))[j]
                    rows.append(dict(c=cs[-1],n_poly=index,row=kind.__name__,branch=("secondary","sectoral")[j],
                                     lmax=lmax,n_basis=n,reference=ref,relative_difference=(q["kappa"]-ref)/ref,**q))
            print(index,kind.__name__,[q["kappa"] for q,_ in pair],flush=True)
    Path(__file__).with_name("third_harmonic.json").write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
