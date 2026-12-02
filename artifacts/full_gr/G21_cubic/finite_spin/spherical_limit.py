"""Independent O(Omega) Cowling reduction in spherical harmonics and areal radius."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar
from compose_modes.background import solve_background
from compose_modes.rotating_modes import Pencil, RestMassPolytrope, q_lm
from compose_modes.slow_rotation import SlowRotationBackground

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]


def pencil(rotation,n,L,x):
    p=Pencil(rotation,2,L,n,x)
    names=np.array(p.blocks)
    g=p.samples
    dyn=np.array([i.startswith(("theta_phi","rtheta")) for i in names])
    # Remove both axial h_l and the polar H1_l algebraic metric feedback.
    for l in p.ax:
        p.T[p.sl["h",l]]=0.
        rows=np.flatnonzero(names==f"rtheta:{l}")
        for j,factor in ((l-1,(l-1)*q_lm(l,2)),(l+1,-(l+2)*q_lm(l+1,2))):
            if j in p.pol:
                coeff=factor*g["e2nu"]*g["e2l"]*16*np.pi*x*g["H"]/(j*(j+1))
                p.B[rows,p.sl["W",j]]-=(coeff/p.scales[rows])[:,None]*p.basis["W",j][0]
    p.D0=p.A[dyn]@p.T
    p.D1=p.B[dyn]@p.T
    return p


def main():
    models=json.loads((ROOT/"artifacts/full_gr/G23_development/spin/sequence_response.json").read_text())["models"]
    matrix=json.loads((ROOT/"specs/full_gr/rotating_mode_matrix.json").read_text())
    K=matrix["model"]["K_km2"]
    res=[]
    for h,lo,hi in [(0.0003,.65,.68),(models[0]["background"]["h"],.536,.556),
                     (models[1]["background"]["h"],.512,.542)]:
        bg=solve_background(RestMassPolytrope(K),central_h=h,rtol=2e-11,max_step_h=.003)
        rotation=SlowRotationBackground.solve(bg,rtol=3e-11,step=.02)
        for L,n in [(8,11),(12,15),(16,17)]:
            x=(1-np.cos(np.pi*(np.arange(3*n)+.5)/(3*n)))/2
            p=pencil(rotation,n,L,x)
            q=minimize_scalar(lambda k:p.fit(k)[0],method="bounded",bounds=(lo,hi),
                              options={"xatol":1e-13}).x
            lo,hi = q-.001, q+.001
            err,v,rank=p.fit(q)
            y=(1-np.cos(np.pi*(np.arange(3*n+2)+.35)/(3*n+2)))/2
            alt=pencil(rotation,n,L,y)
            rows=np.array([t.startswith(("continuity","theta_phi","rtheta")) for t in alt.blocks])
            off=float(np.max(abs((alt.A[rows]+q*alt.B[rows])@v)))
            res.append(dict(C=bg.compactness,h=h,L=L,n=n,kappa=q,off_grid=off,fit=err,rank=rank))
            print(res[-1],flush=True)
    (HERE/"spherical_limit.json").write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
