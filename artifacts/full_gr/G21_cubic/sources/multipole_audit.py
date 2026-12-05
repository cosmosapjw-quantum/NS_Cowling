"""LFA Table IV independent multipole/energy test of the frozen density-law hypotheses."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import factorial2, hyp2f1

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT/"artifacts/full_gr/G23_development/g21_bridge"))
from third_harmonic import make_background
from uniform_bridge import DropPressureDerivative, grid
from compose_modes.rotating_modes import Pencil, sample_background

# LFA 0210102v1 Table II, Table IV. Seconds; these coefficients multiply
# [Omega^2/(pi G mean_density)]^(l+1). Distinct from a computed Im(omega).
TARGETS = {
    (0,2): [(0.5903,-2.03,-2.09e9),(0.3786,-1.33e4,-1.16e6)],
    (1,2): [(0.5796,-5.15,-8.51e8),(0.4206,-8.29e2,-7.47e6)],
    (0,3): [(0.4278,-2.82e1,-1.72e9),(0.3057,-7.20e4,-4.31e6)],
    (1,3): [(0.4259,-1.01e2,-1.04e9),(0.3369,-1.03e4,-3.36e7)],
}
def weight(ell, m, kappa, C):
    return ((3*C/4)**ell * ell*(ell+1)*(ell+2)*kappa*(kappa-m)**(2*ell+1)
            /(16*(ell-1)*factorial2(2*ell-1,exact=True)**2))

def evaluate(pencil, vec, kappa, nquad):
    x,w = np.polynomial.legendre.leggauss(nquad)
    x=(x+1)/2
    coeff = sample_background(pencil.coeff,x)
    C = pencil.coeff.tov.compactness
    f = pencil.profile(vec,x)
    I = np.zeros(len(x))
    for l in pencil.ax:
        u, h = f["U",l], f["h",l]
        I += l*(l+1)*u*(u+h)
    for l in pencil.pol:
        W,V=f["W",l],f["V",l]
        I += (coeff["e2l"]-4*x*coeff["gl"]/(l*(l+1)))*W**2+l*(l+1)*V**2
    energy_I = float(np.dot(w/2,np.exp(coeff["la"]-coeff["phi"])*coeff["H"]/(3*C/(4*np.pi))*I))
    surface = pencil.profile(vec,np.array([1.]))
    hhat = [float(surface["h",l][0]/hyp2f1(l-1,l+2,2*l+2,2*C)) for l in (pencil.m,pencil.m+2)]
    return energy_I,hhat

def run():
    rows=[]
    for (index,m), targets in TARGETS.items():
        bg=make_background(.165,index)
        R=11.55 if index else 11.17
        for lmax,n in [(m+8,12),(m+12,16)]:
            for model in ([Pencil,DropPressureDerivative] if index else [Pencil]):
                p=model(bg,m,lmax,n,grid(3*n,.5))
                off=model(bg,m,lmax,n,grid(2*n+7,.37),project=False)
                for (name,(ref,tlo,thi)) in zip(("sectoral","secondary"),targets):
                    bounds = (ref-.007,ref+.007)
                    opt = minimize_scalar(lambda s:p.fit(s)[0],bounds=bounds,
                                          method="bounded",options={"xatol":1e-12})
                    k = opt.x
                    if not opt.success or min(k-bounds[0],bounds[1]-k) < 1.e-5:
                        raise ValueError(f"Lost {name} branch at m={m}, n={index}")
                    err,vec,rank=p.fit(k)
                    I,h=evaluate(p,vec,k,80)
                    I_low,_=evaluate(p,vec,k,40)
                    if I <= 0 or not np.isclose(I_low, I, atol=0, rtol=1.e-10):
                        raise ValueError("Canonical-energy quadrature failed")
                    scales=np.array([weight(l,m,k,.165) for l in (m,m+2)],float)
                    published_scales=np.array([weight(l,m,ref,.165) for l in (m,m+2)],float)
                    times=R/299792.458 * I/(scales * np.square(h))
                    target_ratio=np.sqrt((tlo/thi)*published_scales[0]/published_scales[1])
                    ratio=abs(h[1]/h[0])
                    rows.append(dict(index=index,m=m,branch=name,model=model.__name__,lmax=lmax,
                            nbasis=n,kappa=k,printed_kappa=ref,I=I,I_40_minus_80=I_low-I,
                            hhat=h,tau_coefficients_s=times.tolist(),printed_tau_s=[tlo,thi],
                            abs_hhat_ratio=float(ratio),inferred_printed_abs_hhat_ratio=float(target_ratio),
                            relative_ratio_difference=float(ratio/target_ratio-1),
                            relative_tau_difference=(times/np.array([tlo,thi])-1).tolist(),
                            off_grid_max=max(off.validate(k,vec).values()),minimizer_residual=err))
    return dict(source="gr-qc/0210102v1 Table II/IV, exterior and growth-time formulas; raw source archive SHA256 4ebe88a67d650637f95f2abaddf3cf0cbd3f566743e4a4c886c7743b13384dc4",
                C=.165, phase="kappa=-omega_co/Omega", order="leading near-zone current radiation; no cubic frequency prediction",rows=rows)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    args.output.write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
