"""Fixed-fixture weak leakage via a real-axis stellar dispersion relation."""
import argparse
from functools import lru_cache
import json
import math
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root_scalar

from compose_modes.background import BackgroundEOS, solve_background
from compose_modes.exterior import potential, series_state
from compose_modes.material import MaterialModel
from compose_modes.operators import C_KM
from compose_modes.polar import PolarOperator

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
sys.path.insert(0, str(ROOT))
from reference.fullgr.oracles import Counter, polar_matrix


def radiative_boundary(k, surface, *, waves=60., rtol=2e-10, order=14, mass=1.):
    """Y=(R/M) Z_*'/Z; propagate a real-axis Zerilli Jost solution.
    Radiative Im Y uses the conserved Wronskian evaluated at the far endpoint.
    """
    xfar=surface+waves/k
    A,B=series_state(k,xfar,2,"polar",order,mu=mass)[0]
    state=np.array([A,1j*k*A+B])  # no need for unit-modulus far phase
    flux_far=(state[0].conjugate()*state[1]).imag
    def rhs(x,y):
        f=1-2*mass/x
        return [y[1]/f,(potential(x,2,"polar",mu=mass)-k*k)*y[0]/f]
    sol=solve_ivp(rhs,(xfar,surface),state,method="DOP853",rtol=rtol,atol=rtol*.01)
    if not sol.success:raise ValueError(sol.message)
    z,p=sol.y[:,-1]
    real=(p/z).real*surface
    imag=flux_far/abs(z)**2*surface
    if imag<=0:raise ArithmeticError("outgoing flux sign")
    return complex(real,imag),dict(rhs=sol.nfev,far_flux=float(flux_far),surface_abs=float(abs(z)),
                                  direct_logderivative_imag=float(surface*(p/z).imag),x_far=xfar)


def det_pair(mat):
    """Linear split only the exterior row; finite-real-k interior is real."""
    if np.any(mat[:4].imag!=0):
        raise ArithmeticError("nonreal interior on real frequency")
    a=mat.real.copy()
    fr=np.linalg.det(a)
    a[-1]=mat[-1].imag
    g=np.linalg.det(a)
    with mp.workdps(45):
        gm=float(mp.det(mp.matrix(a.tolist())))
        fm=float(mp.det(mp.matrix(mat.real.tolist())))
    return float(fr),float(g),fm,gm


def width(star,k0,*,nodes=144,center=.0015,surface=1e-4,dr=3e-8,waves=60,rtol=2e-10,order=14,
          closure="frozen_composition",bracket_half=1e-7):
    count=Counter(250000)
    bvp=PolarOperator(star,closure,2)
    ratio=star.radius_km/star.mass_geom_km
    scale=C_KM/star.mass_geom_km
    @lru_cache(maxsize=64)
    def evaluate(k):
        y,aux=radiative_boundary(k,ratio,waves=waves,rtol=rtol,order=order)
        mat=polar_matrix(bvp,k,nodes,count,lambda _:np.array([1.,y]),center=center,surface=surface)
        f,g,fm,gm=det_pair(mat)
        return f,g,fm,gm,aux
    # Finite-window center of the previous locked candidate; no count implied.
    def f(k):return evaluate(float(k))[2]
    sol=root_scalar(f,bracket=(k0-bracket_half,k0+bracket_half),xtol=5e-17,rtol=1e-14,method="brentq")
    if not sol.converged:raise ValueError("standing-wave dispersion root")
    k=sol.root; row=evaluate(k)
    deriv=[]
    for h in (dr,dr/2):
        plus=evaluate(k+h);minus=evaluate(k-h)
        deriv.append([(plus[j]-minus[j])/(2*h) for j in range(4)])
    df,dg,dfm,dgm=[(4*d1-d0)/3 for d0,d1 in zip(*deriv)]
    gamma=-row[3]/dfm
    residual_k=abs(row[2]/dfm)
    # Linear complex Newton leak checks derivative of the loss channel.
    correction=-1j*row[3]/complex(dfm,dgm)
    # Retain an unexpected leading sign as a diagnostic rather than censor it.
    # Analytic continuation of a quartic interpolant to F+iG, on a
    # symmetric real stencil; normalization stays fixed over the stencil.
    t=np.array([-1.,-.5,0.,.5,1.])
    samples=np.array([[evaluate(k+float(x)*dr)[j] for x in t] for j in (2,3)])
    coeff=np.linalg.solve(np.vander(t,5,increasing=True),samples.T)
    polynomial=coeff[:,0]+1j*coeff[:,1]
    dz=complex(0.,gamma/dr)
    for _ in range(3):
        dz-=np.polynomial.polynomial.polyval(dz,polynomial)/np.polynomial.polynomial.polyval(
            dz,np.polynomial.polynomial.polyder(polynomial))
    full_k=k+dr*dz
    curvature=2*coeff[2,0]/dr**2
    width_slope=-dgm/dfm+row[3]*curvature/dfm**2
    aux=row[4]
    return dict(closure=closure,bracket_half=bracket_half,search_real_transfer_rad_s=abs(width_slope)*residual_k*scale,
                nodes=nodes,center=center,surface=surface,dr=dr,waves=waves,rtol=rtol,order=order,
                k=k,scale=scale,omega_real=k*scale,omega_imag=gamma*scale,
                dFdk=dfm,dGdk=dgm,G=row[3],residual_real_k=residual_k,
                derivative_refinement_rad_s=abs(gamma+row[3]/deriv[-1][2])*scale,
                matching_arithmetic_rad_s=abs(row[1]/df-row[3]/dfm)*scale,
                complex_linear_imag_shift_rad_s=abs(gamma-correction.imag)*scale,
                leakage_ratio=abs(gamma/k),quartic_root=[full_k.real,full_k.imag],
                quartic_vs_linear_imag_rad_s=abs(full_k.imag-gamma)*scale,
                far_flux=aux,frequency_calls=evaluate.cache_info().currsize,GL6_matrix_operator_calls=count.n)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--case",choices=["quick","grid","full"],default="quick")
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    old=json.loads((ROOT/"artifacts/full_gr/followup_20261202/g19_conditioning/low_g_budget.json").read_text())
    mat=BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),completion="declared_analytic_to_zero")
    base=solve_background(mat,central_h=.15,max_step_h=.01)
    fine=solve_background(mat,central_h=.15,max_step_h=.003,rtol=2e-12,atol=2e-14)
    k0=old["actual"]["base"]["k"][0]
    configs=[("base",base,{})]
    if args.case!="quick":
        configs.extend([("mesh96",base,dict(nodes=96)),("mesh192",base,dict(nodes=192))])
    if args.case=="full":
        configs.extend([("background",fine,{}),("center",base,dict(center=.00075)),
                        ("surface",base,dict(surface=5e-5)),("exterior",base,dict(waves=95,rtol=2e-12,order=20)),
                        ("joint",fine,dict(nodes=192,center=.00075,surface=5e-5,waves=95,rtol=2e-12,order=20))])
    out={}
    for name,b,kw in configs:
        row=width(b,k0,**kw)
        out[name]=row
        args.output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
        print(name,row["omega_real"],row["omega_imag"],row["frequency_calls"],flush=True)

if __name__=="__main__":
    main()
