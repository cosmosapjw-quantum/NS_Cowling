"""Quadratic-in-frequency vacuum impedance and its induced hybrid-eigenvalue shift.

G=c=R=1 in exterior; spin parameter eta=(Omega R/c)^2/C. Run at repo root
with PYTHONPATH=python_frontend and OPENBLAS_NUM_THREADS=1.
"""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import lstsq
from scipy.optimize import brentq
from scipy.special import hyp2f1

from compose_modes.background import solve_background
from compose_modes.rotating_modes import Pencil, RestMassPolytrope, basis, exterior_log_derivative
from compose_modes.slow_rotation import SlowRotationBackground


BASE = Path(__file__).resolve().parent
ROOT = BASE.parents[3]
MATRIX = json.loads((ROOT / "specs/full_gr/rotating_mode_matrix.json").read_text())


def vacuum(ell, C):
    """Value and derivative w.r.t. z=(omega R/c)^2 at z=0."""
    l = ell
    F = 1-2*C
    a,b,c = l-1,l+3,2*l+2
    norm = hyp2f1(a,b,c,2*C)
    q = F*(-l-2*C*a*b/c*hyp2f1(a+1,b+1,c+1,2*C)/norm)

    def integral(y):
        return y**(2*l-2)*(hyp2f1(a,b,c,2*C*y)/norm)**2/(1-2*C*y)
    dq,error = quad(integral,0,1,epsabs=3e-15,epsrel=6e-14)
    D = (l*(l+1)-4*C+2*q)/(F+q)
    dD = ((2-D)*dq - 1/F)/(F+q)
    if abs(D-exterior_log_derivative(l,C))>1e-12:
        raise ValueError("static h0 convention")
    return dict(R_h0prime_over_h0=D, Dz=dD, impedance_Z=q,
                impedance_derivative=dq, quadrature_estimate=error)


def outgoing(ell,C,k,angle):
    # Independent finite-frequency outgoing master wave, propagated inward on
    # an analytic Schwarzschild ECS contour from x=1+35 exp(i angle)/|k|.
    direction=np.exp(1j*angle)
    length=35/abs(k)
    xx=1+length*direction
    def rhs(t,values):
        x=1+direction*np.expm1(t)
        f=1-2*C/x
        v=values[0]
        return [(v+ell*(ell+1)-6*C/x-(x*k)**2/f-v*v/f)*direction*np.exp(t)/x]
    sol=solve_ivp(rhs,(np.log1p(length),0),[1j*k*xx],method="DOP853",
        atol=1.5e-14,rtol=2.5e-14)
    if not sol.success:raise RuntimeError(sol.message)
    v=sol.y[0,-1]
    f=1-2*C
    return (ell*(ell+1)-4*C-k*k/f+2*v)/(f+v)


class BoundaryTiltPencil(Pencil):
    def __init__(self,coeff,L,n,x,slopes):
        self.response=slopes
        super().__init__(coeff,2,L,n,x)
    def assemble(self):
        A,B,blocks,scales=super().assemble()
        for l,shift in self.response.items():
            i=blocks.index(f"vacuum:{l}")
            # Normalization of the old homogeneous Robin row is immaterial to
            # the exact kernel used to impose this boundary condition.
            A[i,self.sl["h",l]]-=shift*basis(np.array([1.]),self.n,l,"h")[0][0]/scales[i]
        return A,B,blocks,scales


def root(pencil,center):
    K=pencil.D0@pencil.reduced_Z
    S=pencil.D1@pencil.reduced_Z
    a=pencil.D0@pencil.reduced_fixed
    b=pencil.D1@pencil.reduced_fixed
    def derivative(k):
        D=K+k*S
        c=a+k*b
        y,_,rank,_=lstsq(D,-c,cond=1e-13,lapack_driver="gelsy")
        if rank!=D.shape[1]:raise ValueError("hybrid norm loss")
        return (D@y+c)@(S@y+b)
    return brentq(derivative,center-.0006,center+.0006,xtol=2e-15)


def experiment(bg,L,n,validated,centers):
    C=bg.compactness
    coeff=SlowRotationBackground.solve(bg,rtol=3e-11,step=.02)
    x=(1-np.cos(np.pi*(np.arange(3*n)+.5)/(3*n)))/2
    branches={}
    p0=BoundaryTiltPencil(coeff,L,n,x,{})
    for label,guess in centers.items():
        k0=root(p0,guess)
        dz=C*(2-k0)**2
        factors={l:dz*validated[l]["Dz"] for l in p0.ax}
        def shifted(eta,ls):
            shift={l:eta*factors[l] for l in ls}
            return root(BoundaryTiltPencil(coeff,L,n,x,shift),k0)
        perturbations=[]
        for delta in (.04,.02,.01):
            minus=shifted(-delta,factors)
            plus=shifted(delta,factors)
            perturbations.append(dict(step=delta,minus=minus,plus=plus,
                      symmetric_slope=(plus-minus)/(2*delta)))
        full=perturbations[-1]["symmetric_slope"]
        individual={}
        if L==14:
            for l in p0.ax:
                individual[l]=(shifted(.02,[l])-shifted(-.02,[l]))/.04
        overlap_grid=np.linspace(.02,1,81)
        _,v0,_=p0.fit(k0)
        plus=BoundaryTiltPencil(coeff,L,n,x,{l:.01*q for l,q in factors.items()})
        _,vplus,_=plus.fit(perturbations[-1]["plus"])
        f0=p0.profile(v0,overlap_grid); fp=plus.profile(vplus,overlap_grid)
        u=np.concatenate([v for (name,l),v in f0.items() if name in ("U","V","W")])
        v=np.concatenate([z for (name,l),z in fp.items() if name in ("U","V","W")])
        angular_sum_error=abs(sum(individual.values())-full) if individual else None
        branches[label]=dict(kappa0=k0,steps=perturbations,individual_l=individual,
            dz_deta=dz, slope=full,angular_sum_error=angular_sum_error,
            fluid_cosine=float(u@v/(np.linalg.norm(u)*np.linalg.norm(v))))
    return dict(C=C, L=L, degree=n-1, branch=branches)


def main():
    eos=RestMassPolytrope(MATRIX["model"]["K_km2"])
    def background(h):
        return solve_background(eos,central_h=float(h),rtol=2e-11,max_step_h=.003)
    rows=[]
    for C,guesses in [(0.15,{"sectoral":.59017,"secondary":.43319}),(.165,{"sectoral":.57911,"secondary":.42265})]:
        h=brentq(lambda h:background(h).compactness-C,.18,.4,xtol=2e-12)
        bg=background(h)
        coefficients={l:vacuum(l,C) for l in range(2,15,2)}
        cross=[]
        for l in (2,4,6):
            D0=coefficients[l]["R_h0prime_over_h0"]
            for angle in (.7,1.05):
                v=[]
                for k in (.04,.02,.01):
                    q=outgoing(l,C,k,angle)
                    v.append(dict(k=k,D=[q.real,q.imag],secant=(q.real-D0)/k**2))
                rich=(4*v[-1]["secant"]-v[-2]["secant"])/3
                if abs(rich-coefficients[l]["Dz"])>1e-6:
                    raise ValueError(("independent outgoing derivative",l,C,rich,coefficients[l]))
                cross.append(dict(l=l,angle=angle,samples=v,richardson=rich,
                                  error=rich-coefficients[l]["Dz"]))
        fits=[experiment(bg,L,n,coefficients,guesses) for L,n in [(10,12),(12,14),(14,16)]]
        rows.append(dict(C=C, central_h=h, vacuum=coefficients,finite_frequency=cross,models=fits))
    flat=[dict(l=l,computed=vacuum(l,0.)["Dz"],analytic=(l-3)/((l-1)*(2*l-1))) for l in (2,3,4,6)]
    if max(abs(d["computed"]-d["analytic"]) for d in flat)>1e-14:raise ValueError(flat)
    # Independent primary-source comparison to Yu & Melatos at *one* rapid
    # BU6 spin, using the matching BU0 spherical model of the same sequence.
    # TOV in km. Native G=c=Msun=1 K=100, length 1.4766250385 km.
    lk=1.4766250385
    eos_bu=RestMassPolytrope(100*lk**2)
    bu=solve_background(eos_bu,central_h=float(np.log1p(2*100*.00128)),rtol=2e-11,max_step_h=.003)
    cs=SlowRotationBackground.solve(bu,rtol=3e-11,step=.02)
    xx=(1-np.cos(np.pi*(np.arange(48)+.5)/48))/2
    pc=BoundaryTiltPencil(cs,14,16,xx,{})
    guess=.59
    from scipy.optimize import minimize_scalar
    preliminary=minimize_scalar(lambda t:pc.fit(t)[0],bounds=(.57,.62),method="bounded",
                               options={"xatol":1e-12}).x
    kb=root(pc,preliminary)
    eta=(.02452*bu.radius_km/lk)**2/bu.compactness
    # Use published kappa rounded at the same precision as the small-amplitude fit.
    obs=[dict(intercept_Hz=f,kappa=2-f/792, apparent_secant=(2-f/792-kb)/eta)
         for f in (1012,1013,1014)]
    bu6=dict(source="arXiv:2610.29259v1, Table 1, Secs 3.1 and 4.1; BU6 only",
        pdf_sha256="34d5e6129d519f9e625ec80ab18b51ebea5be61346dde3fc7098573d07ebf871",
        native_K=100,central_rest_density=.00128,native_spin=.02452,associated_BU0_C=bu.compactness,
        spherical_radius_km=bu.radius_km,spherical_mass_geom_km=bu.mass_geom_km,
        spherical_kappa0=kb,eta=eta,alpha_fit_intercepts=obs,
        fspin_Hz_rounded=792, Fourier_resolution_Hz=35, distinct_spin_data_count=1)
    (BASE/"results.json").write_text(json.dumps(dict(rows=rows,flat=flat,BU6=bu6),indent=2,allow_nan=False)+"\n")
    for r in rows:
        print(r["C"],r["models"][-1]["branch"])
    print("BU6",bu6)


if __name__=="__main__":
    main()
