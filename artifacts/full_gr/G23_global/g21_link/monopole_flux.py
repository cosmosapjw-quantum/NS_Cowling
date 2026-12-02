"""Fixed-enthalpy monopole baryon-flux block in the G21 slow-spin hybrid pencil."""
import argparse
import json
import math
from pathlib import Path
import numpy as np
from numpy.polynomial import Chebyshev
from numpy.polynomial.legendre import leggauss
from scipy.optimize import minimize_scalar
from scipy.linalg import lstsq

from compose_modes.background import solve_background
from compose_modes.background_adapters import EquilibriumAdapter, sha
from compose_modes.rotating_modes import RestMassPolytrope, Pencil
from compose_modes.slow_rotation import SlowRotationBackground, q_at, point_rhs

ROOT=Path(__file__).resolve().parents[4]
EQ=ROOT/"artifacts/full_gr/G21_cubic/equilibria"


def reference(star, rot, x):
    """Spherical states and exact Hartle O(alpha^2) shell-weight slope."""
    C=star.compactness
    y=[]
    for point in x:
        r=float(point)
        q=q_at(star,float(r))
        u,e,p,phi,g,de=q
        H=e+p
        f=rot.fields(float(r))
        raw=rot.raw(float(r))
        p0x=point_rhs(r,q,raw)[3]/rot.normalizer**2
        up=4*np.pi*r*r*e
        z=1-2*u/r
        lap=(up/r-u/r**2)/z
        num=u+4*np.pi*r**3*p
        den=r*(r-2*u)
        np_=up+12*np.pi*r*r*p-4*np.pi*r**3*H*g
        dp=2*r-2*u-2*r*up
        gp=np_/den-num*dp/den**2
        xi=f["xi0"]
        xip=p0x/g-f["p0"]*gp/g**2
        vel=r*r*np.exp(-2*phi)*f["w"]**2/3
        correction=lap*xi+f["m0"]/(r-2*u)+2*xi/r+xip+vel
        h=star.state_at_radius(float(r*star.radius_km)).h
        eulerian=f["p0"]/(-np.expm1(-h))+f["m0"]/(r-2*u)+vel
        density=math.expm1(h)/(2*star.eos.K)
        y.append((h,g,-np.log(z)/2,density,C*correction,C*eulerian))
    return np.array(y).T


def shell_weight(b,x,hs,g,la,R,nangles):
    mu,w=leggauss(nangles)
    mu=(mu+1)/2
    lo=np.zeros((len(x),len(mu)))
    hi=np.broadcast_to(b.surface(mu),lo.shape).copy()
    for _ in range(47):
        mid=(lo+hi)/2
        hm=b.enthalpy_at(mid/(b.re+mid),mu)[0]
        inside=hm>hs[:,None]
        lo,hi=np.where(inside,mid,lo),np.where(inside,hi,mid)
    r=(hi+lo)/2
    s=r/(b.re+r)
    rho,gamma,a,om=b.potentials(s,mu)
    rhop,gamp,_,omp=b.potentials(s,mu,ds=1)
    factor=b.re/(b.re+r)**2
    rhop*=factor
    gamp*=factor
    omp*=factor
    f=r*np.sqrt(1-mu**2)*np.exp(-rho)
    v=(b.Oc-om)*f
    vp=-omp*f+v*(1/r-rhop)
    hp=-(gamp+rhop)/2+v*vp/(1-v*v)
    if not np.all(hp<0.):
        raise ValueError("non-monotone enthalpy in shell map")
    drdx=-g[:,None]/hp
    vol=np.exp(2*a+(gamma-rho)/2)/np.sqrt(1-v*v)
    measure=vol*(r/R)**2*(drdx/R)
    angular_average=measure@(w/2)
    return angular_average/(x*x*np.exp(la))


def fit_profile(x, values, degree):
    p=Chebyshev.fit(x*x,values,degree,domain=[0.,1.])
    return p,float(max(abs(p(x*x)-values)))


class FluxPencil(Pencil):
    def __init__(self,rot,poly,eta,L,n,x,project=True):
        self.poly=poly
        self.eta=eta
        super().__init__(rot,2,L,n,x,project=project)
    def assemble(self):
        # Modify only H'/H+Phi'+Lambda' in the continuity equation.
        # No other equation in this implementation consumes Hprime.
        Hprime=self.samples["Hprime"]
        self.samples["Hprime"]=Hprime+self.samples["H"]*self.eta*2*self.x*self.poly.deriv()(self.x**2)
        result=super().assemble()
        self.samples["Hprime"]=Hprime
        return result


def roots(rot,poly,L,n,step,centers):
    count=3*n
    x=(1-np.cos(np.pi*(np.arange(count)+.5)/count))/2
    xo=(1-np.cos(np.pi*(np.arange(count+3)+.27)/(count+3)))/2
    base=FluxPencil(rot,poly,0.,L,n,x)
    plus=FluxPencil(rot,poly,step,L,n,x)
    minus=FluxPencil(rot,poly,-step,L,n,x)
    off=FluxPencil(rot,poly,step,L,n,xo,project=False)
    out=[]
    for center in centers:
        def root(p):
            o=minimize_scalar(lambda k:p.fit(k)[0],bounds=(center-.0015,center+.0015),
                           method="bounded",options={"xatol":2e-14})
            if not o.success or abs(o.x-center)>.00145:
                raise ValueError("root outside local bracket")
            return float(o.x)
        k=root(base)
        kp,km=root(plus),root(minus)
        _,v,_=base.fit(k)
        _,vp,_=plus.fit(kp)
        _,vm,_=minus.fit(km)
        z=np.concatenate([v[base.sl[f]] for f in base.fields if f[0] in ("U","W")])
        dmat=(plus.D0+k*plus.D1-minus.D0-k*minus.D1)/(2*step)
        op=(base.D0+k*base.D1)@base.reduced_Z
        fit,_,_,_=lstsq(np.column_stack((op,base.D1@z)),-dmat@z,cond=1e-13,lapack_driver="gelsy")
        overlap=lambda u:float((v@u)**2/((v@v)*(u@u)))
        out.append(dict(kappa0=k,b_fd=(kp-km)/(2*step),b_tangent=float(fit[-1]),step_eta=step,
                        offgrid_plus=max(off.validate(kp,vp).values()),
                        coeff_overlap_plus=overlap(vp),coeff_overlap_minus=overlap(vm)))
    return dict(lmax=L,radial=n,branches=out)


def main(packets,output):
    matrix=json.loads((ROOT/"specs/full_gr/rotating_mode_matrix.json").read_text())
    index=json.loads((EQ/"index.json").read_text())
    ref=json.loads((ROOT/"artifacts/full_gr/G23_development/spin/sequence_response.json").read_text())
    qx,qw=leggauss(60)
    qx=(qx+1)/2
    qw=qw/2
    x=np.linspace(.025,.995,60)
    runs=[]
    for row in ref["models"]:
        C=round(1000*row["background"]["compactness"])
        star=solve_background(RestMassPolytrope(matrix["model"]["K_km2"]),central_h=row["background"]["h"],
                              rtol=2e-11,max_step_h=.003)
        rot=SlowRotationBackground.solve(star,rtol=3e-11,step=.02)
        h,g,la,density,hartle,eulerian=reference(star,rot,x)
        hq,gq,laq,densq,hq_hartle,hq_euler=reference(star,rot,qx)
        wt=qw*densq*qx*qx*np.exp(laq)
        bmass=float(wt@hq_hartle/sum(wt))
        euler_mass=float(wt@hq_euler/sum(wt))
        first_law=star.compactness*row["background"]["independent_first_law_baryon_coefficient_km"]/row["background"]["baryon_mass_geom_km"]
        if max(abs(bmass-euler_mass),abs(bmass-first_law))>1e-9:
            raise ValueError("Hartle baryon-mass integral mismatch")
        centers=(.59017,.43319) if C==150 else (.57911,.42265)
        poly,err=fit_profile(x,hartle,10)
        data=dict(C=star.compactness,x=x.tolist(),hartle_weight_slope=hartle.tolist(),
                  hartle_profile_fit_error=err,hartle_baryon_mass_slope_relative=bmass,
                  hartle_eulerian_baryon_mass_slope_relative=euler_mass,
                  first_law_baryon_mass_slope_relative=first_law,
                  hartle_responses=[roots(rot,poly,L,n,step,centers)
                                    for L,n,step in ((10,12,.002),(14,16,.002),(14,16,.0007))],
                  fits=[])
        for N,limit,degree,nangles in ((401,.035,10,24),(401,.017,8,30),(201,.035,10,24)):
            group=[r for r in index if r["model"].startswith(f"C{C}_N{N}_") and .00075<r["eta"]<limit]
            eta=np.array([r["eta"] for r in group])
            logvals=[]
            masses=[]
            for r in group:
                path=packets/(r["model"]+".json")
                if sha(path)!=r["manifest"]:
                    raise ValueError("manifest identity mismatch")
                b=EquilibriumAdapter.load(path,interpolation="parity_even")
                R=star.radius_km/b.L
                values=shell_weight(b,x,h,g,la,R,nangles)
                qval=shell_weight(b,qx,hq,gq,laq,R,nangles)
                measured_MB=4*np.pi*star.radius_km**3*(wt@qval)/b.L
                masses.append(dict(model=r["model"],eta=r["eta"],Mb=b.manifest["globals"]["Mb"],
                                   integrated_Mb=float(measured_MB),
                                   relative_error=float(measured_MB/b.manifest["globals"]["Mb"]-1)))
                logvals.append(np.log(values))
            vals=np.array(logvals)
            scale=max(eta)
            coefficients=np.polynomial.polynomial.polyfit(eta/scale,vals,2)
            slope=coefficients[1]/scale
            pp,err=fit_profile(x,slope,degree)
            mass= np.array([r["Mb"] for r in masses])
            coef=np.polynomial.polynomial.polyfit(eta/scale,mass,2)
            integ=np.array([r["integrated_Mb"] for r in masses])
            icoef=np.polynomial.polynomial.polyfit(eta/scale,integ,2)
            if max(abs(r["relative_error"]) for r in masses)>4e-4:
                raise ValueError("RNS shell integration failed")
            data["fits"].append(dict(grid=N,eta_limit=limit,angular_nodes=nangles,degree=degree,
                profile_slope=slope.tolist(),fit_linf=err,static_log_weight_linf=float(max(abs(coefficients[0]))),
                hartle_rel_l2=float(np.linalg.norm(slope-hartle)/np.linalg.norm(hartle)),
                RNS_global_baryon_mass_slope_relative=float(coef[1]/(scale*coef[0])),
                RNS_integrated_shell_baryon_mass_slope_relative=float(icoef[1]/(scale*icoef[0])),
                masses=masses,frequency_response=roots(rot,pp,14,16,.0007,centers)))
        control=roots(rot,Chebyshev([2.0],domain=[0,1]),10,12,.002,centers)
        if max(abs(r["b_fd"]) for r in control["branches"])>1e-8:
            raise ValueError("constant baryon-weight multiplier moved mode")
        data["constant_weight_control"]=control
        runs.append(data)
        print(C,[(x["grid"],x["eta_limit"],x["hartle_rel_l2"]) for x in data["fits"]],flush=True)
    output.write_text(json.dumps(dict(scope="G21 axial-led m=2 fixed-enthalpy shell monopolar equilibrium baryon flux correction only",
                        branch_order=["sectoral","secondary"],models=runs),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    main(a.packets,a.output)
