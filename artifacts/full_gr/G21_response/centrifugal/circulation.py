"""Isobar pullback and vorticity-only tangent of normalized canonical circulation."""
import argparse
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from numpy.polynomial import Chebyshev, Legendre
from numpy.polynomial.legendre import leggauss
from scipy.linalg import lstsq
from scipy.optimize import minimize_scalar
from scipy.special import gammaln, lpmv

from compose_modes.background import solve_background
from compose_modes.background_adapters import EquilibriumAdapter, sha
from compose_modes.rotating_modes import Pencil, RestMassPolytrope
from compose_modes.slow_rotation import SlowRotationBackground


ROOT = Path(__file__).resolve().parents[4]
EQ = ROOT / "artifacts/full_gr/G21_cubic/equilibria"


@lru_cache(maxsize=64)
def angular(out_l, kind, j, m, ell):
    """Quadratures for d(i_X dP), P=x^2 E(x) (1-mu^2) P'_ell(mu)."""
    mu, wt = leggauss(40)
    s2 = 1 - mu*mu
    s = np.sqrt(s2)

    def harmonic(l):
        norm = np.sqrt((2*l+1)/2 * np.exp(gammaln(l-m+1)-gammaln(l+m+1)))
        y = norm*lpmv(m,l,mu)
        lower = 0. if l==m else norm*lpmv(m,l-1,mu)
        return y, (l*mu*y - (l+m)*lower)/(mu*mu-1)

    y, dy = harmonic(out_l)
    z, dz = harmonic(j)
    f = Legendre.basis(ell).deriv()
    c = s2*f(mu)
    ct = -s*(s2*f.deriv()(mu)-2*mu*f(mu))
    radial = wt@(dy*c*z) if kind=="W" else 0.
    theta, az = (np.zeros_like(mu),np.zeros_like(mu))
    if kind=="U":
        theta, az = m*z/s, -dz
    if kind=="V":
        theta, az = -s*dz, m*z/s2
    tangential = wt@(ct*(dy*theta-y*m*az/s))
    polar_der = wt@((s2*dy-2*mu*y)*c*az)
    radial_der = -wt@(y*s*ct*az)
    return radial, tangential, polar_der, radial_der


def form(p, ell, u, du):
    """P=x^2 exp(-2Phi) u(x) (1-mu^2)P'_ell(mu), as raw A rows."""
    x = p.x
    N = p.samples["e2nu"]
    E = N*u
    dE = N*(du - 2*p.samples["g"]*u)
    J = 2*E+x*dE
    labels = np.asarray(p.blocks)
    out = np.zeros_like(p.A)
    for l in p.ax:
        a = labels==f"theta_phi:{l}"
        b = labels==f"rtheta:{l}"
        for kind, j in p.fields:
            if kind=="h" or abs(l-j)>ell+1:
                continue
            radial, tangent, polar_der, radial_der = angular(l,kind,j,p.m,ell)
            val, deriv, _ = p.basis[kind,j]
            col = p.sl[kind,j]
            out[a,col] = ((J*radial+E*tangent)/N)[:,None]*val/p.scales[a,None]
            out[b,col] = (((J/x*polar_der+dE*radial_der)[:,None]*val)
                          + (E*radial_der)[:,None]*deriv)/p.scales[b,None]
    return out


def shell(bg,x,hs,phi,R0,angular_points):
    # Fit in the circumferential angle directly on nodes mapped from the isotropic angle.
    mu = np.r_[0., (leggauss(angular_points)[0]+1)/2]
    lo = np.zeros((len(x),len(mu)))
    hi = np.broadcast_to(bg.surface(mu),lo.shape).copy()
    for _ in range(46):
        mid = (lo+hi)/2
        inner = bg.enthalpy_at(mid/(mid+bg.re),mu)[0]>hs[:,None]
        lo,hi = np.where(inner,mid,lo), np.where(inner,hi,mid)
    r = (lo+hi)/2
    rho,gamma,alpha,omega = bg.potentials(r/(r+bg.re),mu)
    radius2 = np.exp(gamma-rho)*r*r*(1-mu*mu)
    label = np.sqrt(np.maximum(0.,1-radius2/radius2[:,:1]))
    if np.any(np.diff(label,axis=1)<=0):
        raise ValueError("non-monotone circumferential label")
    N = np.exp((gamma+rho)/2)
    w = 1-omega/bg.Oc
    ut = 1/np.sqrt(N*N-radius2*(bg.Oc*w)**2)
    first_integral_error = np.max(abs(np.log(ut)-(hs[:,None]-bg.Ce)))
    if first_integral_error > 2e-10:
        raise ValueError(("Bernoulli identity",first_integral_error))
    shape_factor = (np.exp(2*(hs-bg.Ce+phi))*radius2[:,0]/(R0*x)**2)
    drag = []
    for lab, values in zip(label,w):
        design = np.stack([Legendre.basis(l).deriv()(lab) for l in (1,3,5,7)],axis=1)
        drag.append(lstsq(design,values)[0])
    drag = np.array(drag)
    return np.column_stack((shape_factor,drag,shape_factor[:,None]*drag)),float(first_integral_error)


def profile_fit(x,y,degree,central_zero=False):
    if central_zero:
        # Fit x^2 times a smooth even profile without magnifying central noise.
        a = np.polynomial.chebyshev.chebvander(2*x*x-1,degree)
        c = lstsq(x[:,None]**2*a,y)[0]
        return Chebyshev(c,domain=[0.,1.])*Chebyshev([.5,.5],domain=[0.,1.])
    return Chebyshev.fit(x*x,y,degree,domain=[0.,1.])


class Response:
    def __init__(self,rot,L,n):
        self.p=Pencil(rot,2,L,n,(1-np.cos(np.pi*(np.arange(3*n)+.5)/(3*n)))/2)
        self.off=Pencil(rot,2,L,n,(1-np.cos(np.pi*(np.arange(3*n+3)+.27)/(3*n+3)))/2,project=False)
        p=self.p
        self.dyn=np.char.startswith(np.asarray(p.blocks),"theta_phi:")|np.char.startswith(np.asarray(p.blocks),"rtheta:")
        a=form(p,1,p.samples["w"],p.samples["wp"])
        self.project_error=float(np.max(abs(a[self.dyn]-p.A[self.dyn])))
        if self.project_error > 2e-9*max(abs(p.A[self.dyn]).max(),1):
            raise ValueError(("direct dipole projection",self.project_error))

    @staticmethod
    def delta(p,poly,l):
        return form(p,l,poly(p.x**2),2*p.x*poly.deriv()(p.x**2))

    def responses(self,terms,seeds,inertia=None):
        p=self.p
        reduced={name:self.delta(p,poly,l)[self.dyn]@p.T for name,(l,poly) in terms.items()}
        off=sum(self.delta(self.off,terms[name][1],terms[name][0]) for name in ("total_dipole","octupole"))
        delta=reduced["total_dipole"]+reduced["octupole"]

        extra=0. if inertia is None else inertia(p)[self.dyn]@p.T
        off_extra=0. if inertia is None else inertia(self.off)

        def root(seed,step):
            def fit(k):
                M = p.D0+step*delta+k*(p.D1+step*extra)
                c=lstsq(M@p.reduced_Z,-M@p.reduced_fixed,cond=1e-13,lapack_driver="gelsy")[0]
                z=p.reduced_fixed+p.reduced_Z@c
                return float(np.linalg.norm(M@z)/np.sqrt(len(M))),z
            r=minimize_scalar(lambda k:fit(k)[0],bounds=(seed-.0016,seed+.0016),method="bounded",options={"xatol":2e-14})
            if not r.success or abs(r.x-seed)>.00155:
                raise ValueError("branch outside bracket")
            return float(r.x),*fit(r.x)
        branches=[]
        for seed in seeds:
            k,err,z=root(seed,0.)
            jac=np.column_stack(((p.D0+k*p.D1)@p.reduced_Z,p.D1@z))
            slopes={name:float(lstsq(jac,-d@z,cond=1e-13,lapack_driver="gelsy")[0][-1]) for name,d in reduced.items()}
            if inertia is not None:
                slopes["fluid_inertia"]=float(lstsq(jac,-k*extra@z,cond=1e-13,lapack_driver="gelsy")[0][-1])
            steps=[]
            for step in (.0015,.0005):
                kp,ep,zp=root(seed,step)
                km,em,zm=root(seed,-step)
                vp,vm,v=p.T@zp,p.T@zm,p.T@z
                check=(self.off.A+kp*self.off.B+step*(off+kp*off_extra))@vp
                steps.append(dict(eta=step,b_fd=(kp-km)/(2*step),kappa_plus=kp,kappa_minus=km,
                    coeff_overlap_plus=float((v@vp)**2/((v@v)*(vp@vp))),
                    coeff_overlap_minus=float((v@vm)**2/((v@v)*(vm@vm))),offgrid_plus=float(max(abs(check)))))
            branches.append(dict(kappa0=k,fit=err,slopes=slopes,
                b_tangent=slopes["total_dipole"]+slopes["octupole"]+slopes.get("fluid_inertia",0.),steps=steps))
        return dict(lmax=p.lmax,radial=p.n,spherical_operator_max_error=self.project_error,branches=branches)


def main(packets,output):
    matrix=json.loads((ROOT/"specs/full_gr/rotating_mode_matrix.json").read_text())
    index=json.loads((EQ/"index.json").read_text())
    ref=json.loads((ROOT/"artifacts/full_gr/G23_development/spin/sequence_response.json").read_text())
    models=[]
    for row in ref["models"]:
        C=round(1000*row["background"]["compactness"])
        star=solve_background(RestMassPolytrope(matrix["model"]["K_km2"]),central_h=row["background"]["h"],
                              rtol=2e-11,max_step_h=.003)
        rot=SlowRotationBackground.solve(star,rtol=3e-11,step=.02)
        seeds=(.59017,.43319) if C==150 else (.57911,.42265)
        x=np.linspace(.04,.995,49)
        states=[star.state_at_radius(float(t*star.radius_km)) for t in x]
        hs=np.array([s.h for s in states])
        phi=np.array([s.Phi for s in states])
        fields=[rot.fields(float(t)) for t in x]
        w=np.array([f["w"] for f in fields])
        hc=rot.exterior_coefficients[2]
        geom=2*star.compactness*np.array([-hc+(f["xi0"]-.5*f["xi2"])/t-.5*f["k2"] for t,f in zip(x,fields)])
        solvers=[Response(rot,L,n) for L,n in ((10,12),(14,16),(18,18))]
        fits=[]
        for ns,limit,angles,degree in ((401,.035,23,8),(401,.017,29,8),(201,.035,23,8)):
            rows=[r for r in index if r["model"].startswith(f"C{C}_N{ns}_") and .00075<r["eta"]<limit]
            values=[]
            bern=[]
            for r in rows:
                path=packets/(r["model"]+".json")
                if sha(path)!=r["manifest"]:
                    raise ValueError("packet manifest differs")
                bg=EquilibriumAdapter.load(path,interpolation="parity_even")
                v,e=shell(bg,x,hs,phi,star.radius_km/bg.L,angles)
                values.append(v);bern.append(e)
            eta=np.array([r["eta"] for r in rows])
            co=np.polynomial.polynomial.polyfit(eta/max(eta),np.array(values).reshape(len(eta),-1),2)
            inc,sl=co.reshape(3,len(x),9)[:2]
            sl=sl/max(eta)
            geom_numerical=sl[:,0]
            geom_error=float(np.linalg.norm(geom_numerical-geom)/np.linalg.norm(geom))
            terms=dict(total_dipole=(1,profile_fit(x,sl[:,5],degree)),
                       octupole=(3,profile_fit(x,sl[:,6],degree,True)),
                       drag_dipole=(1,profile_fit(x,sl[:,1],degree)),
                       geometry_hartle=(1,profile_fit(x,w*geom,degree)))
            runs=[q.responses(terms,seeds) for q in (solvers if len(fits)==0 else [solvers[1]])]
            print(C,ns,limit,geom_error,[b["b_tangent"] for b in runs[-1]["branches"]],flush=True)
            fits.append(dict(grid=ns,eta_limit=limit,angles=angles,eta=eta.tolist(),
                manifests=[r["manifest"] for r in rows],geometric_factor_slope=geom_numerical.tolist(),
                normalized_circulation_dipole_slope=sl[:,5].tolist(),
                normalized_circulation_octupole_slope=sl[:,6].tolist(),
                bernoulli_linf=max(bern),hartle_geometry_rel_l2=geom_error,
                dipole_product_rule_linf=float(max(abs(sl[:,5]-sl[:,1]-w*sl[:,0]))),
                leading_w_intercept_linf=float(max(abs(inc[:,5]-w))),
                higher_l5_linf=float(max(abs(sl[:,7]))),runs=runs))
        models.append(dict(compactness=star.compactness,x=x.tolist(),hartle_geometry_slope=geom.tolist(),fits=fits))
    output.write_text(json.dumps(dict(scope="normalized equilibrium canonical circulation in both Lie-derivative vorticity rows only",
        branches=["sectoral","secondary"],models=models),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("packets",type=Path)
    ap.add_argument("output",type=Path)
    args=ap.parse_args()
    main(args.packets,args.output)
