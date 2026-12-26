"""G05 signed radial Sturm--Liouville problem on smooth G03 backgrounds.

Canonical asymptotic frequency omega [rad/s]; solve dimensionless
lambda = omega**2 R**2/c_km**2 without sqrt or sign clipping.
Two-sided Pruefer shooting and independent conforming Rayleigh--Ritz
finite elements use the same G03 equilibrium, not the same discretization.
"""
from dataclasses import dataclass, asdict
from functools import lru_cache
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.optimize import brentq
from .background import Background, BackgroundEOS, EOSPoint, FAC, sha
from .conventions import CANONICAL, C_SI, convert
from .material import digest

C_KM=C_SI/1000.

class RadialError(ValueError):
    pass

def need(ok,msg):
    if not ok:
        raise RadialError(msg)

class NativeRadialKernel:
    """Explicit real point ABI. No implicit fallback."""
    def __init__(self,path):
        import ctypes as ct
        from pathlib import Path
        file=Path(path).resolve()
        need(file.is_file(),"BLOCKED_ENV: native radial library")
        self.sha256=sha(file); self.ct=ct; self.lib=ct.CDLL(str(file))
        self.lib.gr_radial_rhs.argtypes=[ct.c_double]*10+[ct.POINTER(ct.c_double)]*2+[ct.POINTER(ct.c_int)]
        self.lib.gr_radial_rhs.restype=None
        self.lib.gr_radial_phase_rhs.argtypes=[ct.c_double]*5+[ct.POINTER(ct.c_double),ct.POINTER(ct.c_int)]
        self.lib.gr_radial_phase_rhs.restype=None
    def rhs(self,*args):
        ct=self.ct; a=ct.c_double(); b=ct.c_double(); s=ct.c_int()
        self.lib.gr_radial_rhs(*args,ct.byref(a),ct.byref(b),ct.byref(s))
        need(s.value==0,"NUMERICAL_UNRESOLVED: native radial RHS")
        return a.value,b.value
    def phase_rhs(self,p,q,w,lam,theta):
        ct=self.ct; a=ct.c_double(); s=ct.c_int()
        self.lib.gr_radial_phase_rhs(p,q,w,lam,theta,ct.byref(a),ct.byref(s))
        need(s.value==0,"NUMERICAL_UNRESOLVED: native phase RHS")
        return a.value

class KRPolytrope(BackgroundEOS):
    """KR Eq.1: P=K epsilon**(1+1/n), NOT rest-density polytrope.
    Fixed cold baryon normalization mu_surface=939 MeV only; TOV unaffected.
    Restrict to causal chi<=1; do not extrapolate acausal source rows.
    """
    def __init__(self,K,index):
        need(math.isfinite(K) and K>0 and math.isfinite(index) and index>0,
             "invalid polytrope")
        self.K=float(K); self.index=float(index)
        self.kind="kr_energy_polytrope"; self.model=None; self.complete=True
        self.completion="analytic_to_vacuum"; self.css=None
        self.transitions=(); self.bands=(); self.breaks=(); self.h_min=0.
        self.h_max=(index+1)*math.log1p(index/(index+1))
        self.identity=digest(dict(kind=self.kind,K=self.K,index=self.index,
            mu_surface_MeV=939.,source=sha(__file__),convention=CANONICAL.fingerprint()))
    def central_h_from_density(self,rho_1e15_g_cm3):
        rho=convert(float(rho_1e15_g_cm3)*1e15,"mass_equivalent_density","g/cm^3","geom_km^-2")
        need(rho>0,"positive mass-equivalent density required")
        return (self.index+1)*math.log1p(self.K*rho**(1/self.index))
    def point(self,h,phase=None):
        need(phase in (None,0) and 0<=h<=self.h_max,"outside causal KR polytrope")
        n=self.index; t=math.expm1(h/(n+1)); e=(t/self.K)**n
        p=e*t; mu=939.*math.exp(h); nb=(e+p)/(FAC*mu); chi=(1+1/n)*t
        if h==0:
            de=(1/(2*self.K) if n==1 else 0. if n>1 else None)
            dn=None if de is None else de/(FAC*mu)
            return EOSPoint(0.,0.,0.,mu,0.,None,de,dn,"VANISHING_DENSITY_LIMIT")
        return EOSPoint(p,e,nb,mu,chi,None,(e+p)/chi,nb/chi,"MATERIAL")
    def manifest(self):
        return dict(kind=self.kind,identity=self.identity,K=self.K,index=self.index,
                    density="total_energy_density/c^2",mu_surface_MeV=939.,
                    source="arXiv:gr-qc/0011093v1 Eq.1",h_max=self.h_max)

@dataclass(frozen=True)
class RadialMode:
    omega2:float
    node_count:int
    stability:str
    frequency_khz:float|None
    growth_rate:float|None
    omega2_uncertainty:float
    residuals:dict
    background_identity:str
    closure:str
    def as_dict(self): return asdict(self)

class RadialProblem:
    def __init__(self,background,closure,interfaces=(),native_kernel=None):
        need(native_kernel is None or isinstance(native_kernel,NativeRadialKernel),"invalid native kernel")
        self.native_kernel=native_kernel
        need(isinstance(background,Background),"G03 background required")
        need(background.vacuum_matched,"SURFACE_MODEL_INCOMPLETE")
        need(not interfaces and not background.crossings,"INTERFACE_UNSUPPORTED_G09")
        need(closure in ("equilibrated","frozen"),"explicit closure required")
        self.background=background; self.closure=closure
        self.R=background.radius_km; self.scale=(C_KM/self.R)**2
        c=background.state_at_enthalpy(background.central_h)
        self.Hc=c.epsilon+c.pressure
        self.chic=self.chi(c)
        s=background.state_at_enthalpy(0.)
        need(s.epsilon==0 and s.pressure==0,"only vanishing-density surface supported")
        if isinstance(background.eos,KRPolytrope):
            self.surface_index=background.eos.index
        elif background.eos.kind=="analytic" and background.eos.complete:
            self.surface_index=1.
        else:
            raise RadialError("SURFACE_ASYMPTOTIC_UNSUPPORTED")
        self.g_surface=s.dPhi_dr
        self.p0=self.chic*math.exp(3*c.Phi)
        self.evaluations=0
    def chi(self,q):
        val=q.chi_eq if self.closure=="equilibrated" else q.chi_frozen
        need(val is not None and 0<val<=1,"INPUT_UNDERSPECIFIED: positive causal chi_1")
        return val
    def coeff(self,q):
        x=q.r_km/self.R; H=q.epsilon+q.pressure
        need(0<x<1 and H>0,"bulk point required")
        f=math.exp(-2*q.Lambda); g=q.dPhi_dr
        h=H/self.Hc/x**2
        p=h*self.chi(q)*math.exp(q.Lambda+3*q.Phi)
        Q=h*math.exp(q.Lambda+3*q.Phi)*self.R**2*(g*g+4*g/q.r_km-8*math.pi*q.pressure/f)
        W=h*math.exp(3*q.Lambda+q.Phi)
        need(p>0 and W>0 and all(math.isfinite(v) for v in (p,Q,W)),"nonpositive SL form")
        return p,Q,W
    def displacement_rhs(self,q,lam,y,*,backend=None):
        """Dimensionless u=xi/R, d=Delta P/Hc, derivatives wrt x=r/R."""
        x=q.r_km/self.R; g=self.R*q.dPhi_dr; l=self.R*q.dLambda_dr
        h=(q.epsilon+q.pressure)/self.Hc; chi=self.chi(q)
        metric=math.exp(2*(q.Lambda-q.Phi))
        grav=g*g+4*g/x-8*math.pi*q.pressure*math.exp(2*q.Lambda)*self.R**2
        u,d=map(float,y)
        if backend is None: backend="native" if self.native_kernel else "python"
        if backend=="native":
            need(self.native_kernel is not None,"BLOCKED_ENV: native radial kernel")
            return self.native_kernel.rhs(x,g,l,h,chi,metric,grav,lam,u,d)
        need(backend=="python","invalid radial backend")
        return -d/(h*chi)-(2/x-g)*u, -(l+2*g)*d+h*(grav+lam*metric)*u
    def direct_shoot(self,lam,*,center_fraction=1e-3,surface_fraction=1e-5,
                     rtol=1e-10,budget=200000):
        """Independent displacement/pressure shooting and actual zero events."""
        b=self.background; hc=b.central_h
        qi=b.state_at_radius(self.R*center_fraction); hs=hc*surface_fraction
        qs=b.state_at_enthalpy(hs); hm=hc*.45
        x=qs.r_km/self.R; g=self.R*qs.dPhi_dr
        grav=g*g+4*g/x-8*math.pi*qs.pressure*math.exp(2*qs.Lambda)*self.R**2
        v=grav+lam*math.exp(2*(qs.Lambda-qs.Phi))
        d=-(qs.epsilon+qs.pressure)/self.Hc*v*(1-x)/(self.surface_index+1)
        def rhs(h,y):
            self.evaluations+=1
            need(self.evaluations<=budget,"RESOURCE_LIMIT: direct shooting")
            q=b.state_at_enthalpy(float(h))
            return -np.asarray(self.displacement_rhs(q,lam,y))/(self.R*q.dPhi_dr)
        def zero(h,y): return y[0]
        def integrate(a,y):
            sol=solve_ivp(rhs,(a,hm),y,method="DOP853",rtol=rtol,atol=rtol*.01,
                          events=zero,max_step=hc*.0125)
            need(sol.success and sol.t[-1]==hm,"NUMERICAL_UNRESOLVED: direct IVP")
            return sol.y[:,-1],sol.t_events[0]
        a,za=integrate(qi.h,(center_fraction,-3*self.chic))
        c,zc=integrate(hs,(1.,d))
        denom=np.linalg.norm(a)*np.linalg.norm(c)
        need(denom>0,"zero matching vector")
        return dict(match_relative=float(abs(a[0]*c[1]-a[1]*c[0])/denom),
                    node_count=len(za)+len(zc),
                    inner_node_h=za.tolist(),outer_node_h=zc.tolist(),
                    native_sha256=self.native_kernel.sha256 if self.native_kernel else None)

    def phase(self,lam,*,center_fraction=1e-3,surface_fraction=1e-5,
              rtol=2e-8,budget=200000,wrong_surface=False):
        """Continuous unwrapped phase atan2(zeta, flux), matched in h.
        No division by zeta or sign crossing filter. Only bounded interval.
        """
        b=self.background; hc=b.central_h
        qi=b.state_at_radius(self.R*center_fraction); hi=qi.h
        hs=hc*surface_fraction; qs=b.state_at_enthalpy(hs); hm=hc*.45
        need(0<hs<hm<hi<hc,"invalid matching cuts")
        p,Q,W=self.coeff(qs)
        # regular outer flux = integral_x^1 (Q+lambda W) zeta dx.
        # H~(1-x)^n, hence leading flux/ zeta=(Q+lambda W)*delta/(n+1).
        flux=(Q+lam*W)*(1-qs.r_km/self.R)/(self.surface_index+1)
        outer=math.atan2(1.,flux) if not wrong_surface else 0.
        inner=math.atan2(center_fraction**3,3*self.p0)
        def rhs(h,y):
            need(self.evaluations<budget,"RESOURCE_LIMIT: phase evaluation budget")
            self.evaluations+=1
            q=b.state_at_enthalpy(float(h));p,Q,W=self.coeff(q)
            t=float(y[0])
            v=(self.native_kernel.phase_rhs(p,Q,W,lam,t) if self.native_kernel else
               math.cos(t)**2/p+(Q+lam*W)*math.sin(t)**2)
            return [-v/(self.R*q.dPhi_dr)]
        def integrate(a,z):
            # At the regular surface the initial phase derivative can be
            # almost zero. Older SciPy initial-step probes may then leave
            # the star before DOP853 applies max_step.
            first = min(hc*.025, abs(hm-a)) if a==hs else None
            sol=solve_ivp(rhs,(a,hm),[z],rtol=rtol,atol=rtol*.01,method="DOP853",
                          first_step=first,max_step=hc*.025)
            need(sol.success and sol.t[-1]==hm,"NUMERICAL_UNRESOLVED: phase IVP")
            return float(sol.y[0,-1])
        return integrate(hi,inner)-integrate(hs,outer)
    def assemble(self,mesh,n_max):
        """Independent conforming P1 basis for y=zeta/x^3 (no endpoint cut).
        Four-point Gauss integration; natural zero-flux surface. Consistent mass.
        """
        need(type(mesh) is int and max(12,n_max+3)<=mesh<=1024,"mesh bounds")
        K=np.zeros((mesh+1,mesh+1)); M=np.zeros_like(K)
        points,weights=np.polynomial.legendre.leggauss(4)
        dx=1./mesh
        for i in range(mesh):
            ke=np.zeros((2,2)); me=np.zeros((2,2))
            for t,w in zip(points,weights):
                a=(1+t)*.5; x=(i+a)*dx
                p,Q,W=self.coeff(self.background.state_at_radius(float(x*self.R)))
                basis=np.array([1-a,a]); deriv=np.array([-1.,1.])/dx
                z=x**3*basis; dz=3*x*x*basis+x**3*deriv
                ke+=(p*np.outer(dz,dz)-Q*np.outer(z,z))*w*dx*.5
                me+=W*np.outer(z,z)*w*dx*.5
            K[i:i+2,i:i+2]+=ke; M[i:i+2,i:i+2]+=me
        need(np.all(np.isfinite(K)) and np.all(np.isfinite(M)),"matrix nonfinite")
        return K,M
    def matrix(self,mesh,n_max):
        K,M=self.assemble(mesh,n_max)
        vals,vecs=eigh(K,M,subset_by_index=[0,n_max],driver="gvx")
        nodes=[]; residuals=[]
        for lam,v in zip(vals,vecs.T):
            keep=v[np.abs(v)>np.max(np.abs(v))*1e-8]
            nodes.append(int(np.count_nonzero(keep[:-1]*keep[1:]<0)))
            kv=K@v; mv=M@v
            residuals.append(float(np.linalg.norm(kv-lam*mv)/(np.linalg.norm(kv)+abs(lam)*np.linalg.norm(mv)+1e-300)))
        return vals,nodes,residuals
    def solve_radial(self,omega2_interval,n_max,**kw):
        return solve_radial(self,omega2_interval,n_max,**kw)

def solve_radial(problem,omega2_interval,n_max,*,mesh=128,center_fraction=1e-3,
                 surface_fraction=1e-5,rtol=2e-8,root_tol=1e-8,
                 budget=200000,neutral_lambda_tol=1e-6,n_min=0,frequency_budget=None):
    """Return n_min..n_max inside the requested signed SI interval.

    Ordering stays absolute across windows. The matrix still covers 0..n_max,
    while only the requested phase targets consume the shooting budget.
    Matrix comparison is an empirical error indicator, not a certified bound.
    """
    need(isinstance(problem,RadialProblem),"typed radial problem required")
    need(type(n_max) is int and 0<=n_max<=20,"finite overtone range")
    need(type(n_min) is int and 0<=n_min<=n_max,"ordered overtone window")
    need(frequency_budget is None or (type(frequency_budget) is int and frequency_budget>0),
         "invalid radial frequency budget")
    lo,hi=map(float,omega2_interval)
    need(math.isfinite(lo) and math.isfinite(hi) and lo<hi,"signed finite interval")
    need(0<center_fraction<.03 and 0<surface_fraction<.01 and
         1e-12<=rtol<=1e-4 and 1e-12<=root_tol<=1e-4 and
         type(budget) is int and 0<budget<=200000 and neutral_lambda_tol>=0,"invalid tolerances")
    scale=problem.scale; lo/=scale; hi/=scale
    # Lower and upper endpoints verify each ordered branch is actually contained.
    vals,nodes,matres=problem.matrix(mesh,n_max)
    shots=0
    @lru_cache(maxsize=256)
    def ph(lam):
        nonlocal shots
        need(frequency_budget is None or shots<frequency_budget,"RESOURCE_LIMIT: radial frequency budget")
        shots+=1
        return problem.phase(lam,center_fraction=center_fraction,surface_fraction=surface_fraction,
                             rtol=rtol,budget=budget)
    # Use per-mode disjoint brackets from matrix neighbors when available,
    # falling back to the complete requested interval, not filtering roots.
    out=[]
    for n in range(n_min,n_max+1):
        target=n*math.pi
        left=lo if n==0 else max(lo,float((vals[n-1]+vals[n])/2))
        right=hi if n==n_max else min(hi,float((vals[n]+vals[n+1])/2))
        center=float(vals[n]); width=max(.008,.02*abs(center))
        a=max(left,center-width); b=min(right,center+width)
        if a>=b or not ph(a)<=target<=ph(b):
            a,b=lo,hi
        need(ph(a)<=target<=ph(b),"ROOT_OUTSIDE_INTERVAL: signed branch "+str(n))
        lam=brentq(lambda v:ph(v)-target,a,b,xtol=root_tol,rtol=1e-12)
        mismatch=abs(ph(lam)-target); err=max(abs(lam-float(vals[n])),neutral_lambda_tol,root_tol)
        need(nodes[n]==n,"NUMERICAL_UNRESOLVED: independent matrix node count")
        status="NEUTRAL_UNRESOLVED" if abs(lam)<=err else "STABLE" if lam>0 else "UNSTABLE"
        omega2=lam*scale
        out.append(RadialMode(omega2,n,status,math.sqrt(omega2)/(2*math.pi*1000) if status=="STABLE" else None,
            math.sqrt(-omega2) if status=="UNSTABLE" else None,err*scale,
            dict(lambda_dimensionless=lam,matrix_lambda=float(vals[n]),matrix_relative_residual=matres[n],
                 matrix_nodes=nodes[n],phase_mismatch=mismatch,frequency_evaluations_cumulative=shots,bracket_lambda=[a,b],
                 empirical_lambda_error=err,mesh=mesh,rtol=rtol,center_fraction=center_fraction,
                 surface_fraction=surface_fraction,root_tol=root_tol,native_sha256=problem.native_kernel.sha256 if problem.native_kernel else None),problem.background.identity,problem.closure))
    return out
