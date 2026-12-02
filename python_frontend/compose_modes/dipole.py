"""G06 exceptional polar l=1, direct finite-frequency GR reduction.

Coordinates x0=ct [km], areal r [km], Y=cos(theta) (m=0 representative).
h00=-A*a*Y, h01=s*b*Y, h11=B*c*Y, h_aA=h_AB=0,
xi^r=R*U*Y, xi^A=v/r D^A Y. s=-i*w, w=omega/c_km.
The finite-frequency chart is NOT evaluated at w=0.
"""
from dataclasses import dataclass
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from .background import Background
from .operators import C_KM
from .material import digest

class DipoleError(ValueError): pass
def need(ok,msg):
    if not ok: raise DipoleError(msg)

class NativeDipoleKernel:
    """Explicit point ABI; no hidden fallback."""
    def __init__(self,path):
        import ctypes as ct
        from pathlib import Path
        import hashlib
        file=Path(path).resolve()
        need(file.is_file(),"BLOCKED_ENV native dipole library")
        self.sha256=hashlib.sha256(file.read_bytes()).hexdigest()
        self.ct=ct; self.lib=ct.CDLL(str(file))
        for name,n in (("gr_dipole_rhs",14),("gr_stationary_axial_rhs",8)):
            f=getattr(self.lib,name)
            f.argtypes=[ct.c_double]*n+[ct.POINTER(ct.c_double),ct.POINTER(ct.c_int)]
            f.restype=None
    def call(self,name,count,*args):
        ct=self.ct; out=(ct.c_double*count)(); status=ct.c_int(-1)
        getattr(self.lib,name)(*args,out,ct.byref(status))
        need(status.value==0,"NUMERICAL_UNRESOLVED native dipole RHS")
        return tuple(out)
    def rhs(self,*args):return self.call("gr_dipole_rhs",9,*args)
    def axial_rhs(self,*args):return self.call("gr_stationary_axial_rhs",2,*args)

def project_gauge_subspace(state,gauge):
    """Quotient by the declared local residual translation; not a COM gauge
    fix of an arbitrary global field. The global fix uses the exterior."""
    state=np.asarray(state); gauge=np.asarray(gauge)
    need(state.shape==gauge.shape==(3,) and np.isfinite(state).all()
         and np.isfinite(gauge).all() and gauge[2]!=0,"invalid gauge state")
    return state[:2]-gauge[:2]*state[2]/gauge[2]

@dataclass(frozen=True)
class DipoleMode:
    frequency_khz:float
    omega:float
    parity:str
    kind:str
    news_flux:float
    gw_damping_rate:float
    match_residual:float
    gauge_rank:int
    profile:tuple
    background_identity:str
    closure:str
    endpoint_controls:dict

class DipoleProblem:
    def __init__(self,background,closure,center_of_mass_gauge=True,*,native=None):
        need(isinstance(background,Background),"G03 background required")
        need(background.vacuum_matched and not background.crossings,
             "INTERFACE_OR_SURFACE_UNSUPPORTED")
        need(background.eos.kind=="analytic" and background.eos.complete or
             background.eos.kind=="kr_energy_polytrope" and background.eos.index==1.,
             "smooth n=1 surface law required")
        need(closure in ("equilibrated","frozen"),"explicit closure required")
        need(center_of_mass_gauge is True,"isolated COM-fixed exterior required")
        self.background=background; self.R=background.radius_km
        self.closure=closure; self.evaluations=0; self.frequency_evaluations=0; self.native=native
        self.chi(background.state_at_enthalpy(background.central_h))
    def chi(self,q):
        v=q.chi_eq if self.closure=="equilibrated" else q.chi_frozen
        need(v is not None and 0<v<=1,"INPUT_UNDERSPECIFIED chi_1")
        return v
    def gauge_vector(self,q,w):
        A=math.exp(2*q.Phi); B=math.exp(2*q.Lambda)
        r=q.r_km; need(r>0,"bulk gauge vector requires r>0")
        # eta^r=F Y, eta^A=F/r D^A Y, eta^0=s*r*F/A Y,
        # F'/F=-(B-1)/r. h=-Lie_eta g, xi=eta.
        return np.array([-2*(q.dPhi_dr-w*w*r/A)*self.R,
            -2*(q.dLambda_dr-(B-1)/r)*self.R,1.])
    def project_gauge_subspace(self,q,w,state):
        return project_gauge_subspace(state,self.gauge_vector(q,w))
    @staticmethod
    def center_regularity(u,v,tol=1e-8):
        return abs(u-v)<=tol*max(abs(u),abs(v),1.)
    def center_state(self,w,u0,a0,fraction):
        b=self.background;q=b.state_at_radius(0.)
        H=q.epsilon+q.pressure; g1=q.d2Phi_dr2; A=math.exp(2*q.Phi)
        u=u0*self.R; a1=a0/self.R
        dp1=-H*(a1/2-w*w*u/A)
        de1=(dp1-H*g1*u)/self.chi(q)+H*g1*u/q.chi_eq
        c3=8*math.pi*de1/5
        r=self.R*fraction
        return np.array([a1*r,c3*r**3,u0],float)
    def surface_state(self,w,fraction):
        b=self.background;q=b.state_at_enthalpy(b.central_h*fraction)
        H=q.epsilon+q.pressure; B=math.exp(2*q.Lambda); r=q.r_km; u=self.R
        # n=1: H~delta, c=-8pi B R H u, a=O(delta^2).
        # The leading b cancellation enforces regular free-surface branch.
        c=-8*math.pi*B*r*H*u
        a=4*math.pi*B*H*(1+r*q.dPhi_dr)*(self.R-r)*u
        return q.h,np.array([a,c,1.])
    def bulk(self,q,w,y):
        """Three first-order equations after exact Einstein constraints.
        Return a,c,U derivatives wrt r and reconstructed fields.
        """
        need(math.isfinite(w) and w>0,"ZERO_FREQUENCY_SEPARATE")
        r=q.r_km; A=math.exp(2*q.Phi); B=math.exp(2*q.Lambda)
        g=q.dPhi_dr; L=q.dLambda_dr; H=q.epsilon+q.pressure
        chi=self.chi(q); a,c,U=map(float,y);u=self.R*U
        need(r>0 and H>0 and q.de_dr is not None,"bulk only")
        if self.native is not None:
            vals=self.native.rhs(r,self.R,A,B,g,L,H,chi,q.dP_dr,q.de_dr,w,a,c,U)
            ap,cp,Up,b,dp,de,v,D,bp=vals
        else:
            b=-r*c-8*math.pi*B*H*r*r*u
            ap=(1/r-g)*a+(1/r+g)*c+w*w*b/A
            dp=((1-B-g*r)*a-g*r*c-r*w*w*b/A)/(8*math.pi*B*r*r)
            v=A*(dp/H+a/2)/(w*w*r)
            D=dp+q.dP_dr*u; de=D/chi-q.de_dr*u
            cp=8*math.pi*B*r*de+(2*L-(B+1)/r)*c
            Up=(-D/(H*chi)-(2/r+L)*u+2*v/r-c/2)/self.R
            bp=B*c+(L-g)*b-16*math.pi*B*H*r*v
        return np.array([ap,cp,Up]),dict(b=b,dp=dp,de=de,v=v,D=D,bp=bp,u=u)
    def _charge(self,limit):
        need(self.evaluations<limit,"RESOURCE_LIMIT dipole operator")
        self.evaluations+=1

    def integrate(self,w,*,center_fraction=1e-3,surface_fraction=1e-5,
                  rtol=1e-8,max_evaluations=200000,match_fraction=.45,dense=False,
                  gauge_mix=0.):
        b=self.background
        need(0<center_fraction<.03 and 0<surface_fraction<.01 and
             .2<=match_fraction<=.8 and 1e-12<=rtol<=1e-4,"invalid cuts")
        hc=b.central_h;hi=b.state_at_radius(self.R*center_fraction).h
        hs,ys=self.surface_state(w,surface_fraction); hm=hc*match_fraction
        need(hs<hm<hi,"invalid match")
        yi=self.center_state(w,0.,1.,center_fraction)
        qi=b.state_at_enthalpy(hi); yi=yi+gauge_mix*self.gauge_vector(qi,w)
        def rhs(h,y):
            self._charge(max_evaluations)
            q=b.state_at_enthalpy(float(h)); return -self.bulk(q,w,y)[0]/q.dPhi_dr
        def solve(a,y):
            s=solve_ivp(rhs,(a,hm),y,rtol=rtol,atol=rtol*1e-4,
                 method="DOP853",max_step=hc*.025,dense_output=dense)
            need(s.success and s.t[-1]==hm,"NUMERICAL_UNRESOLVED IVP")
            return s
        si=solve(hi,yi); so=solve(hs,ys);q=b.state_at_enthalpy(hm)
        i=self.project_gauge_subspace(q,w,si.y[:,-1])
        o=self.project_gauge_subspace(q,w,so.y[:,-1])
        denom=np.linalg.norm(i)*np.linalg.norm(o)
        need(denom>0 and np.isfinite(denom),"UNRESOLVED_NULLSPACE")
        det=float((i[0]*o[1]-i[1]*o[0])/denom)
        return det,si,so,q
    def determinant(self,w,**kw):
        return self.integrate(w,**kw)[0]
    def solve(self,freq_bracket_khz,*,profile_points=25,max_frequency_evaluations=None,**kw):
        f0,f1=map(float,freq_bracket_khz)
        need(0<f0<f1 and 5<=profile_points<=129,"positive finite frequency bracket")
        k=2*math.pi*1000/C_KM
        limit=kw.get("max_evaluations",200000)
        def trial(z, *, dense=False):
            need(max_frequency_evaluations is None or self.frequency_evaluations<max_frequency_evaluations,
                 "RESOURCE_LIMIT dipole frequency evaluations")
            self.frequency_evaluations+=1
            return self.integrate(z,dense=dense,**kw)
        w=brentq(lambda z:trial(z)[0],k*f0,k*f1,xtol=2e-13,rtol=1e-11)
        det,si,so,q=trial(w,dense=True)
        # At match add exact residual translation to inner solution to align
        # with outer COM-fixed branch (outer surface metric tends to zero).
        g=self.gauge_vector(q,w); i=si.y[:,-1]; o=so.y[:,-1]
        iq=self.project_gauge_subspace(q,w,i); oq=self.project_gauge_subspace(q,w,o)
        coeff=float(iq@oq/(iq@iq)); gauge=float(o[2]-coeff*i[2])
        mismatch=float(np.linalg.norm(coeff*i+gauge*g-o)/np.linalg.norm(o))
        need(max(abs(det),mismatch)<1e-6,"NUMERICAL_UNRESOLVED match residual")
        # propagate translation amplitude with F'/F=-(B-1)/r
        def grhs(h,y):
            self._charge(limit)
            z=self.background.state_at_enthalpy(float(h))
            return [(math.exp(2*z.Lambda)-1)/(z.r_km*z.dPhi_dr)*y[0]]
        gs=solve_ivp(grhs,(q.h,si.t[0]),[1.],rtol=1e-10,atol=1e-12,dense_output=True)
        need(gs.success,"gauge transport failure")
        def state(h):
            if h>=q.h:
                z=self.background.state_at_enthalpy(float(h))
                return coeff*si.sol(h)+gauge*gs.sol(h)[0]*self.gauge_vector(z,w)
            return so.sol(h)
        hs=np.linspace(si.t[0],so.t[0],profile_points)
        rows=[]
        for h in hs:
            qh=self.background.state_at_enthalpy(float(h))
            self._charge(limit)
            y=state(h); dy,z=self.bulk(qh,w,y)
            rows.append(dict(h=float(h),r=qh.r_km,a=float(y[0]),c=float(y[1]),
                U=float(y[2]),v=float(z["v"]/self.R),D=float(z["D"]),
                gauge_quotient=self.project_gauge_subspace(qh,w,y).tolist()))
        return DipoleMode(w/k,w*C_KM,"polar","COM_FIXED_INTERNAL_POLAR",
            0.,0.,max(abs(det),mismatch),1,tuple(rows),self.background.identity,self.closure,
            dict(**kw,match_h=q.h,center_h=si.t[0],surface_h=so.t[0]))
