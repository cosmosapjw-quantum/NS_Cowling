"""G03 static isotropic GR backgrounds in geometric km.

Explicit h=integral_0^P dp/(epsilon+p); h for incomplete tables has
only a local reference, never a vacuum interpretation. No extrapolated
physical surface. Dense integration is phase-local. G02 remains authority
for its supported constitutive responses; CSS fixtures have equilibrium
response only. No stellar perturbation operator here.
"""
from __future__ import annotations
from dataclasses import dataclass, asdict
from pathlib import Path
from bisect import bisect_left, bisect_right
import hashlib, json, math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from .conventions import CANONICAL, convert
from .material import MaterialModel, MaterialError, digest, scalar
VERSION="ns_cowling.full_gr.background.v1"
FAC=convert(1.,"energy_density","MeV/fm^3","geom_km^-2")
PI=math.pi
EPS=np.finfo(float).eps

class BackgroundError(ValueError):
    def __init__(self,code,reason):
        self.code=code;super().__init__(f"{code}: {reason}")
def need(ok,msg,code="INVALID_INPUT"):
    if not ok:raise BackgroundError(code,msg)
def num(x,name):
    try:return scalar(x,name)
    except MaterialError as exc:raise BackgroundError("INVALID_INPUT",str(exc)) from exc
def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

@dataclass(frozen=True)
class EOSPoint:
    pressure:float
    epsilon:float
    n:float|None
    mu:float|None
    chi:float|None
    chi_frozen:float|None
    de_dh:float|None
    dn_dh:float|None
    scope:str

class BackgroundEOS:
    """Explicit enthalpy law and phase-local trace provider.
    Coordinates and derivatives are geometric km; n in fm^-3, mu in MeV.
    """
    def __init__(self,kind,model=None,*,completion=None,css=None):
        self.kind=kind;self.model=model;self.completion=completion
        self.css=css;self.transitions=();self.breaks=();self.h_min=0.
        self.complete=True;self._rows=()
        if kind=="locked":
            self.h_max=model._native.h_max
            self.transitions=tuple(float(t[0]) for t in model.transitions)
            self.bands=tuple((t[1],t[2]) for t in model.transitions)
            self.breaks=tuple(float(h) for h in model._native.break_h if 0<h<self.h_max)
        elif kind=="geometry":
            self.e0,self.pmax=model._params
            self.h_max=math.log1p(self.pmax/self.e0);self.bands=()
        elif kind in ("analytic","table"):
            self.bands=()
            lo,hi=model.density_domain;self.lo=lo;self.hi=hi
            if kind=="analytic":
                self.mass=model._params[1]
                self.complete=completion=="declared_analytic_to_zero"
            elif isinstance(completion,MaterialModel):
                need(completion.kind=="analytic","table completion must be declared analytic model")
                a=completion.equilibrium_state(lo,0.);b=model.equilibrium_state(lo,0.)
                need(completion._params[0]==model._params[0] and completion._params[4]==model._params[4],
                     "completion material scales differ")
                for key in ("epsilon","pressure","composition"):
                    av,bv=getattr(a,key),getattr(b,key)
                    need(math.isclose(av,bv,rel_tol=2e-12,abs_tol=1e-13),"completion does not match "+key)
                need(math.isclose(a.jet.epsilon_n,b.jet.epsilon_n,rel_tol=2e-12),"completion mu mismatch")
                self.mass=completion._params[1]
            else:
                self.complete=False;self.mass=model.equilibrium_state(lo,0.).jet.epsilon_n
            self.h_min=0. if self.complete else self._h_n(lo)
            self.h_join=self._h_n(lo);self.h_max=self._h_n(hi)
            if self.complete:self.breaks=(self.h_join,)
            if kind=="table":
                hs=tuple(self._h_n(model._params[0]*row[0]) for row in model._rows)
                need(all(a<b for a,b in zip(hs,hs[1:])),"nonmonotone table chemical potential")
                self._rows=hs;self.breaks=tuple(sorted(set(self.breaks+hs[1:-1])))
        elif kind=="css":
            e,n0,ht,jumps,speeds,hmax=css
            self.h_max=hmax;self.transitions=tuple(ht)
            self.bands=tuple((v-8*EPS*max(1,v),v+8*EPS*max(1,v)) for v in ht)
            self.breaks=tuple(ht);self.mass=e/n0
            rows=[];p=0.;h=0.
            for i,s in enumerate(speeds):
                rows.append((h,p,e,s))
                if i<len(ht):
                    hnew=ht[i];dp=(e+p)*s/(1+s)*math.expm1((1+1/s)*(hnew-h))
                    p+=dp;e+=dp/s+jumps[i];h=hnew
            self._rows=tuple(rows)
        else:raise BackgroundError("INVALID_INPUT","unsupported provider")
        self.identity=digest(dict(schema=VERSION,kind=kind,model=None if model is None else model.identity,
            completion=(completion.identity if isinstance(completion,MaterialModel) else completion),
            css=css,source=sha(__file__),convention=CANONICAL.fingerprint()))
    @classmethod
    def from_material(cls,model,*,completion=None):
        need(isinstance(model,MaterialModel),"G02 MaterialModel required")
        need(model.convention==CANONICAL,"canonical convention required")
        if model.kind in ("locked","geometry"):
            need(completion is None,"no extra completion for existing complete source")
        elif model.kind=="analytic":
            need(completion in (None,"declared_analytic_to_zero"),"explicit analytic completion only")
        elif model.kind=="table":
            need(completion is None or isinstance(completion,MaterialModel),"invalid table completion")
        return cls(model.kind,model,completion=completion)
    @classmethod
    def piecewise_css(cls,*,surface_energy=200.,surface_density=.2,transition_h=(.1,.2),
                      energy_jumps=(60.,90.),sound_speeds=(.3,.6,.8),h_max=1.):
        e=num(surface_energy,"surface energy");n=num(surface_density,"surface density")
        ht=tuple(num(v,"transition h") for v in transition_h);de=tuple(num(v,"energy jump") for v in energy_jumps)
        ss=tuple(num(v,"chi") for v in sound_speeds);hm=num(h_max,"h max")
        need(e>0 and n>0 and 0<hm<=2 and len(ht)<=8 and len(ht)==len(de)==len(ss)-1,"CSS topology")
        need(all(0<s<=1 for s in ss) and all(d>0 for d in de),"CSS causal positive jump")
        bounds=(0.,)+ht+(hm,)
        need(all(b-a>128*EPS*max(1,b) for a,b in zip(bounds,bounds[1:])),"coincident or unordered interfaces")
        return cls("css",css=(e,n,ht,de,ss,hm))
    def _h_n(self,n):
        return math.log(self.model.equilibrium_state(n,0.).jet.epsilon_n/self.mass)
    def _analytic_u(self,h,model):
        n0,m,k,Q,*_=model._params
        target=m*math.expm1(h)
        if Q==0:return target/(2*k)
        hi=min(model._params[-1],target/(2*k))
        if hi==0:return 0.
        if 2*k*hi+5*Q*hi**4<=target:return hi
        return brentq(lambda u:2*k*u+5*Q*u**4-target,0.,hi,xtol=5e-324,rtol=4*EPS)
    def enthalpy_at_density(self,n):
        n=num(n,"central baryon density")
        if self.kind=="locked":
            try:
                return self.model.equilibrium_state(n,0.).enthalpy
            except MaterialError as exc:raise BackgroundError(exc.code,str(exc)) from exc
        if self.kind=="geometry":raise BackgroundError("INPUT_UNDERSPECIFIED","geometry has no baryon density")
        if self.kind=="css":
            need(n>0,"positive density")
            for i,(h,p,e,s) in enumerate(self._rows):
                n0=(e+p)/(self.mass*math.exp(h));hend=(self.transitions+(self.h_max,))[i]
                n1=n0*math.exp((hend-h)/s)
                if n0<=n<=n1:return h+s*math.log(n/n0)
            raise BackgroundError("OUT_OF_DOMAIN","density gap/outside CSS")
        need(0<n<=self.hi,"density outside source")
        if n>=self.lo:return self._h_n(n)
        need(self.complete,"missing low pressure law","SURFACE_MODEL_INCOMPLETE")
        model=self.model if self.kind=="analytic" else self.completion
        n0,m,k,Q,*_=model._params;u=n/n0
        return math.log1p((2*k*u+5*Q*u**4)/m)
    def phase(self,h):
        return bisect_right(self.transitions,h)
    def _analytic_point(self,h,model):
        n0,m,k,Q,S,a,b,d,*_=model._params
        u=self._analytic_u(h,model);n=n0*u
        F=m+k*u+Q*u**4;Fu=k+4*Q*u**3;Fuu=12*Q*u*u
        mu=F+u*Fu;ep=n*F;p=n*u*Fu
        chi=u*(2*Fu+u*Fuu)/mu
        cf=chi+S*(u*(b+2*d*u))**2/mu
        # Exact h=0 limits for n~(n_ref*m/(2*k))h.
        dn=n0*mu/(2*Fu+u*Fuu)
        need(0<=chi<=1 and 0<=cf<=1,"analytic completion noncausal")
        return EOSPoint(p*FAC,ep*FAC,n,mu,chi,cf,mu*dn*FAC,dn,"MATERIAL" if h>0 else "VANISHING_DENSITY_LIMIT")
    def point(self,h,phase=None):
        h=float(h);need(math.isfinite(h) and self.h_min<=h<=self.h_max,"enthalpy outside declared source","OUT_OF_DOMAIN")
        need(phase is not None or h not in self.transitions,"explicit phase required at exact jump","INTERFACE_REQUIRED")
        i=self.phase(h) if phase is None else phase
        need(type(i) is int and 0<=i<=len(self.transitions),"invalid phase")
        bounds=(self.h_min,)+self.transitions+(self.h_max,)
        need(bounds[i]<=h<=bounds[i+1],"phase-local query outside interval")
        if self.kind=="geometry":
            return EOSPoint(self.e0*math.expm1(h)*FAC,self.e0*FAC,None,None,None,None,0.,None,"GEOMETRY_ONLY")
        if self.kind=="css":
            hb,pb,eb,s=self._rows[i]
            p=pb+(eb+pb)*s/(1+s)*math.expm1((1+1/s)*(h-hb));e=eb+(p-pb)/s
            mu=self.mass*math.exp(h);n=(e+p)/mu
            return EOSPoint(p*FAC,e*FAC,n,mu,s,None,(e+p)*FAC/s,n/s,"MATERIAL")
        if self.kind=="locked":
            side=("high" if i else "low") if self.transitions else "single"
            st=self.model.state_at_enthalpy(h,entropy=0.,side=side)
            n=st.n; p=st.pressure; e=st.epsilon;chi=st.chi_eq
            if h==0:
                surf=self.model._native.barotrope.surface
                gamma=surf.gamma
                # For gamma<2, n ~ h^k, k>1; both first derivatives vanish.
                # For gamma>2 derivatives diverge, kept null, not zero.
                if gamma<2:de=dn=0.
                elif gamma==2:
                    dn=surf.rest_energy_MeV*surf.n0**2/(2*surf.p0)
                    de=surf.rest_energy_MeV*dn*FAC
                else:de=dn=None
                return EOSPoint(0.,0.,0.,surf.rest_energy_MeV,0.,None,de,dn,"VANISHING_DENSITY_LIMIT")
            return EOSPoint(p*FAC,e*FAC,n,(p+e)/n,chi,None,(p+e)*FAC/chi,n/chi,"MATERIAL")
        if self.complete and h<self.h_join:
            return self._analytic_point(h,self.model if self.kind=="analytic" else self.completion)
        # Actual G02 state for the admitted interior. Avoid inversion at exact endpoints.
        if h==self.h_join:n=self.lo
        elif h==self.h_max:n=self.hi
        elif self.kind=="analytic":
            n=min(self.hi,max(self.lo,self.model._params[0]*self._analytic_u(h,self.model)))
        else:
            idx=min(len(self._rows)-2,max(0,bisect_right(self._rows,h)-1))
            ns=self.model._params[0]
            n=brentq(lambda n:self._h_n(n)-h,ns*self.model._rows[idx][0],ns*self.model._rows[idx+1][0],xtol=5e-324,rtol=4*EPS)
        st=self.model.equilibrium_state(n,0.);H=st.epsilon+st.pressure
        return EOSPoint(st.pressure*FAC,st.epsilon*FAC,n,st.jet.epsilon_n,st.chi_eq,
                        st.bulk_frozen/H,H*FAC/st.chi_eq,n/st.chi_eq,"MATERIAL")
    def manifest(self):
        return dict(identity=self.identity,kind=self.kind,complete_to_vacuum=self.complete,
            material_identity=None if self.model is None else self.model.identity,
            source_sha256=None if self.model is None else self.model.source_sha256,
            completion=self.completion.identity if isinstance(self.completion,MaterialModel) else self.completion,
            css_parameters=self.css,h_min=self.h_min,h_max=self.h_max,transitions=self.transitions,
            source_breaks=self.breaks)

def rhs_h(x,y,p,e):
    need(x>0 and 0<y<.5 and p>=0 and e>=0,"invalid TOV geometry","NUMERICAL_UNRESOLVED")
    q=y+4*PI*x*p;f=(1-2*y)/q
    return (-2*x*f,-(4*PI*x*e-y)*f)

def center_coefficients(p,e,chi,order):
    m3=4*PI*e/3;g1=m3+4*PI*p
    p2=-(e+p)*g1/2
    e2=0. if chi is None else p2/chi
    m5=4*PI*e2/5
    g3=m5+4*PI*p2+2*m3*g1
    return m3,g1,(m5 if order==4 else 0.),(g3 if order==4 else 0.)

def geometry(r,m,p,e):
    if r==0:return 0.,0.,0.,0.,0.,0.
    f=1-2*m/r;need(f>64*EPS and m>=0,"invalid compactness","NUMERICAL_UNRESOLVED")
    g=(m+4*PI*r**3*p)/(r*r*f)
    mp=4*PI*r*r*e;pp=-(e+p)*g
    lp=(mp/r-m/r**2)/f
    gp=(mp+12*PI*r*r*p+4*PI*r**3*pp)/(r*r*f)-g*(2*r-2*m-2*r*mp)/(r*r*f)
    return -.5*math.log1p(-2*m/r),g,mp,pp,lp,gp

@dataclass(frozen=True)
class BackgroundState:
    r_km:float
    m_geom_km:float
    h:float|None
    pressure:float
    epsilon:float
    n:float|None
    mu:float|None
    chi_eq:float|None
    chi_frozen:float|None
    Phi:float
    Lambda:float
    dPhi_dr:float
    dLambda_dr:float
    dm_dr:float
    dP_dr:float
    de_dr:float|None
    dn_dr:float|None
    d2Phi_dr2:float
    phase:int|None
    side:str
    scope:str

class NativeKernel:
    """Explicit point ABI; never silently falls back."""
    def __init__(self,path):
        import ctypes as ct
        p=Path(path).resolve();need(p.is_file(),"native G03 library required","BLOCKED_ENV")
        self.sha256=sha(p);self.path=str(p);self.lib=ct.CDLL(str(p));self.ct=ct
        self.lib.gr_tov_rhs.argtypes=[ct.c_double]*4+[ct.POINTER(ct.c_double)]*2+[ct.POINTER(ct.c_int)]
        self.lib.gr_tov_rhs.restype=None
        self.lib.gr_surface_match.argtypes=[ct.c_double]*3+[ct.c_int]+[ct.POINTER(ct.c_double)]*3+[ct.POINTER(ct.c_int)]*2
        self.lib.gr_surface_match.restype=None
    def rhs(self,x,y,p,e):
        ct=self.ct;a=ct.c_double();b=ct.c_double();s=ct.c_int()
        self.lib.gr_tov_rhs(x,y,p,e,ct.byref(a),ct.byref(b),ct.byref(s))
        need(s.value==0,"native TOV point rejected","NUMERICAL_UNRESOLVED")
        return a.value,b.value
    def surface(self,r,m,p,vacuum):
        ct=self.ct;a=ct.c_double();b=ct.c_double();c=ct.c_double();v=ct.c_int();s=ct.c_int()
        self.lib.gr_surface_match(r,m,p,int(vacuum),ct.byref(a),ct.byref(b),ct.byref(c),ct.byref(v),ct.byref(s))
        need(s.value==0,"native surface rejected","INVALID_SURFACE")
        return a.value,b.value,c.value,bool(v.value)

class Background:
    """Phase-separated dense solution plus regular center and exterior charts."""
    def __init__(self,eos,hc,hs,hstart,r0,coeff,segments,controls,nfev,kernel):
        self.eos=eos;self.central_h=hc;self.surface_h=hs;self.h_start=hstart;self.r0_km=r0
        self.coeff=coeff;self.segments=tuple(segments);self.controls=dict(controls);self.nfev=nfev
        x,y=map(float,segments[-1][2].y[:,-1]);self.radius_km=math.sqrt(x);self.mass_geom_km=y*self.radius_km
        self.mass_msun=convert(self.mass_geom_km,"gravitational_mass","geom_km","M_sun_nominal")
        self.compactness=y;self.Phi_s=.5*math.log1p(-2*y)
        self.vacuum_matched=controls["surface_policy"]=="vacuum"
        self.crossings=tuple(v for v in reversed(eos.transitions) if hs<v<hc)
        self.identity=digest(dict(schema=VERSION,eos=eos.identity,hc=hc,hs=hs,controls=controls,
                 R=self.radius_km,M=self.mass_geom_km,source=sha(__file__)))
        p=eos.point(hs,eos.phase(hs)).pressure
        if kernel:
            ph,la,g,v=kernel.surface(self.radius_km,self.mass_geom_km,p,self.vacuum_matched)
            ref=geometry(self.radius_km,self.mass_geom_km,p,0.)
            need(v==self.vacuum_matched and abs(ph-self.Phi_s)<1e-14 and
                 abs(la-ref[0])<1e-14 and math.isclose(g,ref[1],rel_tol=5e-14),"native surface parity")
    def _coordinates(self,h,phase):
        if h>=self.h_start:
            m3,g1,m5,g3=self.coeff
            if h==self.h_start:x=self.r0_km**2
            else:
                d=self.central_h-h
                x=4*d/(g1+math.sqrt(g1*g1+4*g3*d))
            r=math.sqrt(x);return r,r**3*(m3+m5*x)
        for start,end,sol,i in self.segments:
            if end<=h<=start and i==phase:
                # Use the actual integration endpoints at events, not a
                # potentially one-ulp different dense-output evaluation.
                x,y=map(float,sol.y[:,0] if h==start else sol.y[:,-1] if h==end else sol.sol(h));r=math.sqrt(x);return r,y*r
        raise BackgroundError("OUT_OF_DOMAIN","no dense interval for phase")
    def state_at_enthalpy(self,h,*,side=None):
        h=num(h,"h");need(self.surface_h<=h<=self.central_h,"outside integrated background")
        if h in self.crossings:
            need(side in ("low","high"),"explicit one-sided interface state","INTERFACE_REQUIRED")
            i=self.eos.transitions.index(h)+int(side=="high")
        else:
            need(side is None,"side only at exact interface");i=self.eos.phase(h)
        r,m=self._coordinates(h,i)
        q=self.eos.point(h,i);la,g,mp,pp,lp,gp=geometry(r,m,q.pressure,q.epsilon)
        if r==0:gp=self.coeff[1]
        return BackgroundState(r,m,h,q.pressure,q.epsilon,q.n,q.mu,q.chi,q.chi_frozen,
           self.Phi_s+self.surface_h-h,la,g,lp,mp,pp,None if q.de_dh is None else -g*q.de_dh,
           None if q.dn_dh is None else -g*q.dn_dh,gp,i,side or "interior",q.scope)
    def state_at_radius(self,r,*,side=None):
        r=num(r,"r");need(r>=0,"nonnegative radius")
        if r==self.radius_km and self.vacuum_matched:
            need(side in ("interior","exterior"),"explicit surface side","INTERFACE_REQUIRED")
        if r>self.radius_km or r==self.radius_km and side=="exterior":
            need(self.vacuum_matched and side in (None,"exterior"),"truncated model has no vacuum exterior","SURFACE_MODEL_INCOMPLETE")
            m=self.mass_geom_km;la,g,mp,pp,lp,gp=geometry(r,m,0.,0.)
            return BackgroundState(r,m,None,0.,0.,0.,None,None,None,-la,la,g,lp,mp,pp,0.,0.,gp,None,"exterior","VACUUM")
        if r==self.radius_km:
            need(side in (None,"interior"),"invalid surface side")
            return self.state_at_enthalpy(self.surface_h)
        if r==0:
            need(side is None,"no one-sided center");return self.state_at_enthalpy(self.central_h)
        for h in self.crossings:
            q=self.state_at_enthalpy(h,side="high")
            if r==q.r_km:return self.state_at_enthalpy(h,side=side)
        need(side is None,"side only at exact interface")
        # Use exact interval endpoints, never interpolate across a density jump.
        bounds=(self.central_h,)+self.crossings+(self.surface_h,)
        for hi,lo in zip(bounds,bounds[1:]):
            phase=self.eos.phase((hi+lo)/2)
            rad=lambda h:self._coordinates(h,phase)[0]
            if rad(hi)<r<rad(lo):
                h=brentq(lambda h:rad(h)-r,lo,hi,xtol=5e-324,rtol=4*EPS)
                need(h not in self.crossings,"radius not resolved from interface","NUMERICAL_UNRESOLVED")
                return self.state_at_enthalpy(h)
        raise BackgroundError("NUMERICAL_UNRESOLVED","radius inversion failed")
    def interface_states(self):
        result=[]
        for h in self.crossings:
            a=self.state_at_enthalpy(h,side="high");b=self.state_at_enthalpy(h,side="low")
            result.append(dict(h=h,inner=asdict(a),outer=asdict(b),
                matching={k:getattr(a,k)-getattr(b,k) for k in ("r_km","m_geom_km","pressure","Phi","Lambda","dPhi_dr")},
                density_jump=a.epsilon-b.epsilon,mu_jump=None if a.mu is None else a.mu-b.mu,
                normal_curvature_jump=(math.exp(-a.Lambda)*a.dPhi_dr-math.exp(-b.Lambda)*b.dPhi_dr)))
        return result
    def surface_map(self):
        a=self.state_at_enthalpy(self.surface_h)
        b=self.state_at_radius(self.radius_km,side="exterior") if self.vacuum_matched else None
        return dict(vacuum_matched=self.vacuum_matched,surface_policy=self.controls["surface_policy"],
          surface_type="self_bound" if a.epsilon>0 and self.vacuum_matched else
                       "vanishing_density" if self.vacuum_matched else "finite_cutoff",
          time_normalization="infinity_normalized" if self.vacuum_matched else "finite_cutoff_schwarzschild_time",
          r_km=self.radius_km,m_geom_km=self.mass_geom_km,interior=asdict(a),exterior=None if b is None else asdict(b),
          residuals=None if b is None else {**{k:getattr(a,k)-getattr(b,k) for k in ("r_km","m_geom_km","pressure","Phi","Lambda","dPhi_dr")},
                  "lapse":math.exp(2*a.Phi)-(1-2*self.compactness),
                  "normal_curvature":math.exp(-a.Lambda)*a.dPhi_dr-math.exp(-b.Lambda)*b.dPhi_dr})
    def profile(self,n=65):
        need(type(n) is int and 3<=n<=4097,"profile count")
        out=[]
        bounds=(self.central_h,)+self.crossings+(self.surface_h,)
        for hi,lo in zip(bounds,bounds[1:]):
            rows=[]
            for k in range(n):
                h=hi-(hi-lo)*k/(n-1) if k<n-1 else lo
                side="low" if h==hi and h in self.crossings else "high" if h==lo and h in self.crossings else None
                rows.append(asdict(self.state_at_enthalpy(h,side=side)))
            out.append(rows)
        return out
    def summary(self):
        return dict(schema=VERSION,identity=self.identity,model=self.eos.manifest(),
          central_h=self.central_h,surface_h=self.surface_h,h_start=self.h_start,
          radius_km=self.radius_km,mass_geom_km=self.mass_geom_km,mass_msun=self.mass_msun,
          compactness=self.compactness,r0_km=self.r0_km,center_coefficients=self.coeff,
          controls=self.controls,nfev=self.nfev,interfaces=self.interface_states(),surface=self.surface_map())

def solve_background(model,*,central_h=None,central_density_fm3=None,surface_policy="vacuum",
                     surface_h=None,r0_km=.001,center_order=4,rtol=1e-10,atol=1e-12,
                     max_step_h=.003,method="DOP853",native_kernel=None,max_evaluations=200000,
                     split_source_knots=False):
    eos=BackgroundEOS.from_material(model) if isinstance(model,MaterialModel) else model
    need(isinstance(eos,BackgroundEOS),"explicit background model")
    need((central_h is None)!=(central_density_fm3 is None),"exactly one central coordinate")
    hc=num(central_h,"central h") if central_h is not None else eos.enthalpy_at_density(central_density_fm3)
    need(eos.h_min<hc<=eos.h_max,"invalid central state")
    need(not any(a<=hc<=b for a,b in eos.bands),"central coexistence/zero-radius core","INTERFACE_REQUIRED")
    if surface_policy=="vacuum":
        need(surface_h is None,"vacuum endpoint fixed by model")
        need(eos.complete,"low-pressure completion missing","SURFACE_MODEL_INCOMPLETE");hs=0.
    else:
        need(surface_policy=="truncated" and surface_h is not None,"explicit surface policy")
        hs=num(surface_h,"surface enthalpy")
        need(eos.h_min<=hs<hc and eos.point(hs).pressure>0,"truncation requires positive pressure")
    need(not any(a<=hs<=b for a,b in eos.bands),"surface coincides with phase boundary","INTERFACE_REQUIRED")
    r0=num(r0_km,"r0");rtol=num(rtol,"rtol");atol=num(atol,"atol");step=num(max_step_h,"max step")
    need(r0>0 and 5e-14<=rtol<1e-3 and 0<atol<1e-3 and step>0 and center_order in (2,4),"solver controls")
    need(method in ("DOP853","RK45") and (native_kernel is None or isinstance(native_kernel,NativeKernel)),"backend")
    need(type(max_evaluations) is int and 0<max_evaluations<=200000,"evaluation cap")
    c=eos.point(hc);need(c.pressure>0 and c.epsilon>0,"invalid central thermodynamics")
    coeff=center_coefficients(c.pressure,c.epsilon,c.chi,center_order);m3,g1,m5,g3=coeff
    need(g1>0,"center expansion")
    # Shrink only when needed to keep the regular center strictly within
    # the central phase/piece. A central point exactly on a jump is rejected.
    prior=max([hs]+[v for v in eos.breaks if hs<v<hc])
    r0=min(r0,math.sqrt(.02*(hc-prior)/g1))
    x=r0*r0;h0=hc-g1*x/2-g3*x*x/4
    need(prior<h0<hc and m3+m5*x>0,"unresolved center/phase width","NUMERICAL_UNRESOLVED")
    y=np.array([x,x*(m3+m5*x)]);nfev=0;segments=[]
    need(type(split_source_knots) is bool,"explicit knot policy")
    # Preserve every physical discontinuity and major source-law change.
    # Ordinary continuous source knots remain exact EOS lookups inside an
    # adaptive IVP; no EOS interpolation or density-gap averaging is added.
    if eos.kind=="locked" and not split_source_knots:
        ne=eos.model._native
        breaks=tuple(eos.transitions)+(ne.h_surface_anchor,ne.h_outer_end,ne.h_bridge_end)
        knot_policy="major_boundaries_and_adaptive_rhs"
    else:
        breaks=eos.breaks;knot_policy="all_declared_knots"
    bounds=[h0]+sorted({v for v in breaks if hs<v<h0},reverse=True)+[hs]
    for start,end in zip(bounds,bounds[1:]):
        i=eos.phase((start+end)/2)
        def fun(h,y):
            nonlocal nfev
            nfev+=1;need(nfev<=max_evaluations,"operator budget exceeded","RESOURCE_LIMIT")
            # Only allow floating endpoint roundoff; solver integrates exact split.
            h=min(start,max(end,float(h)))
            q=eos.point(h,i)
            return (native_kernel.rhs if native_kernel else rhs_h)(float(y[0]),float(y[1]),q.pressure,q.epsilon)
        sol=solve_ivp(fun,(start,end),y,method=method,rtol=rtol,atol=[atol,atol*.001],max_step=step,dense_output=True)
        need(sol.success and sol.t[-1]==end and np.all(np.isfinite(sol.y)),"TOV integration failed","NUMERICAL_UNRESOLVED")
        # The adaptive integrator can take a final representationally
        # tiny h-step to the exact phase boundary. Accept a duplicate
        # radius ONLY if both state components are byte-equal, all other
        # steps increase radius, and both endpoint RHS increments fit
        # within a local binary64 rounding unit. Never merge distinct
        # physical interfaces, clip negative steps or delete the endpoint.
        delta=np.diff(sol.y[0])
        monotone=bool(np.all(delta>0))
        if not monotone and len(delta)>=2 and delta[-1]==0 and np.all(delta[:-1]>0) and np.array_equal(sol.y[:,-2],sol.y[:,-1]):
            dh=sol.t[-2]-sol.t[-1]
            if 0<dh<=8*EPS*max(1.,abs(start),abs(end)):
                ds=np.maximum(abs(np.asarray(fun(sol.t[-2],sol.y[:,-2]))),
                              abs(np.asarray(fun(sol.t[-1],sol.y[:,-1]))))*dh
                monotone=bool(np.all(ds<=np.spacing(abs(sol.y[:,-1]))))
        need(monotone,"nonmonotone radius","NUMERICAL_UNRESOLVED")
        y=sol.y[:,-1].copy();segments.append((start,end,sol,i))
    ctl=dict(surface_policy=surface_policy,requested_r0_km=r0_km,center_order=center_order,rtol=rtol,atol=atol,max_step_h=step,
             method=method,backend="native_point" if native_kernel else "python_point",native_sha256=None if native_kernel is None else native_kernel.sha256,
             max_evaluations=max_evaluations,source_knot_policy=knot_policy,split_source_knots=split_source_knots)
    b=Background(eos,hc,hs,h0,r0,coeff,segments,ctl,nfev,native_kernel)
    need(0<b.compactness<.5 and b.radius_km>r0,"invalid endpoint")
    surf=b.surface_map()
    if b.vacuum_matched:need(surf["interior"]["pressure"]==0.,"nonzero surface pressure","INVALID_SURFACE")
    for j in b.interface_states():
        need(j["density_jump"]>0 and all(abs(v)<2e-12 for v in j["matching"].values()),"unresolved phase junction","INVALID_INTERFACE")
    return b

def surface_map(background):return background.surface_map()
def interface_states(background):return background.interface_states()

def surface_reconstruction(background,h,order=2):
    """One-sided Taylor diagnostic from an interior point to h=0.
    Not a vacuum certificate for a truncated integration.
    """
    need(background.vacuum_matched and order in (1,2) and 0<h<background.central_h,"surface diagnostic input")
    q=background.state_at_enthalpy(h)
    need(q.phase==0 and q.de_dr is not None and q.dPhi_dr>0,"surface derivative unresolved")
    g=q.dPhi_dr;r=q.r_km;m=q.m_geom_km;mp=q.dm_dr;gp=q.d2Phi_dr2
    rr=r+h/g;mm=m+h*mp/g
    if order==2:
        mpp=8*PI*r*q.epsilon+4*PI*r*r*q.de_dr
        rr-=.5*h*h*gp/g**3
        mm+=.5*h*h*(mpp/g**2-mp*gp/g**3)
    return dict(order=order,h=h,radius_km=rr,mass_geom_km=mm,
                radius_relative_error=abs(rr/background.radius_km-1),mass_relative_error=abs(mm/background.mass_geom_km-1))
