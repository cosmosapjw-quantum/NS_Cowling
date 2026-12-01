"""G16 componentwise empirical accuracy, not a certified error bound.

The physical domain excludes numerical controls. Every estimate retains
its source, applicability, coordinate and comparison kind. A missing
contribution never becomes a numerical zero.
"""
from dataclasses import dataclass, field
import math
import numpy as np

class BudgetError(ValueError):pass
def need(ok,msg):
    if not ok:raise BudgetError(msg)

REQUIRED_NUMERICAL=("eos_representation","background","center","surface","interior",
                    "exterior","interface","search","roundoff","interaction")

@dataclass(frozen=True)
class PhysicalDomain:
    model:str
    closure:str
    sector:str
    ell:int
    boundary:str
    sheet:str
    unit:str
    time_sign:int
    root_anchor:str
    normalization:str
    def __post_init__(self):
        need(all(isinstance(v,str) and v for v in (self.model,self.closure,self.sector,self.boundary,
             self.sheet,self.unit,self.root_anchor,self.normalization)),"explicit physical identity")
        need(type(self.ell) is int and self.ell>=0 and self.time_sign in (-1,1),"physical convention")

@dataclass(frozen=True)
class ErrorComponent:
    name:str
    real:float|None
    imag:float|None
    status:str
    method:str
    evidence:str
    scope:str="empirical numerical difference, not a bound"
    def __post_init__(self):
        need(self.name in REQUIRED_NUMERICAL and self.status in ("MEASURED","ESTIMATED","PARTIAL","UNKNOWN","NOT_APPLICABLE"),
             "typed numerical component")
        need(bool(self.method) and (self.status=="UNKNOWN" or bool(self.evidence)),"explicit evidence")
        for v in (self.real,self.imag):
            need(v is None or (math.isfinite(v) and v>=0),"finite nonnegative error indicator")
        if self.status in ("UNKNOWN","NOT_APPLICABLE"):
            need(self.real is self.imag is None,"unknown/not-applicable cannot supply numeric zero")
        if self.status in ("MEASURED","ESTIMATED"):need(self.real is not None and self.imag is not None,"both components required")
        if self.status=="PARTIAL":need((self.real is None)!=(self.imag is None),"one component missing")

@dataclass(frozen=True)
class ErrorBudget:
    omega_real:float
    omega_imag:float
    components:dict[str,ErrorComponent]
    conditioning:dict
    domain:PhysicalDomain
    estimated_not_rigorous:bool=True
    model_scope:dict=field(default_factory=dict)
    reference_checks:tuple=()
    def __post_init__(self):
        need(math.isfinite(self.omega_real) and math.isfinite(self.omega_imag),"finite angular frequency")
        need(self.domain.unit=="rad/s" and self.domain.time_sign==-1,"canonical rad/s exp(-i omega t)")
        need(self.estimated_not_rigorous is True,"no rigorous certification from empirical samples")
        need(set(self.components)==set(REQUIRED_NUMERICAL) and
             all(isinstance(v,ErrorComponent) and v.name==k for k,v in self.components.items()),"all numerical terms explicit")

@dataclass(frozen=True)
class AccuracyDecision:
    mode_id:str
    frequency_status:str
    damping_status:str
    model_scope:dict
    target_real:float
    target_imag:float
    known_sum_real:float
    known_sum_imag:float
    total_real:float|None
    total_imag:float|None
    unknown_real:tuple
    unknown_imag:tuple
    real_interval:tuple|None
    imag_interval:tuple|None
    partial_imag_interval:tuple
    time_seconds:float|None
    time_interval:tuple|None
    reference_status:tuple
    reasons:tuple
    scope:str="empirical envelope conditional on declared model and measured variations; not a confidence interval"

def evaluate_budget(b,*,target_real,target_imag,safety=5.):
    need(isinstance(b,ErrorBudget) and all(math.isfinite(v) and v>0 for v in (target_real,target_imag,safety)) and safety>=1.,
         "finite positive accuracy targets")
    def aggregate(name):
        values=[getattr(c,name) for c in b.components.values() if c.status!="NOT_APPLICABLE"]
        unknown=tuple(k for k,c in b.components.items() if c.status!="NOT_APPLICABLE" and getattr(c,name) is None)
        z=math.fsum(v for v in values if v is not None)
        return z,None if unknown else z,unknown
    r,R,ur=aggregate("real");i,I,ui=aggregate("imag");z=b.omega_imag
    cond=b.conditioning.get("status")=="SIMPLE_LOCAL"
    rr=(b.omega_real-safety*R,b.omega_real+safety*R) if R is not None else None
    ii=(z-safety*I,z+safety*I) if I is not None else None
    partial=(z-safety*i,z+safety*i)
    fs="RESOLVED_EMPIRICALLY" if cond and R is not None and R<=target_real else "NUMERICALLY_UNRESOLVED"
    ds="DAMPING_UNRESOLVED";tau=None;ti=None;reasons=[]
    if not cond:reasons.append("condition/isolation diagnostic unresolved")
    if ur or ui:reasons.append("unknown numerical terms: total envelope unavailable")
    if r>target_real or i>target_imag:reasons.append("known measured sum exceeds target")
    if partial[0]<=0<=partial[1]:reasons.append("even partial imaginary screening interval contains zero")
    if cond and I is not None and I<=target_imag and ii is not None and not ii[0]<=0<=ii[1]:
        ds="DAMPING_RESOLVED_EMPIRICAL" if z<0 else "GROWTH_RESOLVED_EMPIRICAL"
        tau=1/abs(z);ti=(1/(abs(z)+safety*I),1/(abs(z)-safety*I))
    refs=tuple((x.get("method","reference"),x.get("status","REFERENCE_UNRESOLVED")) for x in b.reference_checks)
    # A correlated independent-method check is a separate decision axis.
    # Never add it as if it were a statistically independent error source.
    return AccuracyDecision(b.domain.root_anchor,fs,ds,b.model_scope,target_real,target_imag,r,i,R,I,ur,ui,rr,ii,partial,tau,ti,refs,tuple(reasons))

def compare_reference(candidate_domain,reference_domain,candidate,reference,*,real_error,imag_error,
                      contaminated=False,method="independent_method",correlation="shared_model",
                      real_target=None,imag_target=None):
    need(isinstance(candidate_domain,PhysicalDomain) and isinstance(reference_domain,PhysicalDomain),"typed domains")
    if candidate_domain.unit!=reference_domain.unit or candidate_domain.time_sign!=reference_domain.time_sign:
        return dict(status="UNIT_MISMATCH",method=method,real=None,imag=None)
    if candidate_domain!=reference_domain:
        return dict(status="MODEL_MISMATCH",method=method,real=None,imag=None)
    if contaminated:
        return dict(status="REFERENCE_UNRESOLVED",method=method,real=None,imag=None,reason="causal/identity/validation contamination")
    a,b=complex(candidate),complex(reference)
    need(np.isfinite(a) and np.isfinite(b),"finite reference values")
    for v in (real_error,imag_error,real_target,imag_target):
        need(v is None or math.isfinite(v) and v>=0,"nonnegative reference error/target")
    r=abs(a.real-b.real) if real_error is not None else None
    i=abs(a.imag-b.imag) if imag_error is not None else None
    def status(d,e,t):
        if d is None or t is None:return "REFERENCE_UNRESOLVED"
        if d>max(t,e):return "REFERENCE_DISAGREEMENT"
        return "AGREES_EMPIRICALLY" if e<=t else "COMPATIBLE_LOW_RESOLUTION"
    sr=status(r,real_error,real_target);si=status(i,imag_error,imag_target)
    full="REFERENCE_AGREES_SCOPED" if sr==si=="AGREES_EMPIRICALLY" else (
        "REFERENCE_DISAGREEMENT" if "REFERENCE_DISAGREEMENT" in (sr,si) else
        "REFERENCE_COMPATIBLE_LOW_RESOLUTION" if "COMPATIBLE_LOW_RESOLUTION" in (sr,si) else "REFERENCE_PARTIAL")
    return dict(status=full,method=method,real=r,imag=i,real_reference_indicator=real_error,imag_reference_indicator=imag_error,
                real_status=sr,imag_status=si,correlation=correlation,scope="same physical identity; numerical comparison not an independent statistical variance")

def determinant_diagnostic(fun,z,h):
    need(math.isfinite(h) and h>0 and np.isfinite(z),"derivative stencil")
    f=complex(fun(z));fp=complex(fun(z+h));fm=complex(fun(z-h))
    d=(fp-fm)/(2*h)
    need(all(np.isfinite(v) for v in (f,fp,fm,d)),"finite determinant")
    return dict(residual=abs(f),value=f,derivative=d,correction=None if d==0 else -f/d,
                curvature=(fp-2*f+fm)/h**2,scope="local scalar analytic-frame diagnostic")

def simple_root_diagnostic(matrix,z,h,*,separation_radius,column_scale=None):
    """Fixed numerical frame, two-sided left/right sensitivity.
    separation_radius is a *declared local trust radius*, not an
    independently counted root separation. No simple-root theorem inferred
    from these finite diagnostics alone.
    """
    need(np.isfinite(z) and 0<h<separation_radius/4,"bounded derivative stencil")
    A=np.asarray(matrix(z),complex);P=np.asarray(matrix(z+h),complex);N=np.asarray(matrix(z-h),complex)
    H=np.asarray(matrix(z+h/2),complex);J=np.asarray(matrix(z+1j*h),complex)
    need(A.ndim==2 and A.shape[0]==A.shape[1] and A.shape[0]>=2 and
         all(v.shape==A.shape and np.isfinite(v).all() for v in (A,P,N,H,J)),"finite square matrix stencil")
    if column_scale is None:sc=np.full(A.shape[1],max(np.max(abs(A)),np.max(abs(P)),np.max(abs(N))))
    else:sc=np.asarray(column_scale,float)
    need(sc.shape==(A.shape[1],) and np.isfinite(sc).all() and np.all(sc>0),"fixed positive column scale")
    A,P,N,H,J=(v/sc for v in (A,P,N,H,J))
    U,S,Vh=np.linalg.svd(A);u=U[:,-1];v=Vh[-1].conj()
    if S[0]==0:return dict(status="CONDITIONING_UNRESOLVED",reason="zero matrix")
    pair=lambda Q:complex(np.vdot(u,Q@v))
    D=(P-N)/(2*h);s=pair(D)
    q=pair(A);dhalf=pair((H-A)/(h/2));di=pair((J-A)/(1j*h))
    c=pair((P-2*A+N)/h**2)
    nd=float(np.linalg.norm(D));gap=float(S[-2]/S[0]);null=float(S[-1]/S[0])
    ratio=abs(s)/max(nd,1e-300)
    err=float(max(abs(dhalf-s),abs(di-s))/max(abs(s),1e-300))
    correction=None if abs(s)==0 else -q/s
    nonlinear=math.inf if abs(s)==0 else abs(c)*max(h,4*abs(correction))/abs(s)
    ok=gap>1e-8 and null<1e-4 and ratio>1e-10 and err<.15 and nonlinear<.25 and abs(correction)<.1*separation_radius
    # A finite backward-error scale, not actual floating error bound.
    floor=None if abs(s)==0 else 64*np.finfo(float).eps*S[0]/abs(s)
    return dict(status="SIMPLE_LOCAL" if ok else "CONDITIONING_UNRESOLVED",correction=correction,
        projected_derivative=s,half_step_derivative=dhalf,imag_direction_derivative=di,
        derivative_relative_disagreement=err if math.isfinite(err) else None,curvature=c,nonlinear_indicator=nonlinear if math.isfinite(nonlinear) else None,
        relative_pairing=ratio,relative_null_residual=null,next_singular_ratio=gap,
        condition_abs=None if abs(s)==0 else 1/abs(s),roundoff_floor=floor,
        singular_values=S,column_scale=sc,trust_radius=separation_radius,
        scope="fixed-frame first-order sensitivity and finite stencil; no certified isolation or error bound")

def signed_radial_interval(lam,error,*,scale):
    """lambda = omega^2 / scale (scale>0). Do not sqrt first."""
    need(math.isfinite(lam) and math.isfinite(error) and error>=0 and math.isfinite(scale) and scale>0,"signed radial interval")
    a,b=lam-error,lam+error
    if a<=0<=b:
        return dict(status="NEUTRAL_UNRESOLVED",lambda_interval=(a,b),omega_real_interval=(0.,math.sqrt(max(b,0.)*scale)),
                    omega_imag_interval=(0.,math.sqrt(max(-a,0.)*scale)),growth_time=None,scope="empirical signed interval")
    if b<0:
        return dict(status="UNSTABLE_EMPIRICAL",lambda_interval=(a,b),omega_real_interval=(0.,0.),
            omega_imag_interval=(math.sqrt(-b*scale),math.sqrt(-a*scale)),growth_time=1/math.sqrt(-lam*scale),scope="growing branch; no radiative damping")
    return dict(status="STABLE_EMPIRICAL",lambda_interval=(a,b),omega_real_interval=(math.sqrt(a*scale),math.sqrt(b*scale)),
        omega_imag_interval=(0.,0.),growth_time=None,scope="spherical perfect-fluid gravitational radiation absent by model")
