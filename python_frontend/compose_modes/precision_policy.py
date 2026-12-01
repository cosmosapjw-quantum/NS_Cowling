"""Explicit finite refinement and damping-error contracts.
Empirical indicators are not certified intervals; never infer absence
of a physical mode from an unresolved computation.
"""
from dataclasses import dataclass
import math
import numpy as np
from .operators import C_KM

class ConditioningError(ValueError):pass
def need(ok,msg):
    if not ok:raise ConditioningError(msg)

@dataclass(frozen=True)
class ConditioningPolicy:
    low_w:float=.35
    high_w:float=12.
    precision_ladder:tuple=(16,40,70)
    phase_resolution:float=math.pi/8
    max_cells:int=256
    max_order:int=12
    ell_max:int=4
    rank_floor:float=1e-11
    def __post_init__(self):
        need(0<self.low_w<self.high_w and 0<self.phase_resolution<math.pi and
             1<=self.max_cells<=1024 and 1<=self.max_order<=20 and 2<=self.ell_max<=20 and
             0<self.rank_floor<1e-3,"policy limits")
        need(len(self.precision_ladder)>=2 and len(self.precision_ladder)<=5 and
             all(type(d) is int and 16<=d<=200 for d in self.precision_ladder) and
             all(a<b for a,b in zip(self.precision_ladder,self.precision_ladder[1:])),"finite precision ladder")
    def choose_chart(self,omega,background):
        need(np.isfinite(complex(omega)),"finite frequency required")
        w=abs(complex(omega))*background.radius_km/C_KM
        need(math.isfinite(w),"finite frequency scale required")
        if w==0:return "ZERO_FREQUENCY_CONSTRAINT_SEPARATE"
        if w<=self.low_w:return "PHASE_LOCAL_LOW_V_CHART"
        if w>=self.high_w:return "PHASE_RESOLVED_SCALED_SHOOTING"
        return "LD85"

def choose_chart(omega,background,policy=ConditioningPolicy()):
    return policy.choose_chart(omega,background)

def phase_mesh(w,max_rate,a,b,policy=ConditioningPolicy()):
    need(np.isfinite(w) and math.isfinite(max_rate) and max_rate>0 and 0<=a<b,"phase controls")
    n=max(1,math.ceil(abs(w)*max_rate*(b-a)/policy.phase_resolution))
    if n>policy.max_cells:
        return dict(status="NUMERICALLY_UNRESOLVED",reason="PHASE_CELL_CAP",required_cells=n,cells=None)
    return dict(status="RESOLUTION_PLANNED",required_cells=n,cells=np.linspace(a,b,n+1),
                phase_per_cell=abs(w)*max_rate*(b-a)/n,
                scope="characteristic phase scale on supplied rate bound; turning points require refinement")

def scaled_columns(A,policy=ConditioningPolicy()):
    A=np.asarray(A,complex);need(A.ndim==2 and np.isfinite(A).all(),"finite matrix")
    a=np.maximum(np.max(abs(A.real),axis=0),np.max(abs(A.imag),axis=0))
    if np.any(a==0):return dict(status="NUMERICALLY_UNRESOLVED",reason="ZERO_COLUMN")
    B=A.real/a+1j*(A.imag/a)
    norms=np.linalg.norm(B,axis=0);scale=a*norms
    if not np.isfinite(scale).all():return dict(status="NUMERICALLY_UNRESOLVED",reason="COLUMN_SCALE_OVERFLOW")
    B=B/norms;s=np.linalg.svd(B,compute_uv=False)
    ratio=float(s[-1]/s[0]) if s[0]>0 else 0.
    return dict(status="RANK_RESOLVED_NUMERICALLY" if ratio>policy.rank_floor else "NUMERICALLY_UNRESOLVED",
                matrix=B,column_scale=scale,singular_values=s,relative_singular_value=ratio,
                scope="diagnostic column equilibration; not a holomorphic determinant")

@dataclass(frozen=True)
class DampingEstimate:
    value:float
    bound:float|None
    status:str
    time_seconds:float|None
    sign_interval:tuple|None
    time_interval:tuple|None
    contributions:dict
    reason:str
    scope:str="empirical u=sum indicators; sign/time intervals use 5u, not rigorous bounds"

def damping_estimate(omega,contributions,*,absence_reason=None):
    z=complex(omega);need(np.isfinite(z),"finite omega")
    if absence_reason is not None:
        need(absence_reason in ("spherical_radial_gravitational_radiation","stationary_nonradiating_current")
             and z.imag==0 and not contributions,"explicit model absence contract")
        return DampingEstimate(0.,0.,"ABSENT_BY_MODEL",None,(0.,0.),None,{},absence_reason,"model statement only")
    need(bool(contributions) and all(isinstance(k,str) and math.isfinite(v) and v>=0 for k,v in contributions.items()),"nonnegative empirical contributions")
    u=math.fsum(contributions.values());need(u>0,"nonzero error estimate required")
    v=z.imag;a=v-5*u;b=v+5*u
    if abs(v)<=5*u:
        return DampingEstimate(v,u,"DAMPING_UNRESOLVED",None,(a,b),None,dict(contributions),
            "abs(Im omega)<=5*u; sign not promoted")
    t=1/abs(v);lo=1/(abs(v)+5*u);hi=1/(abs(v)-5*u)
    return DampingEstimate(v,u,"DAMPING_RESOLVED_EMPIRICAL" if v<0 else "GROWTH_RESOLVED_EMPIRICAL",
         t,(a,b),(lo,hi),dict(contributions),"resolved against supplied error indicators")

def solve_with_error_budget(problem,*,target_real,target_imag,policy=ConditioningPolicy()):
    """problem(digits) must return actual computed omega and error components.
    A failed attempt consumes one rung; no silent tolerance relaxation."""
    need(target_real>0 and target_imag>0,"positive targets")
    rows=[]
    for d in policy.precision_ladder:
        try:
            a=problem(d);z=complex(a["omega"])
            need(np.isfinite(z),"nonfinite solution")
            er=float(a["real_error"]);ei=dict(a["imag_errors"])
            need(math.isfinite(er) and er>=0,"real error")
            de=damping_estimate(z,ei)
            rows.append(dict(digits=d,result=a,damping=de))
            if er<=target_real and de.bound<=target_imag and de.time_seconds is not None:
                return dict(status="RESOLVED_EMPIRICALLY",attempts=rows,omega=z,damping=de)
        except (ValueError,ArithmeticError,np.linalg.LinAlgError) as e:
            rows.append(dict(digits=d,status="NUMERICALLY_UNRESOLVED",reason=str(e)))
    return dict(status="NUMERICALLY_UNRESOLVED",reason="PRECISION_LADDER_EXHAUSTED",attempts=rows)
