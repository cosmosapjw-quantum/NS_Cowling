"""Finite disk contour counts; numerical evidence, never interval certification."""
from dataclasses import dataclass
import math
import numpy as np

class CountError(ValueError):pass
def need(ok,msg):
    if not ok:raise CountError(msg)

@dataclass(frozen=True)
class SpectralWindow:
    center:complex
    radius:float
    ell:int=2
    parity:str="axial"
    sheet:str="retarded_right_upper_ray"
    exclusions:tuple=()
    def __post_init__(self):
        need(np.isfinite(self.center) and math.isfinite(self.radius) and self.radius>0,"finite disk")
        need(type(self.ell) is int and self.ell>=2 and self.parity in ("axial","polar"),"radiative sector")
        need(self.sheet in ("retarded_right_upper_ray","entire_fixture"),"sheet")
        if self.sheet!="entire_fixture":
            need(self.center.real-self.radius>0 and abs(self.center)-self.radius>=1e-4
                 and abs(self.center)+self.radius<=5,"BRANCH_OR_ZERO_EXCLUSION")
        need(not any(abs(z-self.center)<=self.radius for z in self.exclusions),"EXCLUDED_POINT")
    def contains(self,z):
        return abs(z-self.center)<self.radius
    def record(self):
        return dict(center=complex(self.center),radius=self.radius,ell=self.ell,parity=self.parity,
                    sheet=self.sheet,exclusions=self.exclusions,coordinate="k=omega M/c" if self.sheet!="entire_fixture" else "fixture_z")

@dataclass(frozen=True)
class Pole:
    position:complex
    order:int
    def __post_init__(self):
        need(np.isfinite(self.position) and type(self.order) is int and self.order>0,"actual net pole order")

class Evaluator:
    def __init__(self,fun,budget):
        need(type(budget) is int and budget>0,"budget")
        self.fun=fun;self.budget=budget;self.cache={};self.calls=0
    def __call__(self,z):
        z=complex(z)
        if z not in self.cache:
            need(self.calls<self.budget,"RESOURCE_LIMIT frequency evaluations")
            self.calls+=1
            v=complex(self.fun(z))
            need(np.isfinite(v),"NONFINITE_DETERMINANT")
            self.cache[z]=v
        return self.cache[z]

def nodes(window,n):
    # exact reuse of nested nodes in binary64 (j/n is dyadic)
    t=2*np.pi*np.arange(n)/n
    return window.center+window.radius*np.exp(1j*t)

def root_count(fun,window,pole_registry=(),*,n=8,analytic=True,budget=512,phase_limit=2.5,boundary_tol=1e-9):
    """Winding of raw determinant, known actual net poles corrected.
    Pole registry must be complete on the disk; caller's analytic contract.
    Discrete phase steps can alias; this is a numerical stability test only.
    """
    need(analytic is True,"analytic determinant contract required")
    need(type(n) is int and n>=4 and n<=256 and n&(n-1)==0,"dyadic count resolution")
    need(0<phase_limit<math.pi and 0<boundary_tol<1e-3,"count controls")
    poles=tuple(pole_registry)
    need(all(isinstance(p,Pole) for p in poles),"typed net pole registry")
    need(len({p.position for p in poles})==len(poles),"duplicate pole registry")
    if any(abs(abs(p.position-window.center)-window.radius)<=boundary_tol*window.radius for p in poles):
        return dict(status="BOUNDARY_OR_UNRESOLVED",reason="pole on contour",window=window.record(),levels=[])
    inside=sum(p.order for p in poles if window.contains(p.position))
    ev=fun if isinstance(fun,Evaluator) else Evaluator(fun,budget)
    levels=[]
    try:
        for N in (n,2*n,4*n):
            z=nodes(window,N);v=np.array([ev(t) for t in z])
            scale=max(abs(v))
            if scale==0 or min(abs(v))<=boundary_tol*scale:
                return dict(status="BOUNDARY_OR_UNRESOLVED",reason="small sampled determinant",window=window.record(),levels=levels,points=z,values=v)
            u=v/abs(v);ph=np.angle(np.roll(u,-1)*u.conj());w=float(sum(ph)/(2*np.pi))
            levels.append(dict(N=N,winding=w,nearest=int(round(w)),max_phase=float(max(abs(ph))),
                boundary_ratio=float(min(abs(v))/scale),points=z,values=v))
        counts=[a["nearest"] for a in levels]
        stable=len(set(counts))==1 and all(abs(a["winding"]-a["nearest"])<1e-8 and a["max_phase"]<phase_limit for a in levels)
        # A perfectly aliased z^m can be constant on all dyadic grids.
        # Probe non-dyadic interior locations of two intervals on the
        # finest contour. This detects specific aliases, not all possible
        # hidden windings of arbitrary holomorphic functions.
        N=levels[-1]["N"];v=levels[-1]["values"];u=v/abs(v)
        ph=np.angle(np.roll(u,-1)*u.conj())
        j0=int(np.argmax(abs(ph)));j1=int(np.argmin(abs(v)))
        if j1==j0:j1=(j0+N//2)%N
        guards=[];frac=(3-math.sqrt(5))/2
        for j in (j0,j1):
            z=window.center+window.radius*np.exp(2j*np.pi*(j+frac)/N)
            y=ev(z)
            if abs(y)<=boundary_tol*max(abs(v)):
                return dict(status="BOUNDARY_OR_UNRESOLVED",reason="small off-grid determinant",window=window.record(),levels=levels,points=[z],values=[y])
            first=float(np.angle((y/abs(y))*u[j].conj()))
            second=float(np.angle(u[(j+1)%N]*(y/abs(y)).conjugate()))
            deviation=abs(float(np.angle(np.exp(1j*(first-frac*ph[j])))))
            ok=max(abs(first),abs(second))<phase_limit and abs(first+second-ph[j])<1e-7 and deviation<.65
            guards.append(dict(point=z,value=y,interval=j,first=first,second=second,phase_deviation=deviation,accepted=bool(ok)))
            stable=stable and ok
        c=counts[-1]+inside
        return dict(status="COUNT_STABLE_NUMERICALLY" if stable and c>=0 else "INCOMPLETE_WINDOW",
            window=window.record(),winding=counts[-1],pole_count=inside,zero_count=c if stable and c>=0 else None,
            levels=levels,off_grid_guards=guards,reason=None if stable and c>=0 else "resolution disagreement/phase alias risk",calls=ev.calls)
    except (CountError,ValueError,ArithmeticError,np.linalg.LinAlgError) as e:
        return dict(status="INCOMPLETE_WINDOW",window=window.record(),reason=str(e),levels=levels,calls=ev.calls)

def beyn_moments(matrix,window,*,N=32,rank=1):
    """Independent resolvent locator under Beyn rank hypotheses.
    No assertion of multiplicity/completeness from numerical rank alone.
    """
    need(type(N) is int and 4<=N<=1024,"finite moment quadrature")
    z=nodes(window,N);w=(z-window.center)/N
    inv=[np.linalg.inv(np.asarray(matrix(t),complex)) for t in z]
    A0=sum(a*b for a,b in zip(w,inv))
    A1=sum(a*(t-window.center)*b for a,t,b in zip(w,z,inv))
    U,S,Vh=np.linalg.svd(A0)
    need(type(rank) is int and 1<=rank<=len(S) and S[rank-1]>1e-12*S[0],"UNRESOLVED_MOMENT_RANK")
    B=U[:,:rank].conj().T@A1@Vh[:rank].conj().T@np.diag(1/S[:rank])
    return dict(roots=np.linalg.eigvals(B)+window.center,singular_values=S,rank_assumed=rank,N=N)
