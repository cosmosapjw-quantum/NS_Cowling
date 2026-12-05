"""Stationary l=1 currents, not finite-frequency eigenvalues.

Geometric units: angular velocity [km^-1], J [km^2].
The axial frame dragging equation is the linear ADM momentum constraint.
"""
from dataclasses import dataclass
import math
import numpy as np
from scipy.integrate import solve_ivp, quad
from .background import Background
from .dipole import DipoleError,need
from .material import digest

@dataclass(frozen=True)
class ZeroFrequencySector:
    kind:str
    constraints:dict
    physical_degeneracy:str
    polar_current_allowed:bool|None
    omega:float=0.
    finite_frequency_root:bool=False

def zero_frequency_sector(background,closure,*,mesh=32,tolerance=1e-10):
    need(isinstance(background,Background) and background.vacuum_matched
         and not background.crossings,"smooth vacuum background required")
    need(closure in ("equilibrated","frozen"),"explicit closure")
    need(type(mesh) is int and 8<=mesh<=256 and 1e-14<=tolerance<=1e-4,"rank controls")
    # LAF (3.29): delta u^r A_r=0 for stationary currents with delta p=delta e=0.
    # Matrix is a sampled LOCAL constraint, never a global physical kernel count.
    arr=[]
    for x in np.linspace(.01,.99,mesh):
        q=background.state_at_radius(float(x*background.radius_km))
        chi=q.chi_eq if closure=="equilibrated" else q.chi_frozen
        need(chi is not None and chi>0 and q.de_dr is not None,"INPUT_UNDERSPECIFIED")
        arr.append((q.de_dr-q.dP_dr/chi)/(q.epsilon+q.pressure)*background.radius_km)
    vals=np.linalg.svd(np.diag(arr),compute_uv=False); rank=int(np.count_nonzero(vals>tolerance))
    allowed=True if rank==0 and closure=="equilibrated" else False if rank==mesh else None
    return ZeroFrequencySector("STATIONARY_CURRENT_CONSTRAINT",dict(
        closure=closure,closure_identity=digest(dict(background=background.identity,closure=closure)),
        sampled_discriminant=arr,singular_values=vals.tolist(),sampled_rank=rank,
        sampled_size=mesh,tolerance=tolerance,axial_current_allowed=True,
        interpretation="local stationary current constraint only; not a global kernel basis"),
        "UNRESOLVED_NULLSPACE",allowed)

@dataclass(frozen=True)
class AxialCurrent:
    kind:str
    omega:float
    angular_momentum:float
    angular_momentum_integral:float
    surface_residual:float
    news_flux:float
    gw_damping_rate:float
    physical_degeneracy:str
    profile:tuple
    background_identity:str
    native_sha256:str|None
    evaluations:int

def solve_stationary_axial(background,coefficients,*,mesh=64,rtol=1e-9,native=None):
    need(isinstance(background,Background) and background.vacuum_matched
         and not background.crossings,"smooth vacuum background required")
    coef=tuple(float(z) for z in coefficients)
    need(1<=len(coef)<=5 and np.isfinite(coef).all() and
         type(mesh) is int and 16<=mesh<=256,"rotation profile controls")
    R=background.radius_km; q0=background.state_at_radius(0.); x0=1e-4
    def omega(x):return sum(c*x**(2*i) for i,c in enumerate(coef))
    count=0
    def integrate(a,source):
        # two exact linear IVPs, central Taylor regularity
        c=16*math.pi*R*R*(q0.epsilon+q0.pressure)*(a-source*omega(0.))/10
        def fun(x,y):
            nonlocal count
            count+=1;need(count<=200000,"RESOURCE_LIMIT")
            x=min(1.,max(x0,float(x)))
            q=background.state_at_radius(x*R,side="interior" if x==1. else None)
            H=q.epsilon+q.pressure; B=math.exp(2*q.Lambda)
            g=R*(q.dPhi_dr+q.dLambda_dr)
            om=source*omega(x)
            if native is not None:
                return native.axial_rhs(x,R,B,H,g,om,*map(float,y))
            return [y[1],-(4/x-g)*y[1]+16*math.pi*R*R*B*H*(y[0]-om)]
        s=solve_ivp(fun,(x0,1.),[a+c*x0*x0,2*c*x0],method="DOP853",rtol=rtol,atol=rtol*1e-6,max_step=1/mesh,dense_output=True)
        need(s.success and s.t[-1]==1.,"axial IVP failure")
        return s
    h=integrate(1.,0.);p=integrate(0.,1.)
    row=lambda y: y[1]+3*y[0]
    need(abs(row(h.y[:,-1]))>1e-12,"UNRESOLVED_NULLSPACE")
    a=-row(p.y[:,-1])/row(h.y[:,-1])
    def y(x):return a*h.sol(max(x0,x))+p.sol(max(x0,x))
    yr=y(1.);J=R**3*yr[0]/2
    def integrand(x):
        q=background.state_at_radius(float(x*R))
        return (q.epsilon+q.pressure)*math.exp(q.Lambda-q.Phi)*(omega(x)-y(x)[0])*x**4
    val=quad(integrand,x0,1.,epsabs=1e-14,epsrel=1e-9)[0]*8*math.pi/3*R**5
    rows=tuple(dict(x=float(x),Omega=omega(x),drag=float(y(x)[0]),drag_x=float(y(x)[1])) for x in np.linspace(x0,1.,mesh+1))
    return AxialCurrent("STATIONARY_AXIAL_CURRENT",0.,float(J),float(val),float(row(yr)),
        0.,0.,"UNRESOLVED_NULLSPACE",rows,background.identity,
        native.sha256 if native else None,count)

def stationary_polar_profile(background,closure,r,coefficients,*,tolerance=1e-10):
    """One smooth finite-basis stationary polar velocity field in the CT chart.
    u,v are coordinate velocities (dx^i/dx^0 coefficients), NOT displacements
    divided by frequency. delta e=delta p=0. No global kernel rank claim.
    """
    need(isinstance(background,Background) and background.vacuum_matched
         and not background.crossings,"smooth vacuum background required")
    need(closure in ("equilibrated","frozen"),"explicit closure")
    R=background.radius_km; x=r/R
    need(0<x<1 and 1<=len(coefficients)<=5,"profile controls")
    q=background.state_at_radius(float(r)); H=q.epsilon+q.pressure
    chi=q.chi_eq if closure=="equilibrated" else q.chi_frozen
    need(chi is not None and chi>0 and q.de_dr is not None,"INPUT_UNDERSPECIFIED")
    coef=np.asarray(coefficients,dtype=float);need(np.isfinite(coef).all(),"profile finite")
    poly=sum(c*x**(2*i) for i,c in enumerate(coef))
    pd=sum(2*i*c*x**(2*i-1) for i,c in enumerate(coef) if i)
    u=(1-x*x)**2*poly; up=((1-x*x)**2*pd-4*x*(1-x*x)*poly)/R
    Hp=q.de_dr+q.dP_dr; g=q.dPhi_dr; L=q.dLambda_dr; B=math.exp(2*q.Lambda)
    discriminant=(q.de_dr-q.dP_dr/chi)/H
    need(abs(discriminant*R)<=tolerance,"BUOYANCY_CONSTRAINT: no general polar current basis for this closure")
    v=(r*up+(2+r*(Hp/H+g+L))*u)/2
    b=-8*math.pi*B*H*r*r*u
    bp=-8*math.pi*B*r*r*(H*up+(Hp+H*(2/r+2*L))*u)
    return dict(r=r,u=float(u),v=float(v),h_tr=float(b),h_tr_prime=float(bp),
      advection_constraint=float(discriminant*u),momentum_residual=float(bp-(L-g)*b+16*math.pi*B*H*r*v))
