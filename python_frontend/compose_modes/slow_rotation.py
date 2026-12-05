"""Hartle slow uniform rotation through O(Omega^2), fixed central density.

Lengths km, time coordinate ct in km, geometric mass km. Internal IVP
x=r/R, alpha=Omega R/c; coefficients solved for alpha=1 then scaled.
Only smooth, zero-density vacuum surface barotropes are supported.
"""
from dataclasses import dataclass
import ctypes as ct
from pathlib import Path
import math, hashlib
import numpy as np
from scipy.integrate import solve_ivp,quad
from .operators import C_KM
from .background import Background
from compose_cowling._run_io import digest_obj,digest

PI=math.pi
GAUGE="hartle_eulerian_areal_monopole_asymptotic_time"
class RotationError(ValueError):pass
def need(ok,msg):
    if not ok:raise RotationError(msg)
def finite(x):return type(x) in (float,int) and math.isfinite(x)

def point_rhs(x,q,y):
    """Dimensionless point equations; q=(m/R,eR²,pR²,Phi,Phi_x,de/dh R²)."""
    u,e,p,phi,g,de=q;w,d,m0,p0,hp,vp,hh,vh=y
    f=1-2*u/x;H=e+p;j2=math.exp(-2*phi)*f
    l=-4*PI*x*H/f;dj2=2*l*j2
    s=x**4*j2*d*d/6-x**3*dj2*w*w/3
    B=1/(2*(x-2*u)*g)
    a=-2*g+x*B*(8*PI*H-4*u/x**3)
    c=-4*B/x
    src=(x*g-B)*x**3*j2*d*d/6-(x*g+B)*x*x*dj2*w*w/3
    dm=4*PI*x*x*de*p0+x**4*j2*d*d/12-x**3*dj2*w*w/3
    dp=-m0*(1+8*PI*x*x*p)/(x-2*u)**2-4*PI*H*x*x*p0/(x-2*u)+x**4*j2*d*d/(12*(x-2*u))+math.exp(-2*phi)*(2*x*w*w+2*x*x*w*d-2*g*x*x*w*w)/3
    return np.array([d,-(4/x+l)*d-4*l*w/x,dm,dp,a*hp+c*vp+src,-2*g*hp+(1/x+g)*s,a*hh+c*vh,-2*g*hh])

class NativeRotationKernel:
    def __init__(self,path):
        p=Path(path).resolve();need(p.is_file(),"BLOCKED_ENV native rotation")
        self.sha256=digest(p);self.lib=ct.CDLL(str(p))
        ar=np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags="C_CONTIGUOUS")
        self.lib.gr_slow_rotation_rhs.argtypes=[ct.c_double,ar,ar,ar,ct.POINTER(ct.c_int)]
        self.lib.gr_slow_rotation_rhs.restype=None
    def rhs(self,x,q,y):
        out=np.empty(8);status=ct.c_int()
        self.lib.gr_slow_rotation_rhs(x,np.ascontiguousarray(q,dtype=float),np.ascontiguousarray(y,dtype=float),out,ct.byref(status))
        need(status.value==0,"NUMERICAL_UNRESOLVED native rotation RHS");return out

def vacuum_basis(x,C):
    # Q_2(z)=sum_{n>=1}2n/[(2n+1)(2n+3)] z^(-2n-1).
    # Scaled by z_R^3 to avoid loss of quadrupole column in weak field.
    z=x/C-1.;zr=1/C-1.;iz=1/z
    need(z>1,"vacuum radius")
    h=v=0.
    for n in range(1,257):
        k=2*n+1
        a=2*n/(k*(k+2))*(zr/z)**3*iz**(k-3)
        h+=k*(k+1)*a*(1-iz**2);v+=2*k*a*iz
        if n>6 and abs(a)<1e-17*max(abs(h),1e-300):break
    else:raise RotationError("NUMERICAL_UNRESOLVED vacuum Legendre series")
    return np.array([h,v])

def vacuum_hv(x,C,I,Kscaled):
    return np.array([I*I*(1/(C*x**3)+1/x**4),-I*I/x**4])+Kscaled*vacuum_basis(x,C)

def q_at(b,x):
    R=b.radius_km
    q=b.state_at_enthalpy(0.) if x==1. else b.state_at_radius(x*R)
    # de/dh rather than 0/0 H/chi at a vanishing density surface.
    eos=b.eos.point(q.h)
    need(eos.de_dh is not None and math.isfinite(eos.de_dh),"SURFACE_OR_INTERFACE unsupported derivative")
    return np.array([q.m_geom_km/R,q.epsilon*R**2,q.pressure*R**2,q.Phi,q.dPhi_dr*R,eos.de_dh*R**2])

@dataclass(frozen=True)
class RotationCoefficients:
    tov:Background
    dense:object
    x0:float
    initial:np.ndarray
    normalizer:float
    beta:float
    inertia:float
    inertia_integral:float
    exterior_coefficients:tuple
    matching:dict
    evaluations:int
    controls:dict
    identity:str
    def raw(self,x):
        if x>=self.x0:return self.dense(x)
        # Regular center expansion from coefficients, not an extrapolated IVP.
        f=x/self.x0
        powers=np.array([0,1,5,2,2,4,2,4])
        a=self.initial*f**powers
        a[0]=1+(self.initial[0]-1)*f*f
        return a
    def fields(self,x,side="interior"):
        C=self.tov.compactness;I=self.inertia;dM,K,hc=self.exterior_coefficients
        if side=="exterior":
            w=1-2*I/x**3;d=6*I/x**4;m0=dM-I**2/x**3;h0=-m0/(x-2*C)
            h2,v2=vacuum_hv(x,C,I,K);k2=v2-h2
            m2=(x-2*C)*(-h2+x**4*d*d/6)
            return dict(w=w,d=d,m0=m0,h0=h0,h2=h2,k2=k2,m2=m2,p0=0.,p2=0.,xi0=0.,xi2=0.)
        y=self.raw(x);s=self.normalizer;w,d=y[:2]/s;m0,p0=y[2:4]/s**2
        h2,v2=y[4:6]/s**2+self.beta*y[6:8];k2=v2-h2
        u,e,p,phi,g,de=q_at(self.tov,x) if x else q_at(self.tov,0.)
        A=x*x*math.exp(-2*phi)*w*w/3
        h0=hc-p0+A;p2=-h2-A
        if x:
            j2=math.exp(-2*phi)*(1-2*u/x);dj2=-8*PI*x*(e+p)*j2/(1-2*u/x)
            m2=(x-2*u)*(-h2-x**3*dj2*w*w/3+x**4*j2*d*d/6)
            xi0=p0/g;xi2=p2/g
        else:m2=xi0=xi2=0.
        return dict(w=w,d=d,m0=m0,h0=h0,h2=h2,k2=k2,m2=m2,p0=p0,p2=p2,xi0=xi0,xi2=xi2)
    def at_spin(self,omega_rad_s,*,expansion_order=2,gauge_id=GAUGE,sequence_constraint="fixed_central_density",omega_unit="rad/s",rotation_tolerance=.002):
        return SlowRotationBackground(self,omega_rad_s,expansion_order,gauge_id,sequence_constraint,omega_unit,rotation_tolerance)

class SlowRotationBackground:
    """Immutable TOV association; no mutation of the existing spherical type."""
    @staticmethod
    def solve(tov,*,center_fraction=.001,rtol=2e-10,step=.025,native=None,max_evaluations=200000):
        need(isinstance(tov,Background) and tov.vacuum_matched and not tov.crossings and tov.surface_h==0.,"SURFACE_OR_INTERFACE explicit smooth vacuum model required")
        need(tov.eos.kind in ("kr_energy_polytrope","analytic","laf_rest_mass_polytrope"),"SURFACE_OR_INTERFACE unsupported EOS")
        s=tov.state_at_enthalpy(0.);need(s.epsilon==0. and s.pressure==0. and tov.eos.point(0.).de_dh is not None,"SURFACE_OR_INTERFACE finite density/derivative")
        need(1e-5<=center_fraction<=.02 and 1e-13<=rtol<=1e-5 and .001<=step<=.1 and type(max_evaluations) is int and 0<max_evaluations<=200000,"controls")
        need(native is None or isinstance(native,NativeRotationKernel),"explicit native kernel")
        R=tov.radius_km;C=tov.compactness;x=center_fraction
        q=q_at(tov,0.);u,e,p,phi,g,de=q;H=e+p;g1=4*PI*(e/3+p);jc2=math.exp(-2*phi)
        a=8*PI*H/5;p02=jc2/3;m05=(4*PI*de*p02+8*PI*H*jc2/3)/5
        initial=np.array([1+a*x*x,2*a*x,m05*x**5,p02*x*x,0.,2*PI*H*jc2*x**4/3,x*x,-g1*x**4/2])
        n=0
        def rhs(x,y):
            nonlocal n
            n+=1;need(n<=max_evaluations,"RESOURCE_LIMIT rotation")
            q=q_at(tov,min(1.,float(x)))
            return point_rhs(x,q,y) if native is None else native.rhs(x,q,y)
        sol=solve_ivp(rhs,(x,1.),initial,method="DOP853",rtol=rtol,atol=rtol*1e-5,max_step=step,dense_output=True)
        need(sol.success and sol.t[-1]==1.,"NUMERICAL_UNRESOLVED rotation IVP")
        y=sol.y[:,-1];S=y[0]+y[1]/3;need(S>0,"shooting normalization")
        I=y[1]/(6*S);dM=y[2]/S**2+I*I
        hvp=y[4:6]/S**2;hvh=y[6:8];ex=vacuum_hv(1.,C,I,0.);bas=vacuum_basis(1.,C)
        mat=np.column_stack((hvh,-bas));beta,K=np.linalg.solve(mat,ex-hvp)
        match=hvp+beta*hvh-vacuum_hv(1.,C,I,K)
        h0vac=-(dM-I*I)/(1-2*C);hc=h0vac+y[3]/S**2-math.exp(-2*s.Phi)*(y[0]/S)**2/3
        nq=0
        def integral(x):
            nonlocal nq
            nq+=1;need(n+nq<=max_evaluations,"RESOURCE_LIMIT inertia")
            q=q_at(tov,float(x));u,e,p,phi,g,de=q;w=(sol.sol(x)[0] if x>=center_fraction else 1+a*x*x)/S
            return 8*PI/3*x**4*(e+p)*math.exp(-phi)*w/math.sqrt(1-2*u/x)
        inte,qe=quad(integral,0,1,epsabs=rtol*.1,epsrel=rtol*10,limit=150)
        controls=dict(center_fraction=center_fraction,rtol=rtol,step=step,backend="python_point" if native is None else "fortran_point",
                      native_sha256=None if native is None else native.sha256,ivp_evaluations=n,integral_evaluations=nq,quadrature_indicator=qe,
                      equation_source_sha256=digest(__file__))
        matching=dict(w=float(y[0]/S-(1-2*I)),derivative=float(y[1]/S-6*I),h2=float(match[0]),v2=float(match[1]),
                      h0=float(hc-y[3]/S**2+math.exp(-2*s.Phi)*(y[0]/S)**2/3-h0vac),m0=float(y[2]/S**2-(dM-I*I)))
        ext=(float(dM),float(K),float(hc));ident=digest_obj(dict(tov=tov.identity,controls=controls,exterior=ext,inertia=float(I),gauge=GAUGE))
        return RotationCoefficients(tov,sol.sol,x,initial,float(S),float(beta),float(I),float(inte),ext,matching,n+nq,controls,ident)
    def __init__(self,coeff,omega_rad_s,expansion_order=2,gauge_id=GAUGE,sequence_constraint="fixed_central_density",omega_unit="rad/s",rotation_tolerance=.002):
        need(isinstance(coeff,RotationCoefficients),"coefficient identity")
        need(expansion_order in (0,1,2) and type(expansion_order) is int and gauge_id==GAUGE and sequence_constraint=="fixed_central_density" and omega_unit=="rad/s","unsupported order/gauge/sequence/unit")
        need(finite(omega_rad_s) and finite(rotation_tolerance) and 0<rotation_tolerance<=.01,"rotation controls")
        need(expansion_order!=0 or omega_rad_s==0,"order zero requires zero spin")
        self.coefficients=coeff;self.tov=coeff.tov;self.tov_id=self.tov.identity;self.omega_rad_s=float(omega_rad_s)
        self.expansion_order=expansion_order;self.gauge_id=gauge_id;self.sequence_constraint=sequence_constraint
        R=self.tov.radius_km;C=self.tov.compactness;alpha=omega_rad_s*R/C_KM
        need(math.isfinite(alpha) and abs(alpha)<=math.sqrt(.04*C)*(1+1e-14),"APPROXIMATION_OUT_OF_RANGE")
        self.alpha=alpha;self.eta=alpha**2/C
        # Small-spin indicator is an engineering estimate, not an empirical
        # nonlinear equilibrium error. Domain capped independent of user tolerance.
        a2=alpha**2 if expansion_order==2 else 0.
        self.a2=a2;f=coeff.fields(1.);dM,K,hc=coeff.exterior_coefficients;I=coeff.inertia
        xi0=a2*f["xi0"];xi2=a2*f["xi2"];k2=a2*f["k2"]
        maxcorr=max(abs(a2*dM/C),abs(xi0+xi2),abs(xi0-xi2/2),abs(k2),
                    max(abs(a2*f[k]) for k in ("h0","h2","p0","p2")))
        omitted=self.eta*maxcorr if expansion_order==2 else self.eta
        need(self.eta<=.04+1e-15 and maxcorr<=.05 and omitted<=rotation_tolerance,"APPROXIMATION_OUT_OF_RANGE")
        self.J_geom_km2=alpha*R**2*I;self.mass_geom_km=self.tov.mass_geom_km+a2*R*dM
        self.Q_oblate_geom_km3=a2*R**3*(I*I/C+8/5*K*C**3*(1/C-1)**3)
        self.surface=dict(xi0_km=R*xi0,xi2_km=R*xi2,polar_coordinate_km=R*(1+xi0+xi2),
            equatorial_coordinate_km=R*(1+xi0-xi2/2),equatorial_circumference_radius_km=R*(1+xi0-(xi2+k2)/2),
            meridional_circumference_radius_km=R*(1+xi0+(xi2+k2)/4))
        self.error_budget=dict(truncation=dict(eta=self.eta,estimated_relative_omission=omitted,largest_surface_or_mass_correction=maxcorr,
          status="HEURISTIC_SMALL_SPIN_SCREEN_NOT_2D_CERTIFIED",requested_tolerance=rotation_tolerance,relative_odd_next_order_indicator=self.eta),
          discretization=dict(status="SINGLE_SOLVE_NOT_REFINED",surface_matching=coeff.matching,inertia_integral_relative=abs(coeff.inertia_integral/I-1)),
          unmeasured=["nonlinear_2D_equilibrium_difference","higher_rotation_coefficients"])
        self.identity=digest_obj(dict(coefficients=coeff.identity,omega_rad_s=self.omega_rad_s,expansion_order=expansion_order,gauge=gauge_id,sequence=sequence_constraint,tolerance=rotation_tolerance))
    def evaluate(self,r,theta,derivative_order=0,*,side=None):
        need(finite(r) and finite(theta) and r>=0 and 0<=theta<=PI and derivative_order in (0,1),"coordinates or derivative order")
        R=self.tov.radius_km;x=r/R
        if r==R:need(side in ("interior","exterior"),"SURFACE explicit side")
        if side is None:side="interior" if r<R else "exterior"
        need((side=="interior" and r<=R) or (side=="exterior" and r>=R),"SURFACE chart")
        q=self.tov.state_at_radius(r,side=side if r==R else None);f=self.coefficients.fields(x,side)
        alpha=self.alpha;a2=self.a2;z=math.cos(theta);P=(3*z*z-1)/2;sn=math.sin(theta)**2
        H=f["h0"]+f["h2"]*P;M=f["m0"]+f["m2"]*P;K=f["k2"]*P;dp=f["p0"]+f["p2"]*P
        A=math.exp(2*q.Phi);B=math.exp(2*q.Lambda);fd=alpha*(1-f["w"])/R
        g=np.diag([-A*(1+2*a2*H)+a2*r*r*((1-f["w"])/R)**2*sn,
            B*(1+2*a2*M/(x-2*q.m_geom_km/R)) if x else B,
            r*r*(1+2*a2*K),r*r*sn*(1+2*a2*K)])
        g[0,3]=g[3,0]=-r*r*sn*fd
        e=q.epsilon;p=q.pressure
        if side=="interior":
            de=self.tov.eos.point(q.h).de_dh
            e+=a2*de*dp;p+=a2*(q.epsilon+q.pressure)*dp
        result=dict(metric=g,matter=dict(epsilon_geom_km2=e,pressure_geom_km2=p,coordinate_omega_rad_s=self.omega_rad_s if side=="interior" else None,
                 scope="Eulerian Taylor coefficients on reference domain; displaced thin surface layer not resummed"),
            frame_dragging_rad_s=C_KM*fd,bar_omega_rad_s=self.omega_rad_s*f["w"],bar_omega_dr_rad_s_km=self.omega_rad_s*f["d"]/R,
            order_ledger=dict(expansion_order=self.expansion_order,gauge=self.gauge_id,sequence_constraint=self.sequence_constraint,
                 first_order=["g_tphi","J","bar_omega"] if self.expansion_order>=1 else [],second_order=["diagonal_metric","mass","Q","surface_displacement","matter"] if self.expansion_order==2 else [],coordinates=["ct_km","r_km","theta","phi"],
                 side=side,background_id=self.tov_id,rotation_identity=self.identity),surface=self.surface)
        if derivative_order==1:
            need(r>0 and 0<theta<PI,"derivative chart singular")
            dr=min(R*1e-5,r/4,abs(r-R)/4);dt=min(1e-5,theta/4,(PI-theta)/4)
            need(dr>0,"SURFACE derivative use one-sided limit")
            def g0(r,t):return self.evaluate(r,t)["metric"]
            result["metric_derivatives"]=dict(dr=(g0(r+dr,theta)-g0(r-dr,theta))/(2*dr),dtheta=(g0(r,theta+dt)-g0(r,theta-dt))/(2*dt),
                   method="centered finite difference; derivative step recorded",dr_km=dr,dtheta_step=dt)
        return result
