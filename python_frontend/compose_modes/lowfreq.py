"""G12 smooth-fluid H1,K,W,V chart; G07 dimensionless conventions.
Retains genuine stratification/w^2 stiffness, removes algebraic V cancellation.
"""
import math,ctypes as ct,hashlib
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from .polar import PolarOperator,PolarError,KAPPA,need
from .operators import C_KM
from .material import digest
from .spectrum import StellarMatching

def low_coefficients(ell,w,Hc,q,chi_eq,y):
    """x dy/dx and reconstructed H0,X/Hc. q uses the exact G07 layout."""
    x,u,e,p,phi,la,gx,gp,L,chi=q
    H=e+p;A=math.exp(2*phi);B=math.exp(2*la);bl=math.exp(la)
    n=(ell-1)*(ell+2)/2;J=ell*(ell+1);g=x*gx;w2=w*w
    H1,K,W,V=y
    den=n+3*u-4*math.pi*x*x*e
    need(den>0 and H>0 and 0<chi<=1 and 0<chi_eq<=1,"low chart denominator/response")
    qm=u+4*math.pi*x*x*p
    h0=(- (J*qm/2-w2*x*x/(A*B))*H1+
        (n-w2*x*x/A-B*qm*(3*u-1+4*math.pi*x*x*p))*K+
        KAPPA*x*x*H*(gx/bl*W+w2/A*V))/den
    U=w2/A*V+gx/bl*W+h0/2
    X=H*math.exp(phi)*U
    # Schwarzschild discriminant: p'/(H chi)-e'/H.
    # Difference-of-responses, not numerical differentiation/cancellation.
    b=g*(chi-chi_eq)/(chi*chi_eq)
    if w2==0:
        need(chi==chi_eq,"ZERO_FREQUENCY_STRATIFIED_CONSTRAINT")
        buoy=0.
    else:buoy=x*A*b/(2*w2)*(h0+2*gx/bl*W)
    f1=-(ell+1+2*u*B+4*math.pi*x*x*B*(p-e))*H1+B*(h0+K-2*KAPPA*H*V)
    f2=h0+J*H1/2-(ell+1-x*g)*K-KAPPA*H*bl*W
    f3=-(ell+1)*W+bl*(x*x*(U/chi+h0/2+K)-J*V)
    f4=(x*b+2*x*g-ell)*V+buoy+x*x*H1-bl*W
    return np.array([f1,f2,f3,f4]),h0,X/Hc

class NativeLowFrequencyKernel:
    def __init__(self,path):
        p=Path(path).resolve();need(p.is_file(),"BLOCKED_ENV native low-frequency")
        self.sha256=hashlib.sha256(p.read_bytes()).hexdigest();self.lib=ct.CDLL(str(p))
        arr=np.ctypeslib.ndpointer(dtype=np.float64,flags=("C_CONTIGUOUS","ALIGNED"))
        f=self.lib.gr_polar_lowfreq_rhs
        f.argtypes=[ct.c_int]+[ct.c_double]*4+[arr]*5+[ct.POINTER(ct.c_int)]
        f.restype=None
    def rhs(self,ell,w,Hc,q,chi_eq,y):
        a=np.zeros(6);b=np.zeros(6);s=ct.c_int(-1)
        y=np.asarray(y,complex)
        self.lib.gr_polar_lowfreq_rhs(ell,w.real,w.imag,Hc,chi_eq,np.ascontiguousarray(q,float),
             np.ascontiguousarray(y.real),np.ascontiguousarray(y.imag),a,b,ct.byref(s))
        need(s.value==0,"native low-frequency rejected")
        z=a+1j*b
        return z[:4],z[4],z[5]

class LowFrequencyPolar(PolarOperator):
    def __init__(self,background,closure,ell,*,native=None,low_native=None):
        super().__init__(background,closure,ell,native=native)
        need(low_native is None or isinstance(low_native,NativeLowFrequencyKernel),"low kernel type")
        self.low_native=low_native
        self.identity=digest(dict(predecessor=self.identity,source=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),low_native=None if low_native is None else low_native.sha256))
    def w_low(self,omega):
        w=complex(omega)*self.R/C_KM
        need(np.isfinite(w) and np.isfinite(w*w) and (w==0 or w*w!=0),"invalid frequency")
        return w
    def low_scaled(self,q,w,y,*,use_native=True):
        a=self.q(q) if q.r_km>0 else self.q_center()
        need(q.chi_eq is not None and q.chi_eq>0,"equilibrium derivative required")
        y=np.asarray(y,complex);need(y.shape[0]==4 and np.isfinite(y).all(),"low state")
        if w==0:need(a[-1]==q.chi_eq,"ZERO_FREQUENCY_STRATIFIED_CONSTRAINT")
        self.operator_evaluations+=1 if y.ndim==1 else y.shape[1]
        if self.low_native is not None and use_native and a[0]>0:
            if y.ndim==1:return self.low_native.rhs(self.ell,w,self.Hc,a,q.chi_eq,y)
            z=[self.low_native.rhs(self.ell,w,self.Hc,a,q.chi_eq,y[:,i]) for i in range(y.shape[1])]
            return np.column_stack([r[0] for r in z]),np.array([r[1] for r in z]),np.array([r[2] for r in z])
        return low_coefficients(self.ell,w,self.Hc,a,q.chi_eq,y)
    def low_to_ld(self,q,omega,y):
        _,_,X=self.low_scaled(q,self.w_low(omega),y)
        a=np.array(y,complex,copy=True);a[3]=X;return a
    def ld_to_low(self,q,omega,y):
        w=self.frequency(omega);_,_,V=self._scaled(self.q(q),w,np.asarray(y,complex))
        a=np.array(y,complex,copy=True);a[3]=V;return a
    def bulk_low(self,q,omega,y):
        w=self.w_low(omega);need(0<q.r_km<self.R,"bulk point only")
        f,H0,X=self.low_scaled(q,w,y)
        need(np.isfinite(f).all() and np.isfinite(H0) and np.isfinite(X),"NUMERICALLY_UNRESOLVED low chart")
        a=np.array(y,complex,copy=True);a[3]=X
        x=q.r_km/self.R
        return dict(rhs=f/q.r_km,H0=H0,V=y[3],ld_state=a,
           DeltaP=-x**self.ell*math.exp(-q.Phi)*self.Hc*X/self.R**2,
           status="BAROTROPIC_FINITE_DISPLACEMENT_LIMIT" if w==0 else "FINITE_FREQUENCY_LOW_CHART")
    def low_center_basis(self,omega,r0,order=2):
        w=self.w_low(omega);x=r0/self.R;need(0<x<=.03 and order in (0,2),"center cut")
        c=self.background.state_at_radius(0.);l=self.ell
        b=np.array([[2/(l+1),2*KAPPA*self.Hc/(l*(l+1))],[1,0],[0,1],[0,-1/l]],complex)
        E=np.eye(4,dtype=complex);A0=self.low_scaled(c,w,E,use_native=False)[0]
        need(np.linalg.norm(A0@b)<1e-9*max(1.,np.linalg.norm(A0)*np.linalg.norm(b)),"center leading constraint")
        if order==0:return b
        xs=np.array([.004,.007,.01])
        data=[]
        for t in xs:
            q=self.background.state_at_radius(float(t*self.R))
            data.append((self.low_scaled(q,w,E,use_native=False)[0]-A0)/(t*t))
        A2=np.linalg.solve(np.vander(xs*xs,3,increasing=True),np.array(data).reshape(3,16))[0].reshape(4,4)
        b2=np.linalg.solve(2*E-A0,A2@b)
        need(np.linalg.norm(x*x*b2)<.25*np.linalg.norm(b),"NUMERICALLY_UNRESOLVED center cut under-resolves low g")
        return b+x*x*b2
    def propagate_low(self,omega,hi,hm,initial,*,rtol=1e-9,step=.025,budget=200000):
        """Propagate within one smooth phase, no exact surface or jump."""
        w=self.w_low(omega);b=self.background;shape=initial.shape;start=self.operator_evaluations
        need(not b.crossings and 0<hm<hi<b.central_h,"phase-local bulk cut")
        def rhs(h,y):
            need(self.operator_evaluations-start<budget,"RESOURCE_LIMIT low chart")
            q=b.state_at_enthalpy(float(h));a=self.low_scaled(q,w,y.reshape(shape))[0]
            return (-a/(q.r_km*q.dPhi_dr)).reshape(-1)
        s=solve_ivp(rhs,(hi,hm),initial.reshape(-1),method="DOP853",rtol=rtol,atol=rtol*1e-4,
                  max_step=b.central_h*step)
        need(s.success and s.t[-1]==hm and np.isfinite(s.y).all(),"NUMERICALLY_UNRESOLVED low IVP")
        return s.y[:,-1].reshape(shape)

class ConditionedPolarMatching(StellarMatching):
    """Fixed analytic low chart for center; switch to pressure chart at
    fixed enthalpy match. Outer LD surface basis retained. No adaptive
    state-dependent switching inside an argument-principle contour."""
    def __init__(self,b,window,*,low_native=None,**kw):
        need(window.parity=="polar","polar window")
        super().__init__(b,window,**kw)
        old=self.inside
        self.inside=LowFrequencyPolar(b,self.closure,window.ell,native=old.native,low_native=low_native)
        self.controls.update(chart="H1_K_W_V_center_to_LD_at_fixed_match",switch_h=self.hm,
           low_native_sha256=None if low_native is None else low_native.sha256,interior_identity=self.inside.identity)
    def _polar_frames(self,omega):
        p=self.inside;b=self.b;w=p.frequency(omega)
        inn=p.low_center_basis(omega,self.center*self.R)@self.basis_change
        I=p.propagate_low(omega,self.hi,self.hm,inn,rtol=self.rtol,step=self.step,
                    budget=max(1,self.max_operator-self._used()))
        I=p.low_to_ld(b.state_at_enthalpy(self.hm),omega,I)
        out,raw=p._surface_basis(omega,self.hs,1)
        shape=out.shape
        def rhs(h,y):
            self._cap()
            q=b.state_at_enthalpy(float(h));qv=p.q(q)
            f=p._scaled(qv,w,y.reshape(shape))[0]
            return (-f/(qv[0]*qv[0]*qv[6])).reshape(-1)
        s=solve_ivp(rhs,(self.hs,self.hm),out.reshape(-1),method="DOP853",rtol=self.rtol,atol=self.rtol*1e-4,max_step=b.central_h*self.step)
        need(s.success and s.t[-1]==self.hm,"NUMERICALLY_UNRESOLVED LD outer")
        S=np.column_stack([p.surface_state_to_master(raw[:,j],omega) for j in range(3)])
        return I,s.y[:,-1].reshape(shape),S

class AllVPolarMatching(ConditionedPolarMatching):
    """Smooth n=1-like vanishing-density endpoint only. Use V itself
    as third free surface coordinate, not V=(large cancellation)/w^2.
    Frame degenerates at w=0, which is excluded from spectral counts.
    """
    def __init__(self,b,window,**kw):
        super().__init__(b,window,**kw)
        self.controls.update(chart="H1_K_W_V_both_frames",surface_frame="H1_K_V",zero_excluded=True)
    def surface_basis_V(self,omega):
        p=self.inside;b=self.b;w=p.frequency(omega);l=p.ell;J=l*(l+1);n=(l-1)*(l+2)/2
        C=b.compactness;f=1-2*C;B=1/f;g=C/f;bl=math.sqrt(B);phi=b.Phi_s
        h1,K,V=np.eye(3,dtype=complex)
        h0=(-(n+1)*C*h1+w*w*h1+(n-w*w/f-B*C*(3*C-1))*K)/(n+3*C)
        W=-bl/g*(w*w/f*V+h0/2)
        raw=np.vstack([h1,K,W,np.zeros(3)])
        # Leading pressure slope at the regular endpoint (G07).
        grav=(-2*g*g-2*g+g*g-2*g)/bl
        F=(1-g)*h0/2+(w*w/f+J/2)*h1/2+(3*g-1)*K/2-J*g*V-(w*w*bl/f-grav)*W
        dW=-(l+1)*W+bl*(-F/(2*g)-J*V+h0/2+K)
        dV=(2*g-l)*V+h1-bl*W
        dmetric=p.vacuum_matrix(1.,omega)@raw[:2]
        q=b.state_at_enthalpy(self.hs);delta=1-q.r_km/p.R
        low=np.vstack([h1,K,W,V])-delta*np.vstack([dmetric,dW,dV])
        return low,raw
    def _polar_frames(self,omega):
        p=self.inside;b=self.b;w=p.frequency(omega)
        inn=p.low_center_basis(omega,self.center*self.R)@self.basis_change
        I=p.propagate_low(omega,self.hi,self.hm,inn,rtol=self.rtol,step=self.step,
            budget=max(1,self.max_operator-self._used()))
        out,raw=self.surface_basis_V(omega);shape=out.shape
        def rhs(h,y):
            self._cap()
            q=b.state_at_enthalpy(float(h));f=p.low_scaled(q,w,y.reshape(shape))[0]
            return (-f/(q.r_km*q.dPhi_dr)).reshape(-1)
        s=solve_ivp(rhs,(self.hs,self.hm),out.reshape(-1),method="DOP853",rtol=self.rtol,
                    atol=self.rtol*1e-4,max_step=b.central_h*self.step)
        need(s.success and s.t[-1]==self.hm and np.isfinite(s.y).all(),"NUMERICALLY_UNRESOLVED low outer")
        S=np.column_stack([p.surface_state_to_master(raw[:,j],omega) for j in range(3)])
        return I,s.y[:,-1].reshape(shape),S

def zero_frequency_local_constraints(op,q,y):
    """Bounded-displacement static limit; not stationary velocity kernel.
    For stratification, the singular Euler equation imposes a constraint,
    not a regular evolution law for arbitrary V at w=0.
    """
    a=op.q(q);x,u,e,p,phi,la,gx,gp,L,chi=a;ce=q.chi_eq
    need(ce is not None and ce>0,"equilibrium response")
    # Reconstruct H0 and X at w=0 without attempting singular V evolution.
    b=a.copy();b[-1]=ce
    _,h0,X=low_coefficients(op.ell,0.,op.Hc,b,ce,np.asarray(y,complex))
    discriminant=x*gx*(chi-ce)/(chi*ce)
    W=y[2];c=discriminant*(h0+2*gx*math.exp(-la)*W)
    return dict(kind="BOUNDED_DISPLACEMENT_ZERO_FREQUENCY_CONSTRAINT",
        discriminant=discriminant,constraint=c,H0=h0,Xs=X,
        delta_p=-x**op.ell*(e+p)*h0/(2*op.R**2),
        Delta_p=-x**op.ell*math.exp(-phi)*op.Hc*X/op.R**2,
        global_stationary_kernel="UNRESOLVED_NULLSPACE",finite_frequency_root=False)
