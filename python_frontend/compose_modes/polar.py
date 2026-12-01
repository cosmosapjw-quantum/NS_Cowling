"""G07 finite-frequency LD85 polar interior operator, not a QNM solver.

Dimensionless chart: x=r/R, t_geom=ct/R, omega_hat=omega R/c.
e,p multiplied by R^2 (geometric km^-2 input); m divided by R.
H1,K,W,V are dimensionless coefficients after factoring x^ell.
X is the LD pressure coefficient divided by dimensionless central H=e+p.
Use exp(-i omega t), h_tr=+i omega_hat x^(ell+1) H1 Y.
"""
import math
from pathlib import Path
import ctypes as ct
import hashlib
import numpy as np
from scipy.integrate import solve_ivp
from .background import Background
from .operators import C_KM
from .material import digest

KAPPA=8*math.pi
class PolarError(ValueError): pass
def need(ok,msg):
    if not ok:raise PolarError(msg)

class NativePolarKernel:
    """Explicit real/imaginary packed ABI for the complex LD point operator."""
    def __init__(self,path):
        p=Path(path).resolve();need(p.is_file(),"BLOCKED_ENV native polar library")
        self.sha256=hashlib.sha256(p.read_bytes()).hexdigest()
        self.lib=ct.CDLL(str(p))
        ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags=("C_CONTIGUOUS","ALIGNED"))
        f=self.lib.gr_polar_ld_rhs
        f.argtypes=[ct.c_int,ct.c_double,ct.c_double,ct.c_double,ptr,ptr,ptr,ptr,ptr,ct.POINTER(ct.c_int)]
        f.restype=None
        f=self.lib.gr_polar_center_basis
        f.argtypes=[ct.c_int,ct.c_double,ct.c_double,ct.c_double,ct.c_double,ct.c_double,ptr,ptr,ct.POINTER(ct.c_int)]
        f.restype=None
    def rhs(self,ell,w,Hc,q,y):
        # ABI accepts one complex state; the Python wrapper handles columns.
        y=np.asarray(y,dtype=complex)
        re=np.ascontiguousarray(y.real);im=np.ascontiguousarray(y.imag)
        out_r=np.zeros(6);out_i=np.zeros(6);status=ct.c_int(-1)
        self.lib.gr_polar_ld_rhs(ell,w.real,w.imag,Hc,np.ascontiguousarray(q,dtype=float),
            re,im,out_r,out_i,ct.byref(status))
        need(status.value==0,"NUMERICAL_UNRESOLVED native LD RHS")
        z=out_r+1j*out_i
        return z[:4],z[4],z[5]
    def center(self,ell,w,Hc,Phi,g1):
        re=np.zeros(8);im=np.zeros(8);status=ct.c_int(-1)
        self.lib.gr_polar_center_basis(ell,w.real,w.imag,Hc,Phi,g1,re,im,ct.byref(status))
        need(status.value==0,"native center rejected")
        return (re+1j*im).reshape(4,2,order="F")

def coefficients(ell,w,Hc,q,y):
    """Pure algebraic source chart; return x dy/dx, H0, V.
    q=(x,m/x,e,p,Phi,Lambda,g/x,g',L,chi).  All dimensionless.
    x=0 uses regular limiting coefficients (g/x finite).
    """
    x,u,e,p,phi,la,gx,gp,L,chi=q
    H=e+p;A=math.exp(2*phi);B=math.exp(2*la);bl=math.exp(la)
    n=(ell-1)*(ell+2)/2;ll=ell*(ell+1);g=x*gx
    h1,k,W,Xs=y;X=Hc*Xs
    d=3*u+n+4*math.pi*x*x*p
    qmass=u+4*math.pi*x*x*p
    legacy=ll*qmass/2-w*w*x*x/(A*B)
    h0=(KAPPA*x*x*math.exp(-phi)*X-legacy*h1+
        (n-w*w*x*x/A-B*qmass*(3*u-1+4*math.pi*x*x*p))*k)/d
    V=(math.exp(phi)*X/H-gx*math.exp(2*phi-la)*W-A*h0/2)/(w*w)
    f1=-(ell+1+2*u*B+4*math.pi*x*x*B*(p-e))*h1+B*(h0+k-2*KAPPA*H*V)
    f2=h0+ll*h1/2-(ell+1-x*g)*k-KAPPA*H*bl*W
    f3=-(ell+1)*W+bl*(x*x*(math.exp(-phi)*X/(H*chi)+h0/2+k)-ll*V)
    grav=math.exp(-la)*(gp-L*g-2*gx)
    f4=-ell*X+H*math.exp(phi)*((1-x*g)*h0/2+
       (x*x*w*w/A+ll/2)*h1/2+(3*x*g-1)*k/2-ll*gx*V-
       (4*math.pi*H*bl+w*w*bl/A-grav)*W)
    return np.array([f1,f2,f3,f4/Hc]),h0,V

class PolarOperator:
    def __init__(self,background,closure,ell,*,native=None):
        need(isinstance(background,Background) and background.vacuum_matched,"physical G03 vacuum background required")
        need(not background.crossings,"INTERFACE_UNSUPPORTED_G09")
        need(type(ell) is int and 2<=ell<=20,"ell>=2 required; exceptional sectors separate")
        need(closure in ("equilibrated","frozen_composition"),"explicit conservative closure")
        need(native is None or isinstance(native,NativePolarKernel),"explicit native kernel type")
        self.background=background;self.R=background.radius_km;self.ell=ell
        self.closure=closure;self.native=native
        c=background.state_at_radius(0.)
        self.Hc=(c.epsilon+c.pressure)*self.R**2
        self.chi(c);self.evaluations=0;self.operator_evaluations=0
        self.identity=digest(dict(background=background.identity,closure=closure,ell=ell,
            source=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),native=None if native is None else native.sha256))
    def chi(self,q):
        v=q.chi_eq if self.closure=="equilibrated" else q.chi_frozen
        need(v is not None and 0<v<=1,"INPUT_UNDERSPECIFIED positive causal chi_1")
        return v
    def frequency(self,omega):
        z=complex(omega)*self.R/C_KM
        need(np.isfinite(z) and z!=0 and np.isfinite(z*z) and z*z!=0,"ZERO_FREQUENCY_SEPARATE or unrepresentable omega squared")
        return z
    def q(self,q):
        x=q.r_km/self.R;R=self.R
        need(0<x<1 and q.epsilon+q.pressure>0,"smooth bulk point required")
        u=q.m_geom_km/q.r_km;e=q.epsilon*R**2;p=q.pressure*R**2
        g=q.dPhi_dr*R;L=q.dLambda_dr*R;B=math.exp(2*q.Lambda)
        gp=KAPPA*B*p-g*g+g*L-(g-L)/x
        return np.array([x,u,e,p,q.Phi,q.Lambda,g/x,gp,L,self.chi(q)])
    def q_center(self):
        c=self.background.state_at_radius(0.);R=self.R;g1=c.d2Phi_dr2*R**2
        return np.array([0.,0.,c.epsilon*R**2,c.pressure*R**2,c.Phi,0.,g1,g1,0.,self.chi(c)])
    def _scaled(self,q,w,y,*,use_native=True):
        self.operator_evaluations+=1 if y.ndim==1 else y.shape[1]
        if self.native is not None and use_native and q[0]>0:
            if y.ndim==1:return self.native.rhs(self.ell,w,self.Hc,q,y)
            results=[self.native.rhs(self.ell,w,self.Hc,q,y[:,i]) for i in range(y.shape[1])]
            return np.column_stack([v[0] for v in results]),np.array([v[1] for v in results]),np.array([v[2] for v in results])
        return coefficients(self.ell,w,self.Hc,q,y)
    def bulk(self,q,omega,y):
        w=self.frequency(omega);qv=self.q(q);y=np.asarray(y,dtype=complex)
        need(y.shape==(4,) and np.isfinite(y).all(),"LD state shape/value")
        f,h0,v=self._scaled(qv,w,y)
        need(np.all(np.isfinite(f)) and np.isfinite(h0) and np.isfinite(v),"NUMERICAL_UNRESOLVED nonfinite polar coefficients")
        x,u,e,p,phi,la,*_=qv
        n=(self.ell-1)*(self.ell+2)/2
        return dict(rhs=f/x/self.R,H0=h0,V=v,DeltaP=-x**self.ell*math.exp(-phi)*self.Hc*y[3]/self.R**2,
                    h0_denominator=3*u+n+4*math.pi*x*x*p,
                    legacy_coefficient=self.ell*(self.ell+1)/2*(u+4*math.pi*x*x*p)-w*w*x*x*math.exp(-2*(phi+la)))
    def legacy_pole_omega(self,q):
        x,u,e,p,phi,la,*_=self.q(q)
        return math.sqrt(self.ell*(self.ell+1)/2*(u+4*math.pi*x*x*p)*math.exp(2*(phi+la))/x**2)*C_KM/self.R
    def matrix(self,q,omega):
        w=self.frequency(omega);a=self.q(q)
        return self._scaled(a,w,np.eye(4,dtype=complex))[0]/a[0]/self.R
    def center_coefficients(self,omega,order=2):
        """Regular Frobenius recurrence; A2 by extrapolation of xM-A0.
        A0 is evaluated algebraically at the exact center, not at a cut.
        """
        need(order in (0,2),"center order 0 or 2")
        w=self.frequency(omega);q=self.q_center();_,_,_,_,phi,_,g1,*_=q
        ell=self.ell;Hc=self.Hc
        # K=1,W=0 and K=0,W=1; Xs=X/Hc.
        b=np.array([[2/(ell+1),2*KAPPA*Hc/(ell*(ell+1))],
            [1,0],[0,1],[math.exp(phi)/2,math.exp(phi)*(g1-w*w*math.exp(-2*phi)/ell)]],complex)
        if self.native is not None:
            bn=self.native.center(ell,w,Hc,phi,g1)
            need(np.max(abs(b-bn))<1e-12*max(np.max(abs(b)),1.),"native center parity")
        A0=self._scaled(q,w,np.eye(4,dtype=complex),use_native=False)[0]
        need(np.linalg.norm(A0@b)<1e-8*max(np.linalg.norm(A0)*np.linalg.norm(b),1.),"BLOCKED_EQUATIONS center constraint")
        if order==0:return b,np.zeros_like(b),A0,None
        # Sample actual G03 dense background, independently extrapolate even
        # analytic coefficients with a three-point polynomial in x^2.
        xs=np.array([.004,.007,.01])
        data=[]
        for x in xs:
            qv=self.q(self.background.state_at_radius(float(x*self.R)))
            f=self._scaled(qv,w,np.eye(4,dtype=complex),use_native=False)[0]
            data.append((f-A0)/(x*x))
        mat=np.vander(xs**2,3,increasing=True)
        A2=np.linalg.solve(mat,np.array(data).reshape(3,16))[0].reshape(4,4)
        b2=np.linalg.solve(2*np.eye(4)-A0,A2@b)
        return b,b2,A0,A2
    def regular_basis(self,omega,r_center,*,order=2):
        x=float(r_center)/self.R
        need(0<x<=.03,"regular center chart radius")
        b,b2,*_=self.center_coefficients(omega,order)
        return b+x*x*b2
    def vacuum_matrix(self,x,omega):
        """Vacuum H1,K evolution in x; no fluid division."""
        w=self.frequency(omega);u=self.background.compactness/x
        need(x>=1 and 0<2*u<1,"exterior only")
        f=1-2*u;B=1/f;g=u/(x*f);l=self.ell;n=(l-1)*(l+2)/2
        a=(-(n+1)*u+w*w*x*x)/(n+3*u)
        b=(n-w*w*x*x/f-B*u*(3*u-1))/(n+3*u)
        return np.array([[-(l+1+2*u*B)+B*a,B*(b+1)],
                         [a+n+1,b-(l+1-x*g)]],complex)/x
    def surface_state_to_master(self,state,omega,*,x=1.):
        """Dimensionless Moncrief Z/R and d(Z/R)/d(r*/R); surface X=0.
        Formula expressed in H1,K, no eliminated-H1 frequency denominator.
        """
        need(x>=1,"vacuum master map requires x>=1")
        z=np.asarray(state,dtype=complex)
        need(z.shape in ((2,),(4,)) and np.isfinite(z).all(),"surface state shape")
        if len(z)==4:need(abs(z[3])<1e-10*max(np.linalg.norm(z),1.),"surface X must be zero")
        H1,K=z[:2];u=self.background.compactness/x;f=1-2*u
        n=(self.ell-1)*(self.ell+2)/2
        q=n+3*u; a=x**(self.ell+1)/q
        da=a*((self.ell+1)/x+3*u/(x*q))
        dH1,dK=self.vacuum_matrix(x,omega)@z[:2]
        Z=a*(f*H1-K)
        dZ=da*(f*H1-K)+a*(2*u/x*H1+f*dH1-dK)
        return np.array([Z,f*dZ])
    def _surface_basis(self,omega,hs,order=1):
        # Physical regular n=1-like vacuum endpoint only.  H and chi vanish
        # linearly; regular X=O(delta^2).  Never divide at H=0.
        b=self.background;w=self.frequency(omega);q=b.state_at_enthalpy(hs)
        s=b.state_at_radius(self.R,side="interior");x=q.r_km/self.R;d=1-x
        need(s.epsilon==0 and s.pressure==0 and order in (0,1),"surface law")
        M=b.compactness;f=1-2*M;B=1/f;g=M/f;l=self.ell;ll=l*(l+1);n=(l-1)*(l+2)/2
        H1,K,W=np.eye(3);A=f;phi=s.Phi;la=s.Lambda
        h0=(-(n+1)*M*H1+w*w*H1+(n-w*w/f-B*M*(3*M-1))*K)/(n+3*M)
        V=-A*(g*math.exp(-la)*W+h0/2)/(w*w)
        gp=-g*g-g*g-2*g  # L=-g, g'= -2g^2-2g at x=1
        grav=math.exp(-la)*(gp+g*g-2*g)
        F=(1-g)*h0/2+(w*w/A+ll/2)*H1/2+(3*g-1)*K/2-ll*g*V-(w*w*math.exp(la)/A-grav)*W
        H=(q.epsilon+q.pressure)*self.R**2
        X=-H*d*math.exp(phi)*F/2
        raw=np.vstack([H1,K,W,np.zeros(3)]).astype(complex)
        y=raw.copy();y[3]=X/self.Hc
        if order==1:
            dmetric=self.vacuum_matrix(1.,omega)@raw[:2]
            dW=-(l+1)*W+math.exp(la)*(-F/(2*g)-ll*V+h0/2+K)
            y[:3]-=d*np.vstack([dmetric,dW])
        return y,raw
    def solve_interior(self,omega,*,center_fraction=.003,surface_fraction=2e-4,
        rtol=1e-8,center_order=2,surface_order=1,match_fraction=.45,
        max_step_fraction=.025,max_evaluations=200000,normalization=None,profile_points=25):
        b=self.background;hc=b.central_h;w=self.frequency(omega)
        need(b.eos.kind=="analytic" and b.eos.complete or
             b.eos.kind=="kr_energy_polytrope" and b.eos.index==1.,"SURFACE_ASYMPTOTIC_UNSUPPORTED")
        need(0<center_fraction<.03 and 0<surface_fraction<.01 and .2<=match_fraction<=.8 and
             1e-12<=rtol<=1e-4 and 0<max_step_fraction<=.1 and 5<=profile_points<=129,"integration controls")
        hi=b.state_at_radius(center_fraction*self.R).h;hs=surface_fraction*hc;hm=hc*match_fraction
        need(hs<hm<hi,"invalid match cuts")
        inn=self.regular_basis(omega,center_fraction*self.R,order=center_order)
        if normalization is not None:
            N=np.asarray(normalization,dtype=complex)
            need(N.shape==(2,2) and np.linalg.matrix_rank(N)==2,"regular basis normalization")
            inn=inn@N
        out,raw=self._surface_basis(omega,hs,surface_order)
        def ivp(h0,y0):
            shape=y0.shape
            def rhs(h,y):
                self.evaluations+=1
                need(self.evaluations<=max_evaluations,"RESOURCE_LIMIT")
                q=b.state_at_enthalpy(float(h));qv=self.q(q)
                f=self._scaled(qv,w,y.reshape(shape))[0]
                return (-f/(qv[0]*qv[0]*qv[6])).reshape(-1)
            s=solve_ivp(rhs,(h0,hm),y0.reshape(-1),method="DOP853",rtol=rtol,atol=rtol*1e-4,
                        max_step=hc*max_step_fraction,dense_output=True)
            need(s.success and s.t[-1]==hm,"NUMERICAL_UNRESOLVED polar IVP")
            return s
        si=ivp(hi,inn);so=ivp(hs,out)
        I=si.y[:,-1].reshape(4,2);O=so.y[:,-1].reshape(4,3)
        # Normalize columns to avoid mistaking arbitrary basis scaling for rank.
        D=np.column_stack([I,-O]);scales=np.linalg.norm(D,axis=0)
        need(np.all(scales>0),"zero matching column")
        M=D/scales;U,S,Vh=np.linalg.svd(M,full_matrices=True)
        need(S[-1]>1e-10*S[0],"UNRESOLVED_NULLSPACE matching rank")
        v=Vh[-1].conj()/scales
        ys=raw@v[2:];scale=np.linalg.norm(ys[:3]);need(scale>0,"zero surface response")
        v/=scale;ys/=scale
        # deterministic phase without altering any rank or normalized residual
        k=int(np.argmax(abs(ys[:3])));phase=ys[k]/abs(ys[k]);v/=phase;ys/=phase
        res=float(np.linalg.norm(D@v)/(np.linalg.norm(I@v[:2])+np.linalg.norm(O@v[2:])))
        need(res<1e-7,"NUMERICAL_UNRESOLVED matching")
        qi,_=np.linalg.qr(I)
        rows=[]
        for h in np.linspace(hi,hs,profile_points):
            y=si.sol(h).reshape(4,2)@v[:2] if h>=hm else so.sol(h).reshape(4,3)@v[2:]
            q=b.state_at_enthalpy(float(h));z=self.bulk(q,omega,y)
            rows.append(dict(h=float(h),r=q.r_km,y=y,H0=z["H0"],V=z["V"],DeltaP=z["DeltaP"]))
        return dict(status="INTERIOR_RESPONSE_NOT_QNM",omega=complex(omega),surface_X=ys[3],surface_state=ys,
            master=self.surface_state_to_master(ys,omega),match_residual=res,
            match_matrix=M,match_singular_values=S,center_subspace=qi,
            profile=rows,operator_identity=self.identity,controls=dict(center_fraction=center_fraction,surface_fraction=surface_fraction,
            rtol=rtol,center_order=center_order,surface_order=surface_order,match_fraction=match_fraction,max_step_fraction=max_step_fraction))

def fixed_metric_cowling(q,ell,R,omega,W,V):
    """Separate delta g=0, equilibrated barotropic fluid reduction.
    Derivatives of scaled W,V with respect to r[km], no metric unknowns.
    Does not purport to be a solution of all perturbed Einstein equations.
    """
    need(type(ell) is int and ell>=1 and 0<q.r_km<R and q.chi_eq is not None and q.chi_eq>0,
         "Cowling bulk input")
    r=q.r_km;x=r/R;w=complex(omega)*R/C_KM;g=R*q.dPhi_dr
    return np.array([(-(ell+1)*W+(w*w*x*x*math.exp(q.Lambda-2*q.Phi)*V+x*g*W)/q.chi_eq
         -ell*(ell+1)*math.exp(q.Lambda)*V)/r,
         ((2*x*g-ell)*V-math.exp(q.Lambda)*W)/r])
