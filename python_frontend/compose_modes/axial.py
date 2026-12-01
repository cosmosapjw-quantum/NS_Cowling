"""G08 axial Regge-Wheeler operator and stationary current sector.

r in km, geometric m in km, epsilon,p in km^-2; time exp(-i omega t)
with omega in rad/s. Internally x=r/R, w=omega R/c, F=exp(Phi-Lambda),
state (Z,P=dZ/d(r_*/R)); no outgoing boundary or spectral roots here.
"""
import math
import ctypes as ct
import hashlib
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.interpolate import PchipInterpolator
from scipy.special import hyp2f1
from .background import Background
from .operators import C_KM
from .material import digest

KAPPA=8*math.pi
class AxialError(ValueError): pass
def need(ok,msg):
    if not ok:raise AxialError(msg)

def axial_coefficients(ell,x,u,e,p,phi,la,gL):
    """Dimensionless potential Vhat and regular part of Vhat/F^2.
    u=m/r, e=epsilon R^2,p=pressure R^2,gL=d(Phi-Lambda)/dx.
    """
    B=math.exp(2*la);F=math.exp(phi-la);J=ell*(ell+1)
    v=math.exp(2*phi)*((J-6*u)/x**2+4*math.pi*(e-p))
    reg=B*((2*J-6)*u/x**2+4*math.pi*(e-p))
    return np.array([F,v,reg,gL])

class NativeAxialKernel:
    def __init__(self,path):
        p=Path(path).resolve();need(p.is_file(),"BLOCKED_ENV native axial library")
        self.sha256=hashlib.sha256(p.read_bytes()).hexdigest();self.lib=ct.CDLL(str(p))
        ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags=("C_CONTIGUOUS","ALIGNED"))
        for name,types in [
            ("gr_axial_coeff",[ct.c_int]+[ct.c_double]*7+[ptr]),
            ("gr_axial_rhs",[ct.c_int,ct.c_int,ct.c_double,ct.c_double,ct.c_double,ptr,ptr,ptr,ptr,ptr]),
            ("gr_tortoise_rate",[ct.c_double,ct.c_double,ptr])]:
            f=getattr(self.lib,name);f.argtypes=types+[ct.POINTER(ct.c_int)];f.restype=None
    def coeff(self,ell,*a):
        o=np.zeros(4);s=ct.c_int(-1);self.lib.gr_axial_coeff(ell,*a,o,ct.byref(s))
        need(s.value==0,"native axial coefficient rejected");return o
    def rhs(self,ell,regular,x,w,c,y):
        y=np.asarray(y,complex);re=np.ascontiguousarray(y.real);im=np.ascontiguousarray(y.imag)
        a=np.zeros(2);b=np.zeros(2);s=ct.c_int(-1)
        self.lib.gr_axial_rhs(ell,int(regular),x,w.real,w.imag,np.ascontiguousarray(c,dtype=float),re,im,a,b,ct.byref(s))
        need(s.value==0,"native axial RHS rejected");return a+1j*b
    def tortoise_rate(self,phi,la):
        o=np.zeros(1);s=ct.c_int(-1);self.lib.gr_tortoise_rate(phi,la,o,ct.byref(s))
        need(s.value==0,"native tortoise rate rejected");return float(o[0])

class AxialOperator:
    def __init__(self,background,ell,*,native=None):
        need(isinstance(background,Background) and background.vacuum_matched,"physical G03 vacuum background required")
        need(type(ell) is int and 2<=ell<=20,"ell>=2 required; dipole belongs to G06")
        need(native is None or isinstance(native,NativeAxialKernel),"explicit native type")
        self.background=background;self.R=background.radius_km;self.C=background.compactness
        self.ell=ell;self.k=ell+1;self.J=ell*(ell+1);self.native=native
        self.evaluations=0;self.background_samples=0
        self.diagnostic_only=background.eos.kind=="geometry"
        self.identity=digest(dict(background=background.identity,ell=ell,
             source=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),native=None if native is None else native.sha256))
        self.bounds=[0.]+[a["inner"]["r_km"]/self.R for a in background.interface_states()]+[1.]
    def frequency(self,omega):
        w=complex(omega)*self.R/C_KM
        need(np.isfinite(w) and w!=0 and np.isfinite(w*w) and w*w!=0,"ZERO_FREQUENCY_SEPARATE or unrepresentable omega squared")
        return w
    def q(self,x,*,side=None):
        x=float(x);need(math.isfinite(x) and x>=0,"invalid radius")
        self.background_samples+=1
        if x in self.bounds[1:-1]:
            need(side in ("high","low"),"explicit phase side")
            j=self.bounds.index(x)-1;h=self.background.crossings[j]
            return self.background.state_at_enthalpy(h,side=side)
        if x==1.:return self.background.state_at_radius(self.R,side=side)
        return self.background.state_at_radius(float(x*self.R),side=side)
    def coeff(self,x,*,side=None):
        need(x>0,"center potential singular; use regular basis")
        q=self.q(x,side=side)
        args=(x,q.m_geom_km/q.r_km,q.epsilon*self.R**2,q.pressure*self.R**2,q.Phi,q.Lambda,
              self.R*(q.dPhi_dr-q.dLambda_dr))
        return self.native.coeff(self.ell,*args) if self.native else axial_coefficients(self.ell,*args)
    def axial_potential(self,r,*,side=None):
        """Return V in km^-2 (multiply by 1e-6 for m^-2)."""
        return float(self.coeff(float(r)/self.R,side=side)[1]/self.R**2)
    def _central(self):
        q=self.q(0.);e=q.epsilon*self.R**2;p=q.pressure*self.R**2
        F=math.exp(q.Phi);gL1=4*math.pi*(p-e/3)
        reg=4*math.pi*((2*self.J-6)*e/3+e-p)
        return F,gL1,reg
    def center_coefficient(self,omega):
        w=self.frequency(omega);F,gL1,reg=self._central()
        return (reg-w*w/F**2-self.k*gL1)/(2*(2*self.k+1))
    def axial_regular_basis(self,omega,r0,*,order=2):
        x=float(r0)/self.R
        need(0<x<=.05 and order in (0,2),"center radius/order")
        a=self.center_coefficient(omega) if order==2 else 0.
        z=x**self.k*(1+a*x*x);dz=x**(self.k-1)*(self.k+(self.k+2)*a*x*x)
        F=self.coeff(x)[0]
        return np.array([z,F*dz],complex)
    def rhs(self,x,omega,y,*,side=None,regular=False,coeff=None):
        w=self.frequency(omega);y=np.asarray(y,complex)
        need(y.shape==(2,) and np.isfinite(y).all() and x>0,"axial state shape/domain")
        c=self.coeff(x,side=side) if coeff is None else np.asarray(coeff,float)
        F,V,reg,gL=c;self.evaluations+=1
        if self.native is not None:
            a=self.native.rhs(self.ell,regular,x,w,c,y)
        elif regular:
            a=np.array([y[1],-(2*self.k/x+gL)*y[1]+(reg-w*w/F**2-self.k*gL/x)*y[0]])
        else:a=np.array([y[1]/F,(V-w*w)*y[0]/F])
        need(np.isfinite(a).all(),"NUMERICAL_UNRESOLVED axial RHS");return a
    def to_master(self,x,y,c):
        return np.array([x**self.k*y[0],c[0]*x**(self.k-1)*(self.k*y[0]+x*y[1])])
    def _side(self,x,a,b):
        if x==1.:return "interior"
        if x==a and a in self.bounds[1:-1]:return "low"
        if x==b and b in self.bounds[1:-1]:return "high"
        return None
    def _pieces(self,x0,x1):
        p=[x0]+[z for z in self.bounds[1:] if x0<z<x1]+[x1]
        return list(zip(p,p[1:]))
    def propagate_regular(self,omega,*,r0_fraction=.002,center_order=2,rtol=1e-9,
                           mesh=64,interpolation_points=None,profile_points=33,max_evaluations=200000):
        w=self.frequency(omega);x0=float(r0_fraction)
        need(0<x0<=.03 and center_order in (0,2) and 1e-12<=rtol<=1e-4
             and type(mesh) is int and 16<=mesh<=1024 and 5<=profile_points<=257,"integration controls")
        need(x0<self.bounds[1],"center cutoff crosses interface")
        need(interpolation_points is None or type(interpolation_points) is int and 16<=interpolation_points<=2049,"interpolation controls")
        a=self.center_coefficient(omega) if center_order==2 else 0.
        y=np.array([1+a*x0*x0,2*a*x0],complex);segments=[];joins=[]
        used=self.evaluations
        for lo,hi in self._pieces(x0,1.):
            def geom(x):
                z=min(hi,max(lo,float(x)))
                return self.coeff(z,side=self._side(z,lo,hi))
            ip=None
            if interpolation_points is not None:
                xx=np.linspace(lo,hi,interpolation_points)
                # interpolate gL/x, not gL; regular coefficients have smooth central limits
                cc=np.array([geom(x) for x in xx]);cc[:,3]/=xx
                ip=PchipInterpolator(xx,cc,axis=0)
            def sample(x):
                if ip is None:return geom(x)
                z=min(hi,max(lo,float(x)));c=np.array(ip(z));c[3]*=z;return c
            def fun(x,y):
                need(self.evaluations-used<max_evaluations,"RESOURCE_LIMIT axial IVP")
                return self.rhs(x,omega,y,regular=True,coeff=sample(x))
            s=solve_ivp(fun,(lo,hi),y,method="DOP853",rtol=rtol,atol=rtol*1e-3,
                max_step=1/mesh,dense_output=True)
            need(s.success and s.t[-1]==hi,"NUMERICAL_UNRESOLVED axial IVP")
            y=s.y[:,-1];segments.append((lo,hi,s.sol))
            # Preserve Z and P across finite potential jumps, exact endpoint coeffs.
            if hi in self.bounds[1:]:
                inside=self.to_master(hi,y,geom(hi))
                side="exterior" if hi==1. else "low"
                outside=self.to_master(hi,y,self.coeff(hi,side=side))
                joins.append(dict(x=hi,inner=inside,outer=outside,
                     relative=float(np.linalg.norm(inside-outside)/max(np.linalg.norm(inside),1e-300))))
        surface=self.to_master(1.,y,self.coeff(1.,side="interior"))
        need(np.linalg.norm(surface)>0 and np.isfinite(surface).all(),"invalid surface state")
        rows=[]
        for x in np.linspace(x0,1.,profile_points):
            lo,hi,sol=next((a,b,s) for a,b,s in segments if a<=x<=b)
            c=self.coeff(float(x),side=self._side(float(x),lo,hi))
            rows.append(dict(x=float(x),state=self.to_master(x,sol(x),c)))
        return dict(kind="REGULAR_AXIAL_RESPONSE_NOT_QNM",omega=complex(omega),
            surface_state=surface,joins=joins,profile=rows,diagnostic_only=self.diagnostic_only,
            operator_identity=self.identity,controls=dict(r0_fraction=x0,center_order=center_order,rtol=rtol,
            mesh=mesh,interpolation_points=interpolation_points),evaluations=self.evaluations-used)
    def propagate_master(self,omega,state,r_start,r_end,*,rtol=1e-10,mesh=128,max_evaluations=200000):
        """Arbitrary finite-radius Cauchy data (not a radiation BC)."""
        a=float(r_start)/self.R;b=float(r_end)/self.R;y=np.asarray(state,complex)
        need(0<a<b<=50 and y.shape==(2,) and 1e-12<=rtol<=1e-4 and 16<=mesh<=1024,"master propagation controls")
        used=self.evaluations;rows=[dict(x=a,state=y.copy())]
        for lo,hi in self._pieces(a,b):
            def fun(x,y):
                z=min(hi,max(lo,float(x)))
                side=self._side(z,lo,hi) if hi<=1 else ("exterior" if z==1. else None)
                need(self.evaluations-used<max_evaluations,"RESOURCE_LIMIT")
                return self.rhs(x,omega,y,coeff=self.coeff(z,side=side))
            s=solve_ivp(fun,(lo,hi),y,method="DOP853",rtol=rtol,atol=rtol*1e-3,max_step=1/mesh)
            need(s.success and s.t[-1]==hi,"NUMERICAL_UNRESOLVED master IVP")
            y=s.y[:,-1];rows.append(dict(x=hi,state=y.copy()))
        return dict(state=y,trace=rows,evaluations=self.evaluations-used)
    def reconstruct(self,x,omega,state,*,side=None):
        """RW-gauge metric coefficients h0,h1 in km (axial harmonic factored out).
        For nonzero frequency delta u_A=0; contravariant velocity need not vanish.
        """
        q=self.q(x,side=side);w=self.frequency(omega);F=math.exp(q.Phi-q.Lambda)
        Z,P=np.asarray(state,complex);A=math.exp(2*q.Phi);a=self.J-2
        h1=x*Z/F;h0=1j*(F*Z+x*P)/w  # divide by R for dimensionless amplitudes
        dlog=self.R*(q.dPhi_dr-q.dLambda_dr)
        h1x=-1j*w*h0/F**2-dlog*h1
        h0x=2*h0/x+1j*(A*a/x**2-w*w)*h1/w
        return dict(h0=self.R*h0,h1=self.R*h1,h0_prime=h0x,h1_prime=h1x,
            extrinsic_tA=math.exp(-q.Lambda)*(h0x+1j*w*h1),delta_u_covariant=0.)
    def log_derivative(self,state,*,tol=1e-12):
        Z,P=np.asarray(state,complex);norm=max(abs(Z),abs(P))
        need(norm>0 and np.isfinite(norm),"zero/nonfinite wave state")
        return dict(kind="CHART_POLE",value=None,inverse=Z/P) if abs(Z)<=tol*norm else dict(kind="REGULAR_LOG_CHART",value=P/Z)
    def flux(self,omega,state):
        """Dimensionless Wronskian current for real omega, not luminosity."""
        w=self.frequency(omega);need(w.imag==0,"complex frequency flux not conserved")
        Z,P=np.asarray(state,complex)
        return float(np.imag(np.conj(Z)*P))
    def tortoise(self,r):
        """r_* in km, center origin, exact Schwarzschild difference outside."""
        x=float(r)/self.R;need(math.isfinite(x) and x>=0,"tortoise radius")
        end=min(1.,x);z=0.
        if end>0:
            for lo,hi in self._pieces(0.,end):
                def fun(x):
                    q=self.q(x,side=self._side(x,lo,hi))
                    return self.native.tortoise_rate(q.Phi,q.Lambda) if self.native else math.exp(q.Lambda-q.Phi)
                z+=quad(fun,lo,hi,epsabs=1e-10,epsrel=1e-10,limit=100)[0]
        if x>1.:z+=x-1+2*self.C*math.log((x-2*self.C)/(1-2*self.C))
        return z*self.R
    def barrier_diagnostic(self,*,mesh=513):
        need(type(mesh) is int and 65<=mesh<=4097,"diagnostic mesh")
        J=self.J;peak_M=(3*(J+3)+math.sqrt(9*(J+3)**2-96*J))/(2*J)
        peak_x=peak_M*self.C
        x=np.linspace(.04,1.,mesh)
        vals=np.array([self.coeff(float(v),side="interior" if v==1 else None)[1] for v in x])
        vext=self.coeff(1.,side="exterior")[1]
        vp=self.coeff(peak_x)[1] if peak_x>1 else vext
        # Existence of interior minimum or step well before an exterior maximum,
        # not existence or count of trapped QNMs.
        j=int(np.argmin(vals));minv=min(float(vals[j]),vext)
        possible=peak_x>1 and vp>minv*(1+1e-8)
        return dict(kind="POTENTIAL_WELL_DIAGNOSTIC" if possible else "ORDINARY_BARRIER_DIAGNOSTIC",
            diagnostic_only=self.diagnostic_only,compactness=self.C,R_over_M=1/self.C,exterior_peak_r_over_R=peak_x,
            min_inside_Vhat=float(vals[j]),min_inside_x=float(x[j]),surface_inner_Vhat=float(vals[-1]),
            surface_outer_Vhat=vext,exterior_peak_Vhat=vp,well_depth=max(0.,float(vp-minv)) if possible else 0.,
            root_status="NOT_RUN",profile=[dict(x=float(a),Vhat=float(b)) for a,b in zip(x[::8],vals[::8])])
    def stationary_axial_current(self,profile,*,closure,mesh=64,rtol=1e-10,max_evaluations=200000):
        """Axisymmetric ell>=2 stationary toroidal current, no omega division.
        Omega=x^(ell-1)*sum a_i*x^(2i) in km^-1; h_tphi=-r^2 varpi S_phi.
        Exterior decaying solution, report its coefficient not a normalized
        Geroch-Hansen multipole. Net angular momentum vanishes by orthogonality.
        """
        need(not self.diagnostic_only and not self.background.crossings,"stationary smooth material only")
        need(closure in ("equilibrated","frozen_composition"),"explicit closure")
        a=np.asarray(profile,float);need(a.ndim==1 and 1<=len(a)<=5 and np.isfinite(a).all() and np.linalg.norm(a)>0,
            "nonzero finite polynomial profile")
        need(type(mesh) is int and 16<=mesh<=256 and 1e-12<=rtol<=1e-4,"stationary controls")
        q0=self.q(0.);chi=q0.chi_eq if closure=="equilibrated" else q0.chi_frozen
        need(chi is not None and 0<chi<=1,"closure unavailable")
        k=self.ell-1;A=self.J-2;E=q0.epsilon*self.R**2;H=(q0.epsilon+q0.pressure)*self.R**2
        x0=.001
        def Om(x):return float(sum(c*x**(2*i) for i,c in enumerate(a)))
        def coeffs(q,x):
            B=math.exp(2*q.Lambda);H=(q.epsilon+q.pressure)*self.R**2
            gg=self.R*(q.dPhi_dr+q.dLambda_dr)
            c=A*2*(q.m_geom_km/q.r_km)*B/x**2+k*gg/x+2*KAPPA*B*H
            return gg,c,2*KAPPA*B*H
        c0=A*8*math.pi*E/3+k*4*math.pi*H+2*KAPPA*H
        used=self.evaluations
        # two columns (homogeneous, particular), y=varpi/x^k and y_x.
        v2=np.array([c0,-2*KAPPA*H*Om(0.)])/(2*(2*k+5))
        y0=np.vstack([np.array([1.,0.])+v2*x0*x0,2*v2*x0])
        def fun(x,y):
            x=min(1.,max(x0,float(x)));q=self.q(x,side="interior" if x==1 else None)
            gg,c,s=coeffs(q,x);v,d=y.reshape(2,2)
            self.evaluations+=2;need(self.evaluations-used<=max_evaluations,"RESOURCE_LIMIT stationary")
            return np.vstack([d,-((2*k+4)/x-gg)*d+c*v-np.array([0.,s*Om(x)])]).reshape(-1)
        s=solve_ivp(fun,(x0,1.),y0.reshape(-1),method="DOP853",rtol=rtol,atol=rtol*1e-6,max_step=1/mesh,dense_output=True)
        need(s.success and s.t[-1]==1.,"stationary IVP failure")
        z=2*self.C;b=self.ell+2;h=self.ell-1;c=2*self.ell+2
        hyp=hyp2f1(h,b,c,z);dext=-b-z*h*b/c*hyp2f1(h+1,b+1,c+1,z)/hyp
        end=s.y[:,-1].reshape(2,2);row=end[1]+(k-dext)*end[0]
        need(abs(row[0])>1e-12,"UNRESOLVED_NULLSPACE stationary BC")
        m=-row[1]/row[0]
        def v_at(x):return s.sol(x).reshape(2,2)@np.array([m,1.])
        rows=[]
        for x in np.linspace(x0,1.,mesh+1):
            v,d=v_at(x);q=self.q(float(x),side="interior" if x==1 else None);gg,c2,src=coeffs(q,x)
            d2=-((2*k+4)/x-gg)*d+c2*v-src*Om(x)
            rows.append(dict(x=float(x),Omega=x**k*Om(x),drag=float(x**k*v),
                drag_x=float(x**k*d+k*x**(k-1)*v),drag_xx=float(x**k*d2+2*k*x**(k-1)*d+k*(k-1)*x**(k-2)*v)))
        vs,ds=v_at(1.);res=float(ds+(k-dext)*vs)
        return dict(kind="STATIONARY_AXIAL_CURRENT",omega=0.,ell=self.ell,closure=closure,
            closure_identity=digest(dict(background=self.background.identity,closure=closure)),
            angular_momentum_geom_km2=0.,exterior_current_multipole=float(vs/hyp),
            multipole_normalization="coefficient of x^(-ell-2) in varpi[km^-1], not invariant moment normalization",
            surface_residual=res,exterior_log_derivative=float(dext),
            news_flux=0.,finite_frequency_root=False,physical_degeneracy="UNRESOLVED_NULLSPACE",
            profile=rows,operator_identity=self.identity,evaluations=self.evaluations-used)
