"""G25: relaxed isotropic elasticity on static spherical backgrounds.
Signature (-,+,+,+), exp(-i omega t). x=r/R, w=omega R/c,
H=(epsilon+p)R^2, mu=mu_geom R^2. One single solid shell, finite
positive modulus on the closed solid interval. Core and ocean fluids
may slip; sheet-free matching. No entrainment, prestress or magnetism.
Axial SA 49--52 in frequency-regular variables; polar Cowling is a
separate conservative weak-form diagnostic, not a full GR polar solve.
"""
from dataclasses import dataclass
import math, hashlib, ctypes as ct
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh
from scipy.optimize import brentq, root
from .background import Background
from .axial import AxialOperator
from .exterior import ExteriorProblem,cheb_grid,line_distance
from .operators import C_KM
from .material import digest

class ElasticError(ValueError):pass
def need(ok,msg):
    if not ok:raise ElasticError(msg)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def strain_stress(delta_gamma,mu):
    """Orthonormal spatial Lagrangian metric change; pi=-mu TF(Delta gamma)."""
    a=np.asarray(delta_gamma,complex)
    need(a.shape==(3,3) and np.isfinite(a).all() and np.allclose(a,a.T,rtol=0,atol=1e-13) and math.isfinite(mu) and mu>=0,"invalid strain")
    return -mu*(a-np.trace(a)*np.eye(3)/3)

def local_speeds(H,mu,chi):
    """Squared local speeds in units c^2, barotropic unstrained medium."""
    need(all(math.isfinite(v) for v in (H,mu,chi)) and H>0 and mu>=0 and chi>=0,"invalid constitutive input")
    t=mu/H;l=chi+4*t/3
    need(l<=1+1e-14,"ACAUSAL_ELASTIC_MEDIUM")
    return t,l

def traction_jump(dp_left,dp_right,pi_left,pi_right,normal):
    """Lagrangian spatial traction difference at comoving sheet-free contact.
    Background pressure is continuous, background pi=0: p Delta n cancels.
    No surface stresses, no background density-conversion law.
    """
    n=np.asarray(normal,float);a=np.asarray(pi_left,complex);b=np.asarray(pi_right,complex)
    need(n.shape==(3,) and abs(np.linalg.norm(n)-1)<1e-12 and a.shape==b.shape==(3,3) and np.isfinite(a).all() and np.isfinite(b).all(),"invalid traction")
    return (dp_right-dp_left)*n+(b-a)@n

@dataclass(frozen=True)
class ElasticMaterial:
    background:Background
    base:float
    top:float
    ratio:float
    material_metric:str
    prestress:str
    slip_policy:str
    def __post_init__(self):
        b=self.background
        need(isinstance(b,Background) and b.vacuum_matched and not b.crossings and b.eos.kind!="geometry","BLOCKED_INPUT smooth single-phase physical background")
        need(all(math.isfinite(v) for v in (self.base,self.top,self.ratio)) and .05<=self.base<self.top<=1 and self.top-self.base>=1e-5 and self.ratio>=0,"invalid crust thickness or modulus")
        need(self.material_metric=="relaxed_pullback" and self.prestress=="zero" and self.slip_policy=="free_tangential_slip","unsupported material metric/prestress/slip policy")
        for x in np.linspace(self.base,self.top,17):
            q=b.state_at_radius(float(x*b.radius_km),side="interior" if x==1 else None)
            H=q.epsilon+q.pressure
            if self.ratio>0:
                need(H>0 and q.chi_eq is not None,"VANISHING_MODULUS_ENDPOINT_UNSUPPORTED")
                local_speeds(H,self.ratio*H,q.chi_eq)
    @property
    def eos_id(self):return self.background.eos.identity
    @property
    def identity(self):
        return digest(dict(bg=self.background.identity,base=self.base,top=self.top,ratio=self.ratio,metric=self.material_metric,prestress=self.prestress,slip=self.slip_policy,source=sha(__file__)))
    def mu(self,x,H):
        return self.ratio*H if self.base<=x<=self.top else 0.

def fluid_to_solid(x,F,state):
    z,p=np.asarray(state,complex)
    return np.array([x*z,-(F*z+x*p)/x**2],complex)
def solid_to_fluid(x,F,pair):
    a,b=np.asarray(pair,complex)
    return np.array([a/x,-x*b-F*a/x**2],complex)

def sa_rhs(ell,x,w,F,A,H,mu,y):
    """SA 49--52, chi=1, transformed first-order system wrt x.
    a=x Wt, b=i*w Wr/x, d=varphi/x, T=-L(a+i*w*x*psi)/(16pi).
    T=0 at free tangential interfaces. No division by w^2.
    """
    need(x>0 and ell>=2 and F>0 and A>0 and H>0 and mu>0,"solid point domain")
    a,b,d,T=np.asarray(y,complex);L=(ell-1)*(ell+2)
    return np.array([-x*x*(b+16*math.pi*A*mu*d),
        w*w*a/x**2-A*(L*a+16*math.pi*T)/x**4,
        T/(mu*x**4)-a/x**2,
        -x**4*H*(b+w*w*d)+L*A*mu*x*x*d])/F

class NativeElasticKernel:
    def __init__(self,path):
        p=Path(path);need(p.is_file(),"BLOCKED_ENV elastic library")
        self.sha256=sha(p);self.lib=ct.CDLL(str(p))
        ar=np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags="C_CONTIGUOUS")
        self.lib.gr_elastic_axial_rhs.argtypes=[ct.c_int]+[ct.c_double]*7+[ar,ar,ar,ar,ct.POINTER(ct.c_int)]
        self.lib.gr_elastic_axial_rhs.restype=None
        self.lib.gr_elastic_stress.argtypes=[ct.c_double,ar,ar,ct.POINTER(ct.c_int)]
        self.lib.gr_elastic_stress.restype=None
    def rhs(self,ell,x,w,F,A,H,mu,y):
        y=np.asarray(y,complex);a=np.empty(4);b=np.empty(4);s=ct.c_int()
        self.lib.gr_elastic_axial_rhs(ell,x,w.real,w.imag,F,A,H,mu,np.ascontiguousarray(y.real),np.ascontiguousarray(y.imag),a,b,ct.byref(s))
        need(s.value==0,"native elastic RHS")
        return a+1j*b
    def stress(self,g,mu):
        a=np.asarray(g,float);need(a.shape==(3,3),"strain shape")
        b=np.empty(9);s=ct.c_int()
        self.lib.gr_elastic_stress(mu,np.ascontiguousarray(a.ravel()),b,ct.byref(s))
        need(s.value==0,"native elastic stress");return b.reshape(3,3)

def geometry(b,x):
    q=b.state_at_radius(float(x*b.radius_km),side="interior" if x==1 else None);R=b.radius_km
    return np.array([math.exp(q.Phi-q.Lambda),math.exp(2*q.Phi),(q.epsilon+q.pressure)*R**2,
        math.exp(q.Lambda),q.dPhi_dr*R,q.chi_eq if q.chi_eq is not None else np.nan])

def torsional_cowling(m,ell,mesh=64,nmode=3):
    """Conforming linear elements for -(P d')'+Qd=w^2 Wd.
    Natural zero traction at both ends; exact rigid rotation lambda=0
    for ell=1, not a radiative GR dipole eigenvalue.
    """
    need(m.ratio>0 and type(mesh) is int and 2<=mesh<=512 and 1<=ell<=20 and 1<=nmode<=mesh+1,"Cowling controls")
    x=np.linspace(m.base,m.top,mesh+1);K=np.zeros((len(x),len(x)));M=K.copy()
    qr,qw=np.polynomial.legendre.leggauss(4)
    for i,(a,b) in enumerate(zip(x[:-1],x[1:])):
        dx=b-a;xx=a+(qr+1)*dx/2;N=np.column_stack(((1-qr)/2,(1+qr)/2));D=np.tile([-1/dx,1/dx],(4,1))
        c=np.array([geometry(m.background,float(y)) for y in xx]);F,A,H=c[:,:3].T;mu=m.ratio*H
        P=mu*xx**4*F;Q=(ell-1)*(ell+2)*mu*A*xx**2/F;W=H*xx**4/F;wq=qw*dx/2
        sl=slice(i,i+2);K[sl,sl]+=D.T@((P*wq)[:,None]*D)+N.T@((Q*wq)[:,None]*N)
        M[sl,sl]+=N.T@((W*wq)[:,None]*N)
    vals,vec=eigh(K,M,subset_by_index=(0,nmode-1));need(vals.min()>-1e-10,"negative torsional eigenvalue")
    if ell==1:
        need(abs(vals[0])<1e-9 and np.ptp(vec[:,0])/max(abs(vec[:,0]))<1e-7,"rigid rotation failed")
        vals[0]=0.
    w=np.sqrt(np.maximum(vals,0))
    rr=[float(np.linalg.norm(K@v-l*M@v)/max(np.linalg.norm(K@v),np.linalg.norm(l*M@v),1.)) for l,v in zip(vals,vec.T)]
    return dict(w=w,lambda_values=vals,profiles=vec.T,x=x,residuals=rr,mesh=mesh,evaluations=4*mesh,
                scope="COWLING_REAL_CONSERVATIVE; no Imomega or radiative damping claim")

class ElasticAxialProblem:
    """Spectral flux matching on finite solid shell; local locator only.
    Core and ocean use G08 RW equation; exterior G10 complex-ray or
    compactified collocation. Scale a,b,T by ratio, keep d unscaled.
    Exact mu=0 dispatch removes both material variables and traction rows.
    """
    def __init__(self,material,ell,*,radial_points=40,mesh=32,rtol=1e-9,background_points=257,
                 exterior_points=96,exterior_method="compactified_collocation",ray=.9,exterior_native=None,native=None,budget=200000):
        need(isinstance(material,ElasticMaterial) and type(ell) is int and 2<=ell<=8,"elastic axial controls")
        need(type(radial_points) is int and 12<=radial_points<=192 and 16<=mesh<=128 and 1e-12<=rtol<=1e-5 and 65<=background_points<=1025,"finite controls")
        need(32<=exterior_points<=256 and exterior_method in ("compactified_collocation","complex_contour") and 0<ray<2.7,"exterior controls")
        need(native is None or isinstance(native,NativeElasticKernel),"native type")
        self.m=material;self.b=material.background;self.ell=ell;self.L=(ell-1)*(ell+2);self.s=material.ratio
        self.R=self.b.radius_km;self.C=self.b.compactness;self.dimension=2 if self.s==0 else 4
        self.op=AxialOperator(self.b,ell);self.ext=ExteriorProblem.from_background(self.b,ell,"axial",native=exterior_native)
        self.N=radial_points;self.mesh=mesh;self.rtol=rtol;self.x0=.002;self.native=native
        self.exterior_points=exterior_points;self.exterior_method=exterior_method;self.ray=ray
        self.counts=dict(background=0,core=0,ocean=0,solid_collocation=0,exterior=0,native_check=0,offgrid=0,frequency_calls=0)
        self.budget=budget;self.cache={}
        # precompute actual G08 regular coefficients only once, interpolating
        # gL/x for the regular origin. No EOS interpolation across a jump.
        xx=np.linspace(self.x0,1.,background_points)
        arr=np.array([self.op.coeff(float(x),side="interior" if x==1. else None) for x in xx]);arr[:,3]/=xx
        self.ip=CubicSpline(xx,arr,axis=0);self.counts["background"]+=len(xx)
        self.surfF=float(arr[-1,0])
        if self.dimension==4:
            z,D=cheb_grid(self.N);self.x=material.base+(material.top-material.base)*z;self.x[[0,-1]]=(material.base,material.top);self.D=D/(material.top-material.base)
            self.geom=np.array([geometry(self.b,float(x)) for x in self.x]);self.counts["background"]+=len(self.x)
            F,A,H=self.geom[:,:3].T;x=self.x;n=len(x);I=np.eye(n)
            self.a=np.hstack((I,np.zeros_like(I)));self.d=np.hstack((np.zeros_like(I),I))
            self.B=-F[:,None]/x[:,None]**2*(self.D@self.a)-16*math.pi*(A*H)[:,None]*self.d
            self.T=(H*x**4)[:,None]*(F[:,None]*(self.D@self.d)+self.s*self.a/x[:,None]**2)
            self.base1=self.D@self.B+(A/x**4/F)[:,None]*(self.L*self.a+16*math.pi*self.T)
            self.freq1=-self.a/(F*x*x)[:,None]
            self.base2=self.D@self.T+(H*x**4/F)[:,None]*self.B-(self.L*A*H*x*x/F)[:,None]*self.d
            self.freq2=(H*x**4/(F*self.s))[:,None]*self.d
    def used(self):return sum(self.counts.values())
    def _inc(self,k,n=1):
        self.counts[k]+=n;need(self.used()<=self.budget,"RESOURCE_LIMIT elastic evaluations")
    def _co(self,x):
        a=self.ip(x).copy();a[3]*=x;return a
    def _regular(self,w,end):
        a=self.op.center_coefficient(w*C_KM/self.R);y=np.array([1+a*self.x0**2,2*a*self.x0],complex)
        def rhs(x,y):
            self._inc("core");F,V,reg,gL=self._co(x);l=self.ell+1
            return [y[1],-(2*l/x+gL)*y[1]+(reg-w*w/F**2-l*gL/x)*y[0]]
        z=solve_ivp(rhs,(self.x0,end),y,method="DOP853",rtol=self.rtol,atol=self.rtol*1e-3,max_step=1/self.mesh)
        need(z.success,"core integration");a,b=z.y[:,-1];l=self.ell+1
        return np.array([end**l*a,self._co(end)[0]*end**(l-1)*(l*a+end*b)])
    def fluid_response(self,omega):
        need(self.dimension==2,"only mu=0 reduced chart")
        return self._regular(complex(omega)*self.R/C_KM,1.)
    def _outer(self,w,end):
        omega=w*C_KM/self.R
        if self.exterior_method=="compactified_collocation":
            e=self.ext.collocation(omega,self.R,theta=self.ray,points=self.exterior_points)
            self._inc("exterior",self.exterior_points+1)
        else:
            e=self.ext.contour(omega,self.R,theta=self.ray,order=14,rtol=min(self.rtol,2e-9),budget=max(1,self.budget-self.used()))
            self._inc("exterior",e["evaluations"])
        p=np.asarray(e["state"],complex).copy();p[1]/=self.C
        p/=np.linalg.norm(p)
        if end<1.:
            def rhs(x,y):
                self._inc("ocean");F,V,*_=self._co(x);return [y[1]/F,(V-w*w)*y[0]/F]
            q=solve_ivp(rhs,(1.,end),p,method="DOP853",rtol=self.rtol,atol=self.rtol*1e-3,max_step=1/self.mesh)
            need(q.success,"outer fluid ocean integration");p=q.y[:,-1]
        return p
    def matrix(self,w):
        need(self.dimension==4,"ZERO_SHEAR_REDUCED_FLUID_CHART")
        w=complex(w);need(np.isfinite(w) and w.real>0 and abs(w)*self.C>=1e-4,"nonzero off-cut spectral domain")
        if w in self.cache:return self.cache[w]["matrix"]
        self._inc("frequency_calls");self._inc("solid_collocation",len(self.x))
        xi,xo=self.x[[0,-1]]
        i=fluid_to_solid(xi,self._co(xi)[0],self._regular(w,xi));i/=np.linalg.norm(i)
        j=fluid_to_solid(xo,self._co(xo)[0],self._outer(w,xo));j/=np.linalg.norm(j)
        B=np.vstack(((self.base1+w*w*self.freq1)[1:-1],(self.base2+w*w*self.freq2)[1:-1],
            i[1]*self.a[0]-i[0]*self.B[0],j[1]*self.a[-1]-j[0]*self.B[-1],self.T[0],self.T[-1]))
        # Real-positive row/column rescaling for conditioning; not a
        # holomorphic Evans determinant. Only local root location allowed.
        rs=np.linalg.norm(B,axis=1);need(np.all(rs>0),"zero row")
        B=B/rs[:,None];cs=np.linalg.norm(B,axis=0);need(np.all(cs>0),"zero column")
        self.cache[w]=dict(matrix=B/cs,cols=cs,rows=rs,inner=i,outer=j)
        return self.cache[w]["matrix"]
    def logdet(self,w):
        return np.linalg.slogdet(self.matrix(w))
    def locate(self,seed,*,real_only=False,relative_window=.08,max_calls=32):
        seed=complex(seed);need(0<relative_window<=.2 and seed.real>0,"local seed")
        # Fixed normalization from offset probe, not determinant magnitude
        # minimization. Real branch solves one projected component; imaginary
        # residual retained, cannot claim exact complex root.
        delta=relative_window*seed.real*.25;probe=seed+delta
        sig,log=self.logdet(probe);need(sig!=0 and np.isfinite(log),"singular seed offset")
        trace=[]
        def f(z):
            need(len(trace)<max_calls,"LOCAL_LOCATOR_CALL_LIMIT")
            need(abs(z-seed)<=relative_window*abs(seed)*(1+1e-10),"LOCAL_LOCATOR_LEFT_WINDOW")
            phase,mag=self.logdet(z);val=phase/sig*np.exp(np.clip(mag-log,-700,100))
            trace.append(dict(w=complex(z),value=complex(val)));return val
        if real_only:
            a=seed.real*(1-relative_window);b=seed.real*(1+relative_window)
            fa=f(a).real;fb=f(b).real;need(fa*fb<0,"LOCAL_REAL_BRACKET_UNRESOLVED")
            z=complex(brentq(lambda v:f(v).real,a,b,xtol=2e-14,rtol=2e-14,maxiter=max_calls-2))
        else:
            # local complex chord; derivative obtained by real direction
            # and recomputed if needed. No analytic-count claim.
            z=seed
            for _ in range(max_calls//2-1):
                u=f(z);h=max(1e-9,abs(z)*1e-5);df=(f(z+h)-u)/h
                need(abs(df)>1e-100,"LOCAL_SLOPE_UNRESOLVED");step=u/df
                if abs(step)>relative_window*abs(seed)/2:step*=relative_window*abs(seed)/(2*abs(step))
                z-=step
                if abs(step)<max(1e-13,abs(z)*1e-12):break
        rr=self.profile(z)
        rr.update(w=z,trace=trace,real_only=real_only,material_identity=self.m.identity,
            scope="LOCAL_AXIAL_FULL_GR_CANDIDATE; no winding count; real-only locator not complex root" if real_only else "LOCAL_AXIAL_FULL_GR_CANDIDATE; no winding count")
        ok=(max(rr["offgrid_relative"])<2e-3 and rr["surface_traction_relative"]<1e-5 and
            max(rr["joins"]["core_metric"],rr["joins"]["outer_metric"])<1e-6 and rr["svd_relative"]<1e-7)
        rr["root_status"]=("LOCAL_REAL_PROJECTION" if real_only else "LOCAL_COMPLEX_CANDIDATE") if ok else "NUMERICALLY_UNRESOLVED"
        rr["character"]["damping_status"]="DAMPING_UNRESOLVED"
        rr["character"]["Imomega_rad_s"]=None
        return rr
    def profile(self,w):
        A=self.matrix(w);s=self.cache[complex(w)];_,sv,vh=np.linalg.svd(A);v=vh[-1].conj()/s["cols"]
        x=self.x;N=len(x);y=np.column_stack((self.s*self.a@v,self.s*self.B@v,self.d@v,self.s*self.T@v))
        # Common phase normalization using d peak, not metric norm.
        k=int(np.argmax(abs(y[:,2])));scale=y[k,2] if abs(y[k,2])>1e-30 else np.max(abs(y))
        y/=scale
        # Reconstruct independent polynomial derivatives on shifted grid.
        from numpy.polynomial.chebyshev import chebfit,chebval,chebder
        q=2*(x-self.m.base)/(self.m.top-self.m.base)-1
        cc=chebfit(q,y,self.N)
        t=np.cos(np.pi*(np.arange(self.N)+.5)/self.N)[::-1]
        xx=self.m.base+(t+1)*(self.m.top-self.m.base)/2
        yy=chebval(t,cc).T;dy=chebval(t,chebder(cc,axis=0)).T*2/(self.m.top-self.m.base)
        rhs=[];parity=0.
        for z,a in zip(xx,yy):
            F,A,H,*_=geometry(self.b,float(z));self._inc("background")
            p=sa_rhs(self.ell,z,w,F,A,H,self.s*H,a);rhs.append(p);self._inc("offgrid")
            if self.native:
                n=self.native.rhs(self.ell,z,w,F,A,H,self.s*H,a);self._inc("native_check")
                parity=max(parity,float(np.max(abs(n-p))/max(1.,np.max(abs(p)))))
        rhs=np.array(rhs);err=np.max(abs(rhs-dy),axis=0)/np.maximum(np.maximum(np.max(abs(rhs),axis=0),np.max(abs(dy),axis=0)),1e-15)
        H=self.geom[:,2];F=self.geom[:,0];AA=self.geom[:,1];mu=self.s*H
        # d=varphi/x, not automatically a material displacement in full GR.
        # Positive local diagnostic weights; not gauge-invariant QNM energy.
        shear=np.trapezoid(abs(y[:,3])**2/(mu*x**4*F)+self.L*AA*mu*x*x/F*abs(y[:,2])**2,x)
        fluid=np.trapezoid(H*x**4/F*abs(w*y[:,2])**2,x)
        metric=np.trapezoid(abs(y[:,0])**2+abs(y[:,1])**2,x)
        tr=float(max(abs(y[0,3]),abs(y[-1,3]))/max(np.max(mu*x**4)*np.max(abs(y[:,2])),1e-300))
        joins=dict(core_metric=line_distance(y[0,:2],s["inner"]),outer_metric=line_distance(y[-1,:2],s["outer"]),core_traction=complex(y[0,3]),outer_traction=complex(y[-1,3]))
        return dict(x=x,fields=y,offgrid_relative=err,svd_relative=float(sv[-1]/sv[0]),next_singular_relative=float(sv[-2]/sv[0]),
          surface_traction_relative=tr,joins=joins,native_max_relative=parity,character=dict(shear_energy=None,fluid_energy=None,metric_energy=None,
            diagnostic_shear=float(shear),diagnostic_fluid=float(fluid),diagnostic_metric=float(metric),
            energy_scope="positive variable-space diagnostics only; physical full-GR canonical energies not derived"),
          frequency_Hz=float(w.real*C_KM/(2*math.pi*self.R)),controls=dict(N=self.N,mesh=self.mesh,rtol=self.rtol,exterior_points=self.exterior_points,method=self.exterior_method,ray=self.ray))

def polar_cowling(m,ell,mesh=64,*,compression_projection=False,solid_projection=False,
                  split_shell_mesh=False):
    """Conservative variational polar shear/compression fixture.
    Single barotrope, smooth zero-density surface, Cowling only.
    xi^hat_r=U Y, xi^hat_A=V D_A Y, coordinates x=r/R.
    U continuous, V split at material boundaries (free slip); origin
    U=V=0 for ell>=2. No frequency-dependent constraints.
    Optional solid_projection replaces the bulk strain term by its
    weighted P0 projection on each solid cell. All deviatoric and mass
    terms retain the same quadrature. split_shell_mesh assigns half of
    the nominal cells to the solid, with two per region as a minimum.
    Nullspace/discretization pollution not labelled as physical modes.
    """
    need(isinstance(m,ElasticMaterial) and 2<=ell<=8 and type(mesh) is int and 20<=mesh<=256,"polar controls")
    b=m.background;need(b.state_at_enthalpy(0.).epsilon==0.,"POLAR_COWLING_FINITE_SURFACE_UNSUPPORTED")
    cut=[0.,m.base,m.top,1.] if m.ratio>0 else [0.,1.]
    need(type(solid_projection) is bool and type(split_shell_mesh) is bool,
         "boolean shell controls")
    need(not (solid_projection or split_shell_mesh) or m.ratio>0,"solid required")
    def cells(a,z):
        if not split_shell_mesh:
            return max(2,round(mesh*(z-a)))
        if a == m.base and z == m.top:
            return mesh//2
        return max(2,round((mesh-mesh//2)*(z-a)/(1+m.base-m.top)))
    pieces=[np.linspace(a,z,cells(a,z)+1) for a,z in zip(cut[:-1],cut[1:])]
    xs=np.concatenate([a[:-1] for a in pieces]+[pieces[-1][-1:]])
    nr=len(xs);nv=sum(len(a) for a in pieces);nd=nr+nv
    K=np.zeros((nd,nd));S=K.copy();M=K.copy()
    qr,qw=np.polynomial.legendre.leggauss(4);J=ell*(ell+1);count=0
    i0=0;j0=nr
    cell=[]
    for piece,xx in enumerate(pieces):
        solid=m.ratio>0 and piece==1
        project=solid_projection if solid else compression_projection
        for i,(a,z) in enumerate(zip(xx[:-1],xx[1:])):
            dx=z-a;indices=np.array([i0+i,i0+i+1,j0+i,j0+i+1]);idx=np.ix_(indices,indices)
            avg=np.zeros(4);norm=0.
            for u,wt in zip(qr,qw):
                x=a+(u+1)*dx/2;F,A,H,el,g,chi=geometry(b,float(x));count+=1
                need(H>0 and chi>0,"polar material closure")
                N=np.array([(1-u)/2,(1+u)/2]);D=np.array([-1/dx,1/dx])
                U=np.r_[N,[0.,0.]];V=np.r_[[0.,0.],N];Up=np.r_[D,[0.,0.]];Vp=np.r_[[0.,0.],D]
                E=1/el;div=E*(Up+2*U/x)-J*V/x
                dh=-chi*div+g*E*U
                rr=E*Up-div/3
                ra=.5*(E*(Vp-V/x)+U/x)
                measure=el*x*x*wt*dx/2;Nlap=math.sqrt(A)
                weight=measure*Nlap*H/chi
                if project:
                    avg+=weight*dh;norm+=weight
                else:K[idx]+=weight*np.outer(dh,dh)
                if solid:
                    mu=m.ratio*H;st=1.5*np.outer(rr,rr)+2*J*np.outer(ra,ra)+J*(J-2)/2*np.outer(V/x,V/x)
                    S[idx]+=measure*Nlap*2*mu*st
                M[idx]+=measure*H/Nlap*(np.outer(U,U)+J*np.outer(V,V))
            if project:K[idx]+=np.outer(avg,avg)/norm
            cell.append(dict(a=float(a),b=float(z),indices=indices.tolist(),solid=bool(solid)))
        i0+=len(xx)-1;j0+=len(xx)
    keep=np.delete(np.arange(nd),[0,nr]);ix=np.ix_(keep,keep)
    K0=K[ix];S0=S[ix];M0=M[ix];Ktot=K0+S0
    vals,vec=eigh(Ktot,M0);v=np.zeros((nd,len(vals)));v[keep]=vec
    sh=np.sum(vec*(S0@vec),axis=0);fl=np.sum(vec*(K0@vec),axis=0)
    err=np.linalg.norm(Ktot@vec-M0@vec*vals,axis=0)/np.maximum(1.,np.linalg.norm(Ktot@vec,axis=0))
    return dict(lambda_values=vals,lambda_=vals,**{"lambda":vals},profiles=v.T,
       shear_energy=sh,fluid_energy=fl,shear_fraction=sh/np.maximum(sh+fl,1e-30),matrix_mass=M0,
       x=xs,pieces=pieces,cell=cell,radial_dofs=nr,tangential_dofs=nv,keep=keep,
       residuals=err,mass_min=float(np.linalg.eigvalsh(M0)[0]),symmetry_residual=float(np.max(abs(Ktot-Ktot.T))),
       nullity=int(np.count_nonzero(abs(vals)<1e-7)),compression_projection=bool(compression_projection),
       evaluations=count,scope="COWLING_VARIATIONAL_REAL; nullspace and continuum branch identity not certified; metric energy absent by approximation")

def fluid_cowling_acoustic(b,ell,mesh=128,nmode=5):
    """Independent scalar acoustic enthalpy formulation, fixed background.

    -(N^3 H x^2 e^-Lambda q')' + J N^3 H e^Lambda q
      = w^2 N H e^Lambda x^2 q / chi.
    Regular q(0)=0, natural zero-flux endpoint for H->0.
    Excludes stationary displacement kernel (w=0).
    """
    need(b.state_at_enthalpy(0.).epsilon==0. and ell>=2 and 16<=mesh<=512,"acoustic controls")
    xx=np.linspace(0,1,mesh+1);K=np.zeros((mesh+1,mesh+1));M=K.copy()
    qr,qw=np.polynomial.legendre.leggauss(4);J=ell*(ell+1)
    for i,(a,z) in enumerate(zip(xx[:-1],xx[1:])):
        dx=z-a;x=a+(qr+1)*dx/2
        N=np.column_stack(((1-qr)/2,(1+qr)/2));D=np.tile([-1/dx,1/dx],(4,1))
        F,A,H,el,g,chi=np.array([geometry(b,float(t)) for t in x]).T
        wt=qw*dx/2;P=A**1.5*H*x*x/el;Q=J*A**1.5*H*el;W=np.sqrt(A)*H*el*x*x/chi
        k=slice(i,i+2);K[k,k]+=D.T@((wt*P)[:,None]*D)+N.T@((wt*Q)[:,None]*N)
        M[k,k]+=N.T@((wt*W)[:,None]*N)
    vals=eigh(K[1:,1:],M[1:,1:],eigvals_only=True,subset_by_index=(0,nmode-1))
    return {"lambda":vals,"w":np.sqrt(vals),"evaluations":4*mesh,"scope":"FLUID_COWLING_ACOUSTIC_NONZERO"}
