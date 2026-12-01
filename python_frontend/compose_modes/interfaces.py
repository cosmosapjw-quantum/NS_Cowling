"""G09 sheet-free sharp interfaces, ideal slow/rapid laws only.

Canonical G01 time and G07 LD state (H1,K,W,X/Hc). Background geometry
uses km; internal x=r/R and t=ct/R, pressures multiplied by R^2.
No finite-rate conversion or surface stress is silently approximated.
"""
from dataclasses import dataclass
from pathlib import Path
import math
import ctypes as ct
import hashlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from numpy.polynomial.legendre import Legendre
from .background import Background,BackgroundState
from .polar import PolarOperator,NativePolarKernel,coefficients
from .operators import C_KM
from .material import digest

class JunctionError(ValueError):pass
def need(ok,msg):
    if not ok:raise JunctionError(msg)

@dataclass(frozen=True)
class InterfaceLaw:
    kind:str
    radius:float
    enthalpy:float
    inner:BackgroundState
    outer:BackgroundState
    background_identity:str
    index:int
    parameters:tuple=()
    @classmethod
    def from_background(cls,b,index,kind,parameters=None):
        need(isinstance(b,Background) and b.vacuum_matched,"BLOCKED_INPUT vacuum completion")
        need(kind in ("slow","rapid"),"BLOCKED_INPUT kinetic law unspecified or unsupported")
        need(parameters is None or parameters=={} or parameters=={"surface_stress":0.},
             "BLOCKED_INPUT no-shell ideal law only")
        need(type(index) is int and 0<=index<len(b.crossings),"interface index")
        h=b.crossings[index];a=b.state_at_enthalpy(h,side="high");z=b.state_at_enthalpy(h,side="low")
        obj=cls(kind,a.r_km,h,a,z,b.identity,index)
        obj.validate(b);return obj
    def validate(self,b):
        need(self.kind in ("slow","rapid") and not self.parameters,"BLOCKED_INPUT ideal law and no shell")
        need(self.background_identity==b.identity and self.index in range(len(b.crossings)) and
             self.enthalpy==b.crossings[self.index],"interface identity or ordering")
        a=b.state_at_enthalpy(self.enthalpy,side="high");z=b.state_at_enthalpy(self.enthalpy,side="low")
        need(self.inner==a and self.outer==z and self.radius==a.r_km==z.r_km,"one-sided trace identity or ordering")
        need(a.epsilon>z.epsilon and a.pressure>0 and a.dP_dr<0 and z.dP_dr<0,"nondegenerate physical density jump")
        for k in ("m_geom_km","pressure","Phi","Lambda","dPhi_dr"):
            av=getattr(a,k);zv=getattr(z,k)
            need(abs(av-zv)<=2e-12*max(abs(av),abs(zv),1e-20),"BLOCKED_INPUT shell/background mismatch: "+k)
        need(a.mu is not None and z.mu is not None and abs(a.mu-z.mu)<1e-8*max(a.mu,z.mu),"BLOCKED_INPUT chemical disequilibrium")
        return self
    @property
    def identity(self):
        return digest(dict(background=self.background_identity,index=self.index,kind=self.kind,
            radius=self.radius,enthalpy=self.enthalpy,parameters=self.parameters))
    def record(self):
        from dataclasses import asdict
        return dict(identity=self.identity,kind=self.kind,index=self.index,radius_km=self.radius,
            enthalpy=self.enthalpy,inner=asdict(self.inner),outer=asdict(self.outer),parameters=self.parameters,
            location_scope="exact dense-background event coordinate; not a certified error bound")

class NativeJunctionKernel:
    def __init__(self,path):
        p=Path(path).resolve();need(p.is_file(),"BLOCKED_ENV junction kernel")
        self.sha256=hashlib.sha256(p.read_bytes()).hexdigest();self.lib=ct.CDLL(str(p))
        self.lib.gr_ideal_junction.argtypes=[ct.c_int]+[ct.c_double]*4+[ct.POINTER(ct.c_double),ct.POINTER(ct.c_int)]
        self.lib.gr_ideal_junction.restype=None
    def shear(self,kind,displacement_factor,pressure_factor,dp_in,dp_out):
        z=ct.c_double();s=ct.c_int(-1)
        self.lib.gr_ideal_junction(int(kind=="rapid"),displacement_factor,pressure_factor,dp_in,dp_out,ct.byref(z),ct.byref(s))
        need(s.value==0,"native junction rejected")
        return z.value

def validate_laws(b,laws):
    laws=tuple(laws)
    need(len(laws)==len(b.crossings) and [v.index for v in laws]==list(range(len(laws))),"interface ordering or duplicate/missing law")
    for law in laws:law.validate(b)
    need(all(a.radius<z.radius for a,z in zip(laws,laws[1:])),"interface radial ordering")
    return laws

def _background_contract(b):
    need(isinstance(b,Background) and b.vacuum_matched,"BLOCKED_INPUT positive-pressure cutoff is not vacuum")
    sm=b.surface_map()
    need(sm["interior"]["pressure"]==0 and max(abs(v) for v in sm["residuals"].values())<2e-10,
         "BLOCKED_INPUT shell or unmatched vacuum")

def _factors(op,q):
    x=q.r_km/op.R
    return x**(op.ell-1)*math.exp(-q.Lambda),-x**op.ell*math.exp(-q.Phi)*op.Hc

def _eta_row(op,q,kind):
    d,t=_factors(op,q);row=np.zeros(4);row[2]=d
    if kind=="rapid":row[3]=-t/(op.R**3*q.dP_dr)
    return row

def junction_matrix(omega,background,law):
    """LD transfer for one event only; production BVP uses block rows.
    background is a typed LayeredPolar/PolarOperator supplying normalization.
    """
    op=background;op.frequency(omega);law.validate(op.background)
    a=_eta_row(op,law.inner,law.kind);b=_eta_row(op,law.outer,law.kind)
    T=np.eye(4);T[2,3]=(a[3]-b[3])/b[2]
    if getattr(op,"junction_native",None) is not None:
        d,t=_factors(op,law.inner)
        v=op.junction_native.shear(law.kind,d,t,op.R**3*law.inner.dP_dr,op.R**3*law.outer.dP_dr)
        need(abs(v-T[2,3])<1e-12*max(abs(v),1.),"native junction parity")
        T[2,3]=v
    return T

def _h0_prime(op,q,omega,y):
    """Differentiate algebraic H0 with TOV one-sided derivatives, no finite
    differencing through a density jump."""
    R=op.R;x=q.r_km/R;w=op.frequency(omega);v=op.bulk(q,omega,y)
    h,k,W,X=y;hp,kp,_,Xp=v["rhs"]*R
    u=q.m_geom_km/q.r_km;up=(q.dm_dr-u)/x
    e,p=q.epsilon*R**2,q.pressure*R**2;pp=q.dP_dr*R**3
    A=math.exp(2*q.Phi);B=math.exp(2*q.Lambda);g=R*q.dPhi_dr;L=R*q.dLambda_dr
    n=(op.ell-1)*(op.ell+2)/2;J=op.ell*(op.ell+1)
    mass=u+4*math.pi*x*x*p;massp=up+4*math.pi*(2*x*p+x*x*pp)
    d=3*u+n+4*math.pi*x*x*p;dp=3*up+4*math.pi*(2*x*p+x*x*pp)
    legacy=J*mass/2-w*w*x*x/(A*B)
    legacyp=J*massp/2-w*w*(2*x-2*(g+L)*x*x)/(A*B)
    bterm=3*u-1+4*math.pi*x*x*p;bprime=dp
    c=n-w*w*x*x/A-B*mass*bterm
    cp=-w*w*(2*x-2*g*x*x)/A-B*(2*L*mass*bterm+massp*bterm+mass*bprime)
    nump=8*math.pi*op.Hc*math.exp(-q.Phi)*((2*x-g*x*x)*X+x*x*Xp)-legacyp*h-legacy*hp+cp*k+c*kp
    h0p=(nump-dp*v["H0"])/d
    return v,h0p

def geometry_trace(op,q,omega,y,eta,theta=1.1):
    """Pullback first and second fundamental forms on x=xj+eta Y exp(-iwt).
    Normal points outward on BOTH sides. Coordinates t=ct/R, x=r/R.
    Linear perturbations of induced metric and extrinsic curvature, evaluated
    at one fixed angle; harmonic basis terms retained, not a restatement
    of the LD matching matrix.
    """
    x=q.r_km/op.R;w=op.frequency(omega);s=-1j*w
    A=math.exp(2*q.Phi);B=math.exp(2*q.Lambda);g=op.R*q.dPhi_dr;L=op.R*q.dLambda_dr
    gp=op.R**2*q.d2Phi_dr2
    v,Hp=_h0_prime(op,q,omega,y)
    a=x**op.ell*v["H0"];k=x**op.ell*y[1]
    ap=x**op.ell*Hp+op.ell*a/x
    kp=x**op.ell*v["rhs"][1]*op.R+op.ell*k/x
    htx=1j*w*x**(op.ell+1)*y[0]
    cs=math.cos(theta);sn=math.sin(theta);p=Legendre.basis(op.ell)
    Y=p(cs);Y1=-sn*p.deriv()(cs);Y2=-cs*p.deriv()(cs)+sn*sn*p.deriv(2)(cs)
    induced=np.array([-A*(a+2*g*eta)*Y,x*x*(-k+2*eta/x)*Y,x*x*(-k+2*eta/x)*Y])
    # K_ab = 1/(2 sqrt(B)) (g_ab' - D_a h_xb - D_b h_xa)
    # plus radial lapse variation, displaced background K, and -sqrt(B) Hessian eta.
    tt=(-A*(ap+2*g*a)-2*s*htx-A*g*a+eta*(-2*A*(gp+2*g*g)+2*L*A*g))*Y/(2*math.sqrt(B))-math.sqrt(B)*s*s*eta*Y
    mix=-htx*Y1/(2*math.sqrt(B))-math.sqrt(B)*s*eta*Y1
    ang=(-x*x*kp-2*x*k+a*x+eta*(2-2*x*L))*Y/(2*math.sqrt(B))
    extr=np.array([tt,mix,ang-math.sqrt(B)*eta*Y2,ang-math.sqrt(B)*eta*cs/sn*Y1])
    return dict(induced=induced,extrinsic=extr,H0=v["H0"],V=v["V"])

def junction_residual(op,omega,law,left,right,interface_displacement=None):
    law.validate(op.background);a=law.inner;b=law.outer
    left=np.asarray(left,complex);right=np.asarray(right,complex)
    need(left.shape==right.shape==(4,) and np.isfinite(left).all() and np.isfinite(right).all(),"LD state shape")
    ea=_eta_row(op,a,law.kind)@left;eb=_eta_row(op,b,law.kind)@right
    eta=(ea+eb)/2 if interface_displacement is None else complex(interface_displacement)
    d,t=_factors(op,a);ua=d*left[2];ub=d*right[2];Da=t*left[3];Db=t*right[3]
    pa=Da+op.R**3*a.dP_dr*(eta-ua);pb=Db+op.R**3*b.dP_dr*(eta-ub)
    # continuity of actual moving-surface pressure; flux based on baryon
    # and energy momentum conservation, common harmonic/time factors omitted.
    f=np.array([ea-eta,eb-eta,(Db-Da)/op.Hc,(pb-pa)/op.Hc,
         (pa/op.Hc if law.kind=="rapid" else 0.),(pb/op.Hc if law.kind=="rapid" else 0.)])
    flux=np.array([b.n*(ub-eta)-a.n*(ua-eta),
         (b.epsilon+b.pressure)*(ub-eta)-(a.epsilon+a.pressure)*(ua-eta)])
    ga=geometry_trace(op,a,omega,left,eta);gb=geometry_trace(op,b,omega,right,eta)
    gg=np.concatenate([gb["induced"]-ga["induced"],gb["extrinsic"]-ga["extrinsic"]])
    scale=max(np.linalg.norm(left),np.linalg.norm(right),abs(eta),1e-300)
    gscale=max(np.linalg.norm(ga["induced"]),np.linalg.norm(gb["induced"]),
               np.linalg.norm(ga["extrinsic"]),np.linalg.norm(gb["extrinsic"]),scale,1e-300)
    fs=max(a.n,b.n,a.epsilon+a.pressure,b.epsilon+b.pressure)*scale
    return dict(law=law.record(),eta=eta,fluid_relative=float(np.linalg.norm(f)/scale),
       geometry_relative=float(np.linalg.norm(gg)/gscale),flux_relative=float(np.linalg.norm(flux)/fs),
       fluid_rows=f,geometry_rows=gg,flux_rows=flux,pressure_on_interface=[pa,pb],
       left=left.copy(),right=right.copy(),H0=[ga["H0"],gb["H0"]],V=[ga["V"],gb["V"]])

def _null_block(matrix,*,one_null):
    """Row/column equilibrated global shooting matrix."""
    M=np.asarray(matrix);rs=np.linalg.norm(M,axis=1);need(np.all(rs>0),"zero block row")
    A=M/rs[:,None];cs=np.linalg.norm(A,axis=0);need(np.all(cs>0),"zero block column")
    A=A/cs;U,S,Vh=np.linalg.svd(A,full_matrices=True)
    need(np.isfinite(S).all(),"nonfinite block SVD")
    if one_null:
        need(A.shape[1]==A.shape[0]+1 and S[-1]>1e-11*S[0],"UNRESOLVED_NULLSPACE global block rank")
    else:need(A.shape[0]==A.shape[1],"radial block shape")
    v=Vh[-1].conj()/cs
    return A,S,v

class LayeredPolar(PolarOperator):
    """G07 equations unchanged; sheet-free phase-local layers and exact
    finite-density free surface. No surface shell, no outgoing QNM."""
    def __init__(self,background,closure,ell,*,native=None,junction_native=None):
        _background_contract(background)
        need(type(ell) is int and 2<=ell<=20,"ell>=2")
        need(closure in ("equilibrated","frozen_composition"),"closure")
        need(native is None or isinstance(native,NativePolarKernel),"native LD")
        need(junction_native is None or isinstance(junction_native,NativeJunctionKernel),"native junction")
        self.background=background;self.R=background.radius_km;self.ell=ell;self.closure=closure
        self.native=native;self.junction_native=junction_native
        c=background.state_at_radius(0.);self.Hc=(c.epsilon+c.pressure)*self.R**2;self.chi(c)
        self.evaluations=0;self.operator_evaluations=0
        self.identity=digest(dict(background=background.identity,closure=closure,ell=ell,
            source=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            native=None if native is None else native.sha256,junction_native=None if junction_native is None else junction_native.sha256))
    def q(self,q):
        if q.r_km!=self.R:return super().q(q)
        need(q.epsilon>0 and q.pressure==0,"finite-density endpoint only")
        g=self.R*q.dPhi_dr;L=self.R*q.dLambda_dr;B=math.exp(2*q.Lambda)
        return np.array([1.,q.m_geom_km/q.r_km,q.epsilon*self.R**2,0.,q.Phi,q.Lambda,g,
                         -g*g+g*L-(g-L),L,self.chi(q)])
    def _scaled(self,q,w,y,*,use_native=True):
        return super()._scaled(q,w,y,use_native=use_native and q[0]<1)
    def solve_layered(self,omega,laws,*,center_fraction=.002,rtol=1e-8,
             max_step_fraction=.025,surface_fraction=2e-4,max_evaluations=200000):
        b=self.background;laws=validate_laws(b,laws);w=self.frequency(omega)
        need(0<center_fraction<=.02 and 1e-12<=rtol<=1e-4 and 0<max_step_fraction<=.1,"layer controls")
        hi=b.state_at_radius(center_fraction*self.R).h;hc=b.central_h
        surface=b.state_at_enthalpy(0.);finite=surface.epsilon>0
        hs=0. if finite else hc*surface_fraction
        hlist=[hi]+[v.enthalpy for v in laws]+[hs]
        if not laws:hlist.insert(1,hc*.45)
        need(all(a>z for a,z in zip(hlist,hlist[1:])),"unresolved layer ordering/cut")
        # Boundary amplitudes first and last, full basis for intermediate layers.
        raw=np.vstack([np.eye(3),np.zeros(3)]).astype(complex)
        outer=raw if finite else self._surface_basis(omega,hs)[0]
        sizes=[];segments=[];used=self.operator_evaluations
        n=len(hlist)-1
        for i,(high,low) in enumerate(zip(hlist,hlist[1:])):
            def point(h):
                h=min(high,max(low,float(h)))
                side=("low" if h==high else "high") if h in b.crossings else None
                return b.state_at_enthalpy(h,side=side)
            y0=self.regular_basis(omega,center_fraction*self.R) if i==0 else outer if i==n-1 else np.eye(4,dtype=complex)
            start,end=(low,high) if i==n-1 else (high,low)
            shape=y0.shape;sizes.append(shape[1])
            def rhs(h,y):
                need(self.operator_evaluations-used+shape[1]<=max_evaluations,"RESOURCE_LIMIT LD columns")
                q=point(h);qv=self.q(q);f=self._scaled(qv,w,y.reshape(shape))[0]
                return (-f/(qv[0]*qv[0]*qv[6])).reshape(-1)
            s=solve_ivp(rhs,(start,end),y0.reshape(-1),rtol=rtol,atol=rtol*1e-4,
                         method="DOP853",max_step=min(hc*max_step_fraction,(high-low)/4),dense_output=True)
            need(s.success and s.t[-1]==end,"NUMERICAL_UNRESOLVED layer IVP")
            segments.append((s.sol(high).reshape(shape),s.sol(low).reshape(shape),s))
        offsets=np.cumsum([0]+sizes);N=int(offsets[-1]);M=np.zeros((5*(n-1),N+n-1),complex)
        for j,h in enumerate(hlist[1:-1]):
            a=segments[j][1];z=segments[j+1][0]
            il=slice(offsets[j],offsets[j+1]);ir=slice(offsets[j+1],offsets[j+2])
            law=laws[j] if laws else None
            q=b.state_at_enthalpy(h) if law is None else law.inner
            p=q if law is None else law.outer;kind="slow" if law is None else law.kind
            rows=[0,1,3];k=5*j
            M[k:k+3,il]=a[rows,:];M[k:k+3,ir]=-z[rows,:]
            M[k+3,il]=_eta_row(self,q,kind)@a;M[k+4,ir]=_eta_row(self,p,kind)@z
            M[k+3:k+5,N+j]=-1
        A,S,v=_null_block(M,one_null=True)
        ys=raw@v[offsets[-2]:offsets[-1]];scale=np.linalg.norm(ys)
        need(scale>0,"zero surface response");v/=scale;ys/=scale
        p=ys[np.argmax(abs(ys))];v/=p/abs(p);ys/=p/abs(p)
        rows=[]
        for j,law in enumerate(laws):
            a=segments[j][1]@v[offsets[j]:offsets[j+1]]
            z=segments[j+1][0]@v[offsets[j+1]:offsets[j+2]]
            rows.append(junction_residual(self,omega,law,a,z,v[N+j]))
        res=float(np.linalg.norm(M@v)/(np.linalg.norm(M)*np.linalg.norm(v)))
        # Sheet-free sharp free surface: X=0 and eta=fluid displacement;
        # the vacuum metric amplitudes H1,K and H0 agree; derive exterior
        # K',H0' from metric-only equations, not from singular fluid division.
        q=surface;eta=_factors(self,q)[0]*ys[2]
        surf=surface_residual(self,omega,ys,eta) if finite else None
        return dict(status="LAYERED_INTERIOR_NOT_QNM",omega=complex(omega),surface_state=ys,master=self.surface_state_to_master(ys,omega),
            match_relative=res,interfaces=rows,surface=surf,global_matrix=A,singular_values=S,operator_identity=self.identity,
            block_shape=A.shape,controls=dict(center_fraction=center_fraction,rtol=rtol,max_step_fraction=max_step_fraction,
            surface_fraction=surface_fraction),evaluations=self.operator_evaluations-used)

def surface_residual(op,omega,y,eta):
    """Compare pullbacks using independent Schwarzschild-side metric derivative.
    Surface displacement is prescribed from fluid; exterior has no fluid xi.
    """
    b=op.background;q=b.state_at_radius(op.R,side="interior")
    v=b.state_at_radius(op.R,side="exterior");w=op.frequency(omega);x=1.
    a=geometry_trace(op,q,omega,y,eta)
    # vacuum h0 algebraic function of H1,K; evaluate radial derivative
    # analytically by a centered complex step-free difference on vacuum metric
    # functions extended across R (not across the material profile).
    def h0(x,z):
        u=b.compactness/x;f=1-2*u;n=(op.ell-1)*(op.ell+2)/2
        return ((-(n+1)*u+w*w*x*x)*z[0]+(n-w*w*x*x/f-u*(3*u-1)/f)*z[1])/(n+3*u)
    state=y[:2];H=h0(1.,state);d=op.vacuum_matrix(1.,omega)@state
    # exact directional derivative using small centered radius extension;
    # vacuum_matrix has exterior domain, analytic h0 is valid local extension.
    dx=1e-5;Hp=(h0(1+dx,state+dx*d)-h0(1-dx,state-dx*d))/(2*dx)
    A=math.exp(2*v.Phi);B=math.exp(2*v.Lambda);g=op.R*v.dPhi_dr;L=op.R*v.dLambda_dr;gp=op.R**2*v.d2Phi_dr2
    s=-1j*w;htx=1j*w*y[0];k=y[1];ap=op.ell*H+Hp;kp=op.ell*k+d[1]
    th=1.1;cs=math.cos(th);sn=math.sin(th);p=Legendre.basis(op.ell)
    Y=p(cs);Y1=-sn*p.deriv()(cs);Y2=-cs*p.deriv()(cs)+sn*sn*p.deriv(2)(cs)
    induced=np.array([-A*(H+2*g*eta)*Y,(-k+2*eta)*Y,(-k+2*eta)*Y])
    tt=(-A*(ap+2*g*H)-2*s*htx-A*g*H+eta*(-2*A*(gp+2*g*g)+2*L*A*g))*Y/(2*math.sqrt(B))-math.sqrt(B)*s*s*eta*Y
    mix=-htx*Y1/(2*math.sqrt(B))-math.sqrt(B)*s*eta*Y1
    ang=(-kp-2*k+H+eta*(2-2*L))*Y/(2*math.sqrt(B))
    extr=np.array([tt,mix,ang-math.sqrt(B)*eta*Y2,ang-math.sqrt(B)*eta*cs/sn*Y1])
    delta=np.concatenate([induced-a["induced"],extr-a["extrinsic"]])
    return dict(eta=eta,geometry_relative=float(np.linalg.norm(delta)/max(np.linalg.norm(y),abs(eta),1e-300)),
                geometry_rows=delta,H0=[a["H0"],H],DeltaP=0.)

class LayeredRadial:
    """Signed radial GR eigenproblem on finite-density self-bound surfaces.
    Each layer evolved independently; global block shooting is the root
    operator. Direct transfer is a diagnostic independent of the block solve.
    """
    def __init__(self,background,closure,laws,*,native_junction=None):
        _background_contract(background);self.background=background
        self.laws=validate_laws(background,laws)
        need(closure in ("equilibrated","frozen_composition"),"closure")
        self.closure=closure;self.R=background.radius_km;self.native=native_junction
        q=background.state_at_radius(0.);self.Hc=q.epsilon+q.pressure;self.chic=self.chi(q)
        s=background.state_at_enthalpy(0.);need(s.epsilon>0 and s.pressure==0,"radial sharp free surface required")
        self.chi(s);self.evaluations=0
    def chi(self,q):
        v=q.chi_eq if self.closure=="equilibrated" else q.chi_frozen
        need(v is not None and 0<v<=1,"INPUT_UNDERSPECIFIED radial response")
        return v
    def _row(self,q,kind):
        return np.array([1.,-self.Hc/(self.R*q.dP_dr) if kind=="rapid" else 0.])
    def _bounds(self,center_fraction):
        b=self.background;hi=b.state_at_radius(center_fraction*self.R).h
        h=[hi]+[a.enthalpy for a in self.laws]+[0.]
        if not self.laws:h.insert(1,b.central_h*.45)
        need(all(a>z for a,z in zip(h,h[1:])),"radial layer ordering");return h
    def _solve(self,lam,high,low,start,end,y,rtol,step,budget):
        b=self.background;shape=y.shape;R=self.R
        def rhs(h,y):
            self.evaluations+=shape[1] if y.ndim>1 else 1
            need(self.evaluations<=budget,"RESOURCE_LIMIT radial")
            h=min(high,max(low,float(h)))
            q=b.state_at_enthalpy(h,side=("low" if h==high else "high") if h in b.crossings else None)
            x=q.r_km/R;g=R*q.dPhi_dr;L=R*q.dLambda_dr;H=(q.epsilon+q.pressure)/self.Hc
            grav=g*g+4*g/x-8*math.pi*q.pressure*math.exp(2*q.Lambda)*R**2
            A=np.array([[-(2/x-g),-1/(H*self.chi(q))],
                [H*(grav+lam*math.exp(2*(q.Lambda-q.Phi))),-(L+2*g)]])
            return (-A@y.reshape(shape)/g).reshape(-1)
        # solve_ivp presents a flat y, count RHS columns explicitly below
        def f(h,z):
            if len(shape)==2:self.evaluations+=shape[1]-1
            return rhs(h,z)
        s=solve_ivp(f,(start,end),y.reshape(-1),method="DOP853",rtol=rtol,atol=rtol*.01,
            max_step=min(b.central_h*step,(high-low)/4),dense_output=True)
        need(s.success and s.t[-1]==end,"NUMERICAL_UNRESOLVED radial integration")
        return s.sol(high).reshape(shape),s.sol(low).reshape(shape)
    def _controls(self,lam,center_fraction,rtol,step):
        need(math.isfinite(lam) and 0<center_fraction<=.02 and 1e-12<=rtol<=1e-4 and
             0<step<=.1,"radial controls")
        return self._bounds(center_fraction)
    def block(self,lam,*,center_fraction=.002,rtol=2e-8,step=.035,budget=200000):
        h=self._controls(lam,center_fraction,rtol,step);b=self.background;n=len(h)-1
        sizes=[];segments=[];begin=self.evaluations
        for i,(hi,lo) in enumerate(zip(h,h[1:])):
            y=np.array([[center_fraction],[-3*self.chic]]) if i==0 else np.array([[1.],[0.]]) if i==n-1 else np.eye(2)
            sizes.append(y.shape[1]);a,z=(lo,hi) if i==n-1 else (hi,lo)
            segments.append(self._solve(lam,hi,lo,a,z,y,rtol,step,budget))
        offsets=np.cumsum([0]+sizes);N=int(offsets[-1]);M=np.zeros((3*(n-1),N+n-1))
        for j,t in enumerate(h[1:-1]):
            a=segments[j][1];z=segments[j+1][0]
            l=slice(offsets[j],offsets[j+1]);r=slice(offsets[j+1],offsets[j+2]);k=3*j
            law=self.laws[j] if self.laws else None
            q=b.state_at_enthalpy(t) if law is None else law.inner;p=q if law is None else law.outer
            kind="slow" if law is None else law.kind
            M[k,l]=a[1];M[k,r]=-z[1]
            M[k+1,l]=self._row(q,kind)@a;M[k+2,r]=self._row(p,kind)@z
            M[k+1:k+3,N+j]=-1
        A,S,v=_null_block(M,one_null=False)
        res=[]
        for j,law in enumerate(self.laws):
            a=segments[j][1]@v[offsets[j]:offsets[j+1]]
            z=segments[j+1][0]@v[offsets[j+1]:offsets[j+2]]
            eta=v[N+j];qa,qb=law.inner,law.outer
            da,db=a[1]*self.Hc,z[1]*self.Hc
            # Radial areal gauge: delta m=-4pi r^2 H xi, no surface sheet.
            # Induced angular geometry continuous by common eta; mass trace
            # includes displaced background, delta m+eta R*m'.
            ma=-4*math.pi*law.radius**2*(qa.epsilon+qa.pressure)*self.R*a[0]+eta*self.R*qa.dm_dr
            mb=-4*math.pi*law.radius**2*(qb.epsilon+qb.pressure)*self.R*z[0]+eta*self.R*qb.dm_dr
            sc=max(np.linalg.norm(a),np.linalg.norm(z),abs(eta),1e-300)
            res.append(dict(index=j,eta=float(eta),left=a,right=z,
                relative=float(np.linalg.norm([a[1]-z[1],self._row(qa,law.kind)@a-eta,self._row(qb,law.kind)@z-eta])/sc),
                moving_mass_relative=float(abs(mb-ma)/(sc*self.R)),
                moving_pressure_relative=float(abs((db+self.R*qb.dP_dr*(eta-z[0]))-(da+self.R*qa.dP_dr*(eta-a[0])))/(sc*self.Hc))))
        return dict(determinant=float(np.linalg.det(A)),signed_lambda=float(lam),shape=A.shape,
            relative_singular_value=float(S[-1]/S[0]),singular_values=S,interfaces=res,
            evaluations=self.evaluations-begin)
    def transfer(self,lam,*,center_fraction=.002,rtol=2e-8,step=.035,budget=200000):
        h=self._controls(lam,center_fraction,rtol,step);y=np.array([center_fraction,-3*self.chic])
        for j,(hi,lo) in enumerate(zip(h,h[1:])):
            _,y=self._solve(lam,hi,lo,hi,lo,y,rtol,step,budget)
            if j<len(self.laws):
                law=self.laws[j];a=self._row(law.inner,law.kind);b=self._row(law.outer,law.kind)
                shear=a[1]-b[1]
                if self.native is not None:
                    nv=self.native.shear(law.kind,1.,self.Hc,self.R*law.inner.dP_dr,self.R*law.outer.dP_dr)
                    need(abs(nv-shear)<1e-12*max(1.,abs(nv)),"radial native parity");shear=nv
                y[0]+=shear*y[1]
            y/=np.linalg.norm(y)
        return dict(determinant=float(y[1]),surface_state=y)
    def solve(self,bracket,*,center_fraction=.002,rtol=2e-8,step=.035,budget=200000):
        lo,hi=map(float,bracket);need(lo<hi,"signed bracket")
        kw=dict(center_fraction=center_fraction,rtol=rtol,step=step,budget=budget)
        root=brentq(lambda lam:self.block(lam,**kw)["determinant"],lo,hi,xtol=2e-10,rtol=1e-10)
        z=self.block(root,**kw);ref=self.transfer(root,**kw)
        need(z["relative_singular_value"]<1e-7 and abs(ref["determinant"])<1e-5,"NUMERICAL_UNRESOLVED radial root")
        omega2=root*(C_KM/self.R)**2
        z.update(omega2=omega2,frequency_khz=math.sqrt(omega2)/(2*math.pi*1000) if omega2>0 else None,
                 growth_rate=math.sqrt(-omega2) if omega2<0 else None,transfer_residual=abs(ref["determinant"]),
                 bracket=[lo,hi],status="SIGNED_RADIAL_ROOT_SCOPED_NOT_COMPLETE")
        return z
