"""LAF leading slow-rotation GR isentropic inertial pencil, near zone.
Phase exp(i*m*phi-i*omega*t); LAF kappa=-omega_co/Omega.
Not a radiative QNM solver or a stratified-star regularization.
"""
from dataclasses import dataclass
from functools import lru_cache
import math
import numpy as np
from numpy.polynomial.chebyshev import Chebyshev
from scipy.linalg import lstsq, null_space, eig
from scipy.optimize import minimize_scalar
from scipy.special import hyp2f1
from .background import BackgroundEOS,EOSPoint,FAC
from .slow_rotation import SlowRotationBackground,C_KM,GAUGE
from compose_cowling._run_io import digest_obj,digest

class ModeError(ValueError):pass
def need(ok,msg):
    if not ok:raise ModeError(msg)

class RestMassPolytrope(BackgroundEOS):
    """LAF Eq.(5), n=1. p=K rho^2, epsilon=rho+p, h=ln(1+2K rho).
    rho is geometric rest-mass density, NOT KR total energy density.
    Constant K changes length scale, not kappa(C).
    """
    def __init__(self,K):
        need(type(K) in (float,int) and math.isfinite(K) and K>0,"rest-density polytrope K")
        self.K=float(K);self.kind="laf_rest_mass_polytrope";self.model=None;self.complete=True
        self.completion="analytic_to_vacuum";self.css=None
        self.transitions=();self.breaks=();self.bands=();self.h_min=0.;self.h_max=2.
        self.identity=digest_obj(dict(kind=self.kind,K=self.K,index=1,source=digest(__file__),mu_surface_MeV=939.))
    def point(self,h,phase=None):
        need(phase in (None,0) and 0<=h<=self.h_max,"EOS domain")
        z=math.expm1(h);rho=z/(2*self.K);p=self.K*rho*rho;e=rho+p
        mu=939.*math.exp(h);chi=-math.expm1(-h);nb=rho/(FAC*939.)
        de=math.exp(2*h)/(2*self.K);dn=math.exp(h)/(2*self.K*FAC*939.)
        return EOSPoint(p,e,nb,mu,chi,None,de,dn,"MATERIAL" if h else "VANISHING_DENSITY_LIMIT")
    def manifest(self):
        return dict(kind=self.kind,identity=self.identity,K=self.K,index=1,source="arXiv:gr-qc/0210102v1 Eq.(5)",density="rest_mass",mu_surface_MeV=939.)

def q_lm(l,m):
    if l<=abs(m):return 0.
    return math.sqrt((l*l-m*m)/(4*l*l-1))

def exterior_log_derivative(l,C):
    """LAF eqs.28–33; h=x^-l 2F1(l-1,l+2;2l+2;2C/x)."""
    need(type(l) is int and l>=2 and 0<=C<.49,"exterior domain")
    a,b,c=l-1,l+2,2*l+2;z=2*C
    return float(-l-z*a*b/c*hyp2f1(a+1,b+1,c+1,z)/hyp2f1(a,b,c,z))

def pattern_diagnostic(m,Omega,kappa,*,energy_integral=None):
    need(type(m) is int and abs(m)>=2 and all(math.isfinite(v) for v in (Omega,kappa)) and Omega!=0,"mode phase")
    win=(m-kappa)*Omega;wco=-kappa*Omega
    energy=None if energy_integral is None or wco==0 else float(win/wco*energy_integral/4)
    return dict(omega_in_rad_s=win,omega_co_rad_s=wco,inertial_pattern_rad_s=win/m,corotating_pattern_rad_s=wco/m,
        kinematic_CFS_candidate=bool(win*wco<0),canonical_energy_over_R_mean_e=energy,
        canonical_energy_sign="UNKNOWN" if energy is None else "NEGATIVE" if energy<0 else "POSITIVE" if energy>0 else "ZERO",
        energy_scope="LAF leading-order canonical displacement integral, arbitrary U_m(R)=1 normalization; not nonlinear energy",
        flux_outward=None,flux_sign="NOT_COMPUTED",Imomega_rad_s=None,amplitude_time_s=None,
        damping_status="DAMPING_UNRESOLVED",radiation="NO_OUTGOING_RATE_COMPUTATION")

@lru_cache(maxsize=512)
def _polys(n,l,kind):
    # even Chebyshev polynomial in x^2, regular powers from LAF A4;
    # W surface vanishes exactly. Use analytic polynomial derivatives in
    # the shifted Chebyshev coordinate, not ill-conditioned power coefficients.
    p=l+1 if kind in ("U","h") else l
    return p,tuple(Chebyshev.basis(j) for j in range(n))
def basis(x,n,l,kind):
    x=np.asarray(x,float);p,polys=_polys(n,l,kind);t=2*x*x-1
    v=np.column_stack([f(t) for f in polys])
    dv=np.column_stack([f.deriv()(t) for f in polys])*4*x[:,None]
    ddv=np.column_stack([f.deriv(2)(t) for f in polys])*(16*x*x)[:,None]+np.column_stack([f.deriv()(t) for f in polys])*4
    a=x**p;ap=p*x**(p-1);app=p*(p-1)*x**(p-2)
    if kind=="W":
        app=app*(1-x*x)-4*x*ap-2*a;ap=ap*(1-x*x)-2*x*a;a=a*(1-x*x)
    return a[:,None]*v,ap[:,None]*v+a[:,None]*dv,app[:,None]*v+2*ap[:,None]*dv+a[:,None]*ddv

def sample_background(coeff,x):
    b=coeff.tov;R=b.radius_km
    qs=[b.state_at_enthalpy(0.) if t==1. else b.state_at_radius(float(t*R)) for t in x]
    H=np.array([(v.epsilon+v.pressure)*R**2 for v in qs])
    phi=np.array([v.Phi for v in qs]);la=np.array([v.Lambda for v in qs]);g=np.array([v.dPhi_dr*R for v in qs])
    gl=np.array([(v.dPhi_dr+v.dLambda_dr)*R for v in qs])
    dh=np.array([((v.de_dr or 0.)+v.dP_dr)*R**3 for v in qs])
    raw=np.array([coeff.raw(float(t))[:2]/coeff.normalizer for t in x]);w,d=raw.T
    return dict(H=H,phi=phi,la=la,g=g,gl=gl,Hprime=dh,w=w,wp=d,e2l=np.exp(2*la),e2nu=np.exp(-2*phi))

class Pencil:
    """Oversampled rectangular real affine pencil (LAF 19–22).
    Analytic center/surface basis, exact U_m(1)=1 normalization.
    """
    def __init__(self,coeff,m,lmax,n,x,weighting="physical"):
        self.coeff=coeff;self.m=m;self.lmax=lmax;self.n=n;self.x=np.asarray(x,float);self.weighting=weighting
        self.ax=tuple(range(abs(m),lmax+1,2));self.pol=tuple(range(abs(m)+1,lmax,2))
        self.fields=tuple((k,l) for l in self.ax for k in ("U","h"))+tuple((k,l) for l in self.pol for k in ("W","V"))
        self.sl={f:slice(i*n,(i+1)*n) for i,f in enumerate(self.fields)};self.cols=len(self.fields)*n
        self.samples=sample_background(coeff,self.x)
        self.basis={f:basis(self.x,n,f[1],f[0]) for f in self.fields}
        self.A,self.B,self.blocks=self.assemble()
        self.norm=np.zeros(self.cols);self.norm[self.sl[("U",abs(m))]]=1.
        # One fixed normalization coefficient elimination, exact at surface.
        j=self.sl[("U",abs(m))].start;self.fixed=np.zeros(self.cols);self.fixed[j]=1.
        ix=np.delete(np.arange(self.cols),j)
        self.Z=np.eye(self.cols)[:,ix];self.Z[j,:]=-self.norm[ix]
    def assemble(self):
        x=self.x;m=self.m;g=self.samples;H=g["H"];w=g["w"];wp=g["wp"];N=g["e2nu"];B=g["e2l"];phi=g["g"];gl=g["gl"];Hc=max(H)
        nr=len(x);zero=np.zeros((nr,self.cols))
        def F(k,l,der=0):
            a=zero.copy();f=(k,l)
            if f in self.sl:a[:,self.sl[f]]=self.basis[f][der]
            return a
        def mul(c,A):return np.asarray(c)[...,None]*A
        def D(k,l,c,cp):return mul(c,F(k,l,1))+mul(cp,F(k,l))
        def dNu(k,l):return D(k,l,N,-2*phi*N)
        def dWNu(k,l):return D(k,l,w*N,(wp-2*phi*w)*N)
        T=wp+2*w/x-2*phi*w
        mats=[];ms=[];names=[]
        def add(a,b,label):
            s=np.sqrt(np.sum(a*a+b*b,axis=1));keep=s>1e-290
            if self.weighting=="physical" and not label.startswith("vacuum"):
                # Bounded row normalization independent of radial polynomial degree.
                # Scale all fields by their regular powers only via the first
                # (constant Chebyshev) column. Derivative-only leading
                # cancellations get a finite floor; no tiny-center amplification.
                lead=np.arange(0,self.cols,self.n)
                s=np.maximum(.05,np.sqrt(np.sum(a[:,lead]**2+b[:,lead]**2,axis=1)))
            mats.append(a[keep]/s[keep,None]);ms.append(b[keep]/s[keep,None]);names.extend([label]*int(np.sum(keep)))
        for l in self.pol:
            # H-scaled continuity, regular even at zero density endpoint.
            a=mul(H/Hc,F("W",l)+mul(x,F("W",l,1))-l*(l+1)*F("V",l))+mul(x*(g["Hprime"]+H*gl)/Hc,F("W",l))
            add(a,zero,"continuity:"+str(l))
        for l in self.ax:
            a=F("h",l,2)-mul(gl,F("h",l,1))+mul((2-l*(l+1))*B/x**2-2*gl/x-2/x**2,F("h",l))-mul(4*gl/x,F("U",l))
            add(a,zero,"metric:"+str(l))
            a=-mul(2*m*w,F("U",l))+(l+1)*q_lm(l,m)*(mul(x*T,F("W",l-1))-mul(2*(l-1)*w,F("V",l-1)))-l*q_lm(l+1,m)*(mul(x*T,F("W",l+1))+mul(2*(l+2)*w,F("V",l+1)))
            b=l*(l+1)*(F("h",l)+F("U",l));add(a,b,"theta_phi:"+str(l))
            a=(l-2)*q_lm(l-1,m)*q_lm(l,m)*(-2*dWNu("U",l-2)+mul((l-1)*N*T,F("U",l-2)))
            a+=q_lm(l,m)*(-2*m*dWNu("V",l-1)+mul(m*(l-1)*N*T,F("V",l-1)))
            a+=2*((l+1)*q_lm(l,m)**2-l*q_lm(l+1,m)**2)*dWNu("U",l)
            a+=mul(N*T*(m*m+l*(l+1)*(q_lm(l+1,m)**2+q_lm(l,m)**2-1)),F("U",l))
            a-=q_lm(l+1,m)*(2*m*dWNu("V",l+1)+mul(m*(l+2)*N*T,F("V",l+1)))
            a+=(l+3)*q_lm(l+1,m)*q_lm(l+2,m)*(2*dWNu("U",l+2)+mul((l+2)*N*T,F("U",l+2)))
            b=m*(dNu("h",l)+dNu("U",l))
            if l-1 in self.pol:
                b+=q_lm(l,m)*(l-1)*(dNu("V",l-1)+mul(N*B*(16*math.pi*x*H/((l-1)*l)-1/x),F("W",l-1)))
            if l+1 in self.pol:
                b-=q_lm(l+1,m)*(l+2)*(dNu("V",l+1)+mul(N*B*(16*math.pi*x*H/((l+1)*(l+2))-1/x),F("W",l+1)))
            add(a,b,"rtheta:"+str(l))
        for l in self.ax:
            a=np.zeros((1,self.cols));v,d,_=basis(np.array([1.]),self.n,l,"h")
            a[:,self.sl["h",l]]=d-exterior_log_derivative(l,self.coeff.tov.compactness)*v
            add(a,np.zeros_like(a),"vacuum:"+str(l))
        return np.vstack(mats),np.vstack(ms),tuple(names)
    def fit(self,kappa):
        M=self.A+kappa*self.B
        a,_,rank,_=lstsq(M@self.Z,-M@self.fixed,cond=1e-13,lapack_driver="gelsy")
        v=self.fixed+self.Z@a;err=M@v
        return float(np.linalg.norm(err)/math.sqrt(len(err))),v,int(rank)
    def profile(self,v,x):
        return {f: basis(x,self.n,f[1],f[0])[0]@v[self.sl[f]] for f in self.fields}
    def validate(self,k,v):
        # Independent grid of the SAME equations; report absolute normalized
        # row residual (also divided by coefficient norm for scale diagnosis).
        err=(self.A+k*self.B)@v
        norms={}
        for s in set(self.blocks):
            q=err[np.array(self.blocks)==s];norms[s]=float(np.max(abs(q)))
        return norms

@dataclass(frozen=True)
class Frequency:
    real:float
    imag:None=None
    unit:str="rad/s"

@dataclass(frozen=True)
class InertialMode:
    kappa:float
    residual:float
    weights:dict
    character:dict
    profile:dict
    evidence:dict
    def frequency(self,frame="inertial"):
        need(frame in ("inertial","corotating"),"frequency frame")
        return Frequency(self.character["omega_in_rad_s" if frame=="inertial" else "omega_co_rad_s"])

class RotatingModeProblem:
    def __init__(self,background,m,parity_family,l_truncation,rotation_order):
        need(isinstance(background,SlowRotationBackground),"G20 rotation object required")
        need(background.omega_rad_s!=0,"ZERO_FREQUENCY stationary subspace not finite modes")
        need(type(m) is int and 2<=abs(m)<=4 and parity_family=="axial_led" and type(l_truncation) is int and abs(m)<=l_truncation<=10 and (l_truncation-abs(m))%2==0,"unsupported harmonic layout (axial-led, |m|=2..4)")
        need(rotation_order==1 and background.expansion_order==1 and background.gauge_id==GAUGE,"O(Omega) leading perturbations require O1 background; O3 operator not implemented")
        need(background.tov.eos.kind in ("laf_rest_mass_polytrope","kr_energy_polytrope","analytic"),"explicit barotropic equilibrium required")
        self.background=background;self.background_id=background.identity;self.m=m;self.parity_family=parity_family
        self.l_truncation=l_truncation;self.rotation_order=rotation_order
        self.evaluations=0
    def solve_r_branch(self,*,degree=8,bracket=(.5,.75),scan=13,xtol=5e-12,weighting="physical"):
        need(type(degree) is int and 3<=degree<=18 and 5<=scan<=41,"bounded radial controls")
        lo,hi=map(float,bracket)
        need(-2<lo<hi<2 and (lo>0 if self.m>0 else hi<0),"signed kappa bracket")
        n=degree+1;M=2*n
        x=.5*(1-np.cos(np.pi*(np.arange(M)+.5)/M))
        need(weighting in ("physical","column_row"),"row weighting")
        p=Pencil(self.background.coefficients,self.m,self.l_truncation,n,x,weighting);self.evaluations+=M
        calls=0
        def f(k):
            nonlocal calls
            calls+=1;need(calls<=150,"RESOURCE_LIMIT local pencil fits")
            return p.fit(k)[0]
        xs=np.linspace(lo,hi,scan);ys=np.array([f(k) for k in xs])
        # All sampled local minima are retained. Choose min residual, but
        # label is subject to reference profile and cutoff checks, not sorting.
        cand=[]
        for j in range(1,len(xs)-1):
            if ys[j]<=min(ys[j-1],ys[j+1]):
                r=minimize_scalar(f,bounds=(xs[j-1],xs[j+1]),method="bounded",options={"xatol":xtol,"maxiter":60})
                cand.append((float(r.x),float(r.fun)))
        if not cand:
            r=minimize_scalar(f,bounds=(lo,hi),method="bounded",options={"xatol":xtol,"maxiter":60})
            cand.append((float(r.x),float(r.fun)))
        k=min(cand,key=lambda v:v[1])[0];err,v,rank=p.fit(k)
        # Actual least-squares singular gap and omitted angular equations.
        testx=.5*(1-np.cos(np.pi*(np.arange(2*n+3)+.25)/(2*n+3)))
        t=Pencil(self.background.coefficients,self.m,self.l_truncation,n,testx,"physical");self.evaluations+=len(testx)
        checks=t.validate(k,v)
        xp=np.linspace(0.,1.,65);pro=p.profile(v,xp)
        qx,qw=np.polynomial.legendre.leggauss(2*n+8);qx=(qx+1)/2;qw/=2
        bg=sample_background(self.background.coefficients,qx);self.evaluations+=len(qx)
        data=p.profile(v,qx);weight=np.exp(bg["la"]-bg["phi"])*bg["H"]/(3*self.background.tov.compactness/(4*math.pi))
        E=0.;weights={}
        for l in p.ax:
            U,h=data["U",l],data["h",l];L=l*(l+1)
            weights["A"+str(l)]=float(qw@(weight*L*U**2));E+=float(qw@(weight*L*U*(U+h)))
        for l in p.pol:
            W,V=data["W",l],data["V",l];L=l*(l+1)
            weights["P"+str(l)]=float(qw@(weight*(bg["e2l"]*W**2+L*V**2)))
            E+=float(qw@(weight*((bg["e2l"]-4*qx*bg["gl"]/L)*W**2+L*V**2)))
        total=sum(weights.values());weights={s:z/total for s,z in weights.items()}
        cha=pattern_diagnostic(self.m,self.background.omega_rad_s,k,energy_integral=E)
        cha.update(harmonic_weights=weights,ancestor_ids=["G06_stationary_axial_current_subspace","G12_barotropic_polar_zero_constraint"],
           ancestor_status="DEGENERATE_SUBSPACE_ONLY_GLOBAL_KERNEL_UNRESOLVED",
           root_status="LOCAL_NEAR_ZONE_CANDIDATE",canonical_integral=E,canonical_energy_status="LEADING_ORDER_ESTIMATE")
        self.evaluations+=len(xp)+calls+1
        evidence=dict(background_id=self.background_id,coefficient_id=self.background.coefficients.identity,m=self.m,
            lmax=self.l_truncation,rotation_order=1,degree=degree,radial_fit_points=M,rows=len(p.A),columns=p.cols,
            fit_calls=calls+1,normalization=float(p.norm@v),rank=rank,unknowns_after_normalization=p.cols-1,
            max_offgrid_residual=max(checks.values()),offgrid=checks,scan=list(zip(xs.tolist(),ys.tolist())),local_candidates=cand,
            weighting=weighting,source=digest(__file__),scope="real conservative near-zone LAF equations, no global eigenvalue count or measured Im")
        return InertialMode(k,err,weights,cha,dict(x=xp.tolist(),**{s+str(l):f.tolist() for (s,l),f in pro.items()}),evidence)
