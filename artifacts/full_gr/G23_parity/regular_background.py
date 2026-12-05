"""Experimental parity-preserving G22 interpolant; immutable raw packet, no default switch."""
from pathlib import Path
import hashlib,json,math
import numpy as np
from numpy.polynomial.chebyshev import chebvander,chebder
from numpy.polynomial import Polynomial
from scipy.interpolate import make_interp_spline,CubicSpline
from scipy.linalg import lstsq
from compose_modes.background_adapters import AxisymmetricBackground, need, readonly

VERSION="g22_regular_angular_center_v1"
SMOOTH=Polynomial([0,0,0,0,0,126,-420,540,-315,70])

class RegularBackground(AxisymmetricBackground):
    """Fit even angular polynomials, exact axis factor, regular core patch.
    The native fields are nu, alpha, beta-alpha, omega (mass-unit).
    Outer angular basis uses Chebyshev T_2j(mu), with (1-mu^2) for delta.
    Center uses polynomials in (x^2,x^2 mu^2), with x^2(1-mu^2) for delta.
    """
    def __init__(self,base,degree=24,k=5,rin=.045,rout=.12,core_degree=3):
        self.__dict__.update(base.__dict__)
        need(degree%2==0 and degree>=4 and k in (3,5) and 0<rin<rout<.2,"INVALID_REGULAR_PARAMETERS")
        self.base_identity=base.identity
        self.params=dict(version=VERSION,degree=degree,radial_spline_degree=k,inner=rin,outer=rout,core_degree=core_degree,
                         retained_grid=base.interpolation)
        self.interpolation=VERSION
        self.rin,self.rout,self.degree=rin,rout,degree
        self.identity=hashlib.sha256(json.dumps(dict(base=base.identity,parameters=self.params,
              implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),sort_keys=True).encode()).hexdigest()
        ix=slice(None) if base.interpolation=="all" else slice(0,None,2)
        self.ss=self.s[ix];self.xx=self.ss/(1-self.ss)
        mu=self.mu;rho,g,alpha,om=[self.data[key][ix] for key in ("rho_metric","gamma","alpha","omega")]
        vals=np.array([(rho+g)/2,alpha,(g-rho)/2-alpha,om])
        V=chebvander(mu,degree)[:,::2];Vd=V*(1-mu[:,None]**2)
        self.radial=[];self.angular_error=[]
        for j in range(4):
            A=Vd if j==2 else V
            fit=lstsq(A,vals[j].T,cond=1e-13)[0].T
            self.angular_error.append(float(np.max(abs(fit@A.T-vals[j]))))
            full=np.zeros((len(self.ss),degree+1));full[:,::2]=fit
            self.radial.append(make_interp_spline(self.ss,full,k=k,axis=0))
        # Regularity near origin, anchored to immutable central data.
        self.center=np.array([vals[0,0,0],vals[1,0,0],0.,vals[3,0,0]])
        self.powers=[(i,j) for i in range(core_degree+1) for j in range(i+1) if i>0]
        self.dpowers=[(i,j) for i in range(core_degree) for j in range(i+1)]
        sel=(self.xx>=.018)&(self.xx<=rout)
        z,u=np.meshgrid(self.xx[sel]/rout,mu,indexing="ij")
        Z=z.ravel();U=u.ravel()
        self.core=[]
        for j in range(4):
            powers=self.dpowers if j==2 else self.powers
            A=np.column_stack([Z**(2*i)*U**(2*l) for i,l in powers])
            if j==2:A*= (Z*Z*(1-U*U))[:,None]
            rhs=vals[j,sel].ravel()-self.center[j]
            self.core.append(lstsq(A,rhs,cond=1e-13)[0])
        # Keep exact root as the source of geometry; refresh the surface
        # interpolation from that root, even in signed mu.
        ms=np.linspace(0,1,129);rs=np.array([self.surface_root(float(u)) for u in ms])
        self.surface_mu=readonly(ms);self.surface_r=readonly(rs)
        self._surface=CubicSpline(np.r_[-ms[:0:-1],ms],np.r_[rs[:0:-1],rs])
    def _outer(self,s,mu,ds,dm):
        # chebder operates along the coefficient axis; evaluate pairwise.
        out=[]
        for j,sp in enumerate(self.radial):
            co=sp(s,nu=ds)
            def p(m):
                V=chebvander(mu,self.degree)
                # derivative coefficients padded by reducing degree
                d=chebder(co,m=m,axis=-1)
                return np.sum(V[...,:d.shape[-1]]*d,axis=-1)
            v=p(dm)
            if j==2:
                v=(1-mu*mu)*v
                if dm>=1:v-=2*dm*mu*p(dm-1)
                if dm>=2:v-=dm*(dm-1)*p(dm-2)
            out.append(v)
        return np.array(out)
    def _core_x(self,x,mu,dx,dm):
        z=x/self.rout
        ans=[]
        for j,co in enumerate(self.core):
            pw=self.dpowers if j==2 else self.powers
            val=np.zeros_like(x)
            if dx==dm==0:val+=self.center[j]
            for coef,(i,l) in zip(co,pw):
                terms=[(2*i,2*l,coef)] if j!=2 else [(2*i+2,2*l,coef),(2*i+2,2*l+2,-coef)]
                for q,b,c in terms:
                    if q<dx or b<dm:continue
                    fac=math.prod(range(q-dx+1,q+1))*math.prod(range(b-dm+1,b+1))
                    val+=c*fac*z**(q-dx)*mu**(b-dm)/self.rout**dx
            ans.append(val)
        return np.array(ans)
    def _core_s(self,s,mu,ds,dm):
        x=s/(1-s)
        if ds==0:return self._core_x(x,mu,0,dm)
        xp=1/(1-s)**2
        if ds==1:return xp*self._core_x(x,mu,1,dm)
        return xp*xp*self._core_x(x,mu,2,dm)+2/(1-s)**3*self._core_x(x,mu,1,dm)
    def native(self,s,mu,ds=0,dm=0):
        need(isinstance(ds,(int,np.integer)) and isinstance(dm,(int,np.integer)) and ds>=0 and dm>=0 and ds+dm<=2,
             "REGULAR_DERIVATIVE_ORDER")
        s,mu=np.broadcast_arrays(np.asarray(s,float),np.asarray(mu,float))
        self._check(s,mu)
        scalar=s.ndim==0;shape=s.shape
        s=s.ravel();mu=mu.ravel();x=s/(1-s)
        out=np.empty((4,len(s)))
        inside=x<=self.rin;outside=x>=self.rout;blend=~(inside|outside)
        if np.any(inside):out[:,inside]=self._core_s(s[inside],mu[inside],ds,dm)
        if np.any(outside):out[:,outside]=self._outer(s[outside],mu[outside],ds,dm)
        if np.any(blend):
            ss,mm=s[blend],mu[blend];q=(x[blend]-self.rin)/(self.rout-self.rin)
            w=SMOOTH(q)
            C=lambda k:self._core_s(ss,mm,k,dm)
            O=lambda k:self._outer(ss,mm,k,dm)
            v=(1-w)*C(ds)+w*O(ds)
            qp=1/((1-ss)**2*(self.rout-self.rin))
            if ds>=1:v+=ds*SMOOTH.deriv()(q)*qp*(O(ds-1)-C(ds-1))
            if ds==2:
                qpp=2/((1-ss)**3*(self.rout-self.rin))
                v+=(SMOOTH.deriv(2)(q)*qp*qp+SMOOTH.deriv()(q)*qpp)*(O(0)-C(0))
            out[:,blend]=v
        return out.reshape((4,)+shape)
    def potentials(self,s,mu,ds=0,dm=0):
        n,a,d,w=self.native(s,mu,ds,dm)
        return n-a-d,n+a+d,a,w
    def surface(self,mu):
        mu=np.asarray(mu,float);need(np.all(np.isfinite(mu)&(abs(mu)<=1)),"INVALID_ANGLE")
        return self._surface(mu)
