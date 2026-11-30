"""N08 independent smooth Cowling oracle. No production module imports.

All internal radii/masses are dimensionless in an explicitly recorded
geometric length L. EOS pressure/energy density are in 1/L². The reference
uses radial TOV DOP853 and a symmetric weak scalar eigenproblem, not the
production enthalpy geometry interpolator, DVODE W/V shooting, or Brent roots.
"""
from dataclasses import dataclass
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh,spsolve
from numpy.polynomial.legendre import leggauss

C_SI=299792458.
G_SI=6.67430e-11
C_KM_S=C_SI/1000
GM_SUN=1.3271244e20
MSUN_KM=GM_SUN/C_SI**2/1000

@dataclass(frozen=True)
class EOS:
    kind:str
    length_km:float
    constant_e:float=0.
    def __post_init__(self):
        if self.kind not in ("energy_n1","rest_mass_gamma2","constant_energy"):raise ValueError("unsupported analytic EOS")
        if not math.isfinite(self.length_km) or self.length_km<=0:raise ValueError("positive scale required")
        if self.kind=="constant_energy" and not 0<self.constant_e:raise ValueError("positive constant energy required")
    def state(self,h):
        """Return p,e,n,n*q, where q=d epsilon/dP and n'/n=-q Phi'.

        n is arbitrary multiplicative density scale (not physical number
        density); n*q is evaluated analytically, including at h=0.
        Nonnegative h only; the TOV event uses an explicit trial extension.
        """
        h=np.asarray(h,dtype=float)
        if not np.all(np.isfinite(h)) or np.any(h<0):raise ValueError("analytic enthalpy domain")
        if self.kind=="energy_n1":
            e=np.expm1(h/2);p=e*e
            return p,e,e/(1+e),.5/(1+e)
        if self.kind=="rest_mass_gamma2":
            rho=.5*np.expm1(h);p=rho*rho;e=rho+p
            return p,e,rho,.5+rho
        e=np.full_like(h,self.constant_e)
        return e*np.expm1(h),e,np.ones_like(h),np.zeros_like(h)

def energy_eos(scale_J_m3=1e35):
    if not math.isfinite(scale_J_m3) or scale_J_m3<=0:raise ValueError("positive energy scale")
    return EOS("energy_n1",C_SI**2/math.sqrt(G_SI*scale_J_m3)/1000)

def rest_mass_eos(K_SI=.01):
    if not math.isfinite(K_SI) or K_SI<=0:raise ValueError("positive K")
    return EOS("rest_mass_gamma2",math.sqrt(K_SI/G_SI)/1000)

def constant_eos(C,R_km=12.):
    if not 0<C<4/9:raise ValueError("constant density Buchdahl domain")
    return EOS("constant_energy",R_km,3*C/(4*math.pi)), -math.log((3-1/math.sqrt(1-2*C))/2)

@dataclass
class Background:
    eos:EOS
    hc:float
    hcut:float
    R:float
    M:float
    solution:object
    r0:float
    controls:dict
    def state(self,r):
        """Dimensionless radius; analytic central series below the ODE start."""
        r=np.asarray(r,dtype=float)
        if not np.all(np.isfinite(r)) or np.any(r<0) or np.any(r>self.R*(1+8*np.finfo(float).eps)):raise ValueError("radius outside reference domain")
        r=np.minimum(r,self.R)
        m,h=self.solution(np.maximum(r,self.r0))
        pc,ec,_,_=self.eos.state(self.hc)
        m=np.where(r<self.r0,4*math.pi*ec*r**3/3,m)
        h=np.where(r<self.r0,self.hc-2*math.pi*(ec/3+pc)*r*r,h)
        h=np.where(r==self.R,self.hcut,np.maximum(h,self.hcut))
        p,e,n,nq=self.eos.state(h)
        ratio=np.divide(m,r,out=np.zeros_like(r),where=r>0)
        em2l=1-2*ratio
        if np.any(em2l<=0):raise ValueError("invalid metric")
        gp=np.divide(m+4*math.pi*r**3*p,r*r*em2l,out=np.zeros_like(r),where=r>0)
        phi=.5*math.log1p(-2*self.M/self.R)+self.hcut-h
        return dict(r=r,m=m,h=h,p=p,e=e,n=n,nq=nq,Phi=phi,Lambda=-.5*np.log(em2l),g=gp)
    def summary(self):
        L=self.eos.length_km
        return dict(eos=self.eos.kind,length_km=L,hc=self.hc,surface_h=self.hcut,
                    R_km=self.R*L,M_geom_km=self.M*L,M_msun=self.M*L/MSUN_KM,
                    C=self.M/self.R,Hz_per_sigma=C_KM_S/(2*math.pi*L)*math.sqrt(self.M/self.R**3),
                    controls=self.controls)

def radial_background(eos,hc,*,hcut=0.,r0=1e-5,rtol=2e-11,atol=2e-13,max_step=.01):
    if not (math.isfinite(hc) and math.isfinite(hcut) and 0<=hcut<hc and 0<r0<.01):raise ValueError("invalid central/surface/start values")
    if not all(math.isfinite(v) and v>0 for v in (rtol,atol,max_step)):raise ValueError("invalid integration controls")
    pc,ec,_,_=eos.state(hc)
    if eos.kind=="energy_n1" and 2*ec>1:raise ValueError("acausal central energy-density polytrope")
    init=[4*math.pi*ec*r0**3/3,hc-2*math.pi*(ec/3+pc)*r0*r0]
    if init[1]<=hcut:raise ValueError("unresolved central start")
    def rhs(r,y):
        m,h=y
        # Trial continuation for event detection only; accepted background
        # ends at the exact requested hcut. No artificial exterior model.
        p,e,_,_=eos.state(max(h,0.))
        if r<=2*m:raise ValueError("trapped radial integration")
        return [4*math.pi*r*r*e,-(m+4*math.pi*r**3*p)/(r*(r-2*m))]
    def event(r,y):return y[1]-hcut
    event.terminal=True;event.direction=-1
    a=solve_ivp(rhs,(r0,100.),init,method="DOP853",events=event,rtol=rtol,atol=atol,
                max_step=max_step,dense_output=True)
    if not a.success or len(a.t_events[0])!=1:raise RuntimeError("no resolved surface event")
    R=float(a.t_events[0][0]);M=float(a.y_events[0][0,0])
    if not 0<2*M<R:raise RuntimeError("invalid reference star")
    return Background(eos,hc,hcut,R,M,a.sol,r0,dict(rtol=rtol,atol=atol,max_step=max_step,r0=r0,nfev=a.nfev))

def compactness_background(eos,C,*,hcut=0.,**controls):
    if eos.kind!="energy_n1" or not 0<C<.25:raise ValueError("energy polytrope compactness fixture only")
    # Frozen plan central energy ratio interval. Find a sign change on the
    # lower-density branch without reference to published mode frequencies.
    def bg(e):return radial_background(eos,2*math.log1p(e),hcut=hcut,**controls)
    def g(e):
        a=bg(e);return a.M/a.R-C
    lo,hi=1e-5,.49
    if g(lo)*g(hi)>=0:raise ValueError("compactness not bracketed in fixed interval")
    e,info=brentq(g,lo,hi,xtol=2e-13,rtol=1e-13,maxiter=64,full_output=True)
    if not info.converged:raise RuntimeError("compactness root not converged")
    a=bg(e);a.controls.update(central_epsilon_ratio=e,compactness_root_iterations=info.iterations,compactness_target=C)
    return a

def exact_uniform(C,h,radius_scale=1.):
    """Interior Schwarzschild solution, surface at r=1 in scale units."""
    if not 0<C<4/9:raise ValueError("invalid uniform compactness")
    h=np.asarray(h,float);hc=-math.log((3-1/math.sqrt(1-2*C))/2)
    if np.any(h<0) or np.any(h>hc+1e-15):raise ValueError("invalid uniform enthalpy")
    s=math.sqrt(1-2*C)
    r=np.sqrt(np.maximum(0,1-(s*(3-2*np.exp(-h)))**2)/(2*C))
    return r*radius_scale,C*r**3*radius_scale

def newtonian_n1(rho_c,K_SI=.01):
    """Lane-Emden n=1, Newtonian rest-mass density and P=K rho²."""
    if not 0<rho_c or not 0<K_SI:raise ValueError("positive density and K")
    a=math.sqrt(K_SI/(2*math.pi*G_SI));R=math.pi*a
    M=4*math.pi**2*a**3*rho_c
    return dict(a_m=a,R_m=R,M_kg=M,C=G_SI*M/(R*C_SI**2))

def newtonian_cowling_f(M_geom_km,R_km,ell=2):
    if not 0<M_geom_km<R_km/2 or ell<1:raise ValueError("positive regular star required")
    return C_KM_S/(2*math.pi)*math.sqrt(ell*M_geom_km/R_km**3)

def weak_matrices(bg,N,*,gauss=6,ell=2,include_surface=True):
    """Galerkin linear hat functions for U/r^ell, r in [0,R].

    With x=r/R, U=x^ell F. Integrating by parts once gives
    K=∫(a U' V' + b U V)dx; B=∫c U V dx + s U(1)V(1)
    and eigenvalue (omega R_phys/c)^2. Boundary mass s follows from
    DeltaP=0, not a fitted constant. Zero-pressure polytropes have s=0.
    This independent weak operator never calls production RHS/interpolators.
    """
    if type(N) is not int or not 16<=N<=16384 or ell!=2 or type(gauss) is not int or not 2<=gauss<=16:raise ValueError("invalid mesh or angular index")
    z,w=leggauss(gauss);t=(z+1)/2;wg=w/(2*N)
    x=(np.arange(N)[:,None]+t[None,:])/N
    a=bg.state((x*bg.R).reshape(-1));shape=x.shape
    n=a["n"].reshape(shape);nq=a["nq"].reshape(shape)
    phi=a["Phi"].reshape(shape);lam=a["Lambda"].reshape(shape)
    # Dimensionless r coordinate x; factor common scale of n cancels.
    A=x*x*n*np.exp(2*phi-lam)
    D=ell*(ell+1)*n*np.exp(2*phi+lam)
    B=x*x*nq*np.exp(lam)
    basis=np.stack((1-t,t),axis=-1)
    hats=basis[None,:,:]*x[:,:,None]**ell
    dhats=ell*x[:,:,None]**(ell-1)*basis[None,:,:]+x[:,:,None]**ell*np.array([-N,N])[None,None,:]
    ke=np.einsum("g,eg,egi,egj->eij",wg,A,dhats,dhats)+np.einsum("g,eg,egi,egj->eij",wg,D,hats,hats)
    be=np.einsum("g,eg,egi,egj->eij",wg,B,hats,hats)
    s=bg.state(np.array([bg.R]));surface=float(s["n"][0]*math.exp(s["Lambda"][0])/(bg.R*s["g"][0]))
    # A_s U_x' = lambda A_s exp(2Lambda-2Phi)/(R Phi') U_s.
    # At x=1, A_s=n exp(2Phi-Lambda) -> n exp(Lambda)/(R Phi').
    if include_surface:be[-1,1,1]+=surface
    i=np.stack((np.arange(N),np.arange(1,N+1)),axis=-1)
    row=np.repeat(i,2,axis=1).ravel();col=np.tile(i,(1,2)).ravel()
    K=coo_matrix((ke.ravel(),(row,col)),shape=(N+1,N+1)).tocsc()
    Bm=coo_matrix((be.ravel(),(row,col)),shape=(N+1,N+1)).tocsc()
    return K,Bm,surface

def nodes(y):
    y=np.asarray(y);p=float(np.max(abs(y)))
    if not p>0:raise RuntimeError("zero eigenfunction")
    a=y[np.abs(y)>1e-9*p]
    return int(np.count_nonzero(np.signbit(a[1:])!=np.signbit(a[:-1])))

def spectrum(bg,N=512,*,gauss=6,ell=2,modes=3,include_surface=True):
    """Independent symmetric pencil, sorted positive local eigenpairs."""
    K,B,s=weak_matrices(bg,N,gauss=gauss,ell=ell,include_surface=include_surface)
    if bg.eos.kind=="constant_energy":
        if s<=0 or not include_surface:raise ValueError("incompressible eigenproblem requires surface inertia")
        # B is rank one; avoid passing a singular mass matrix to eigsh.
        b=np.zeros(N+1);b[-1]=1.
        u=spsolve(K,b);lam=np.array([1/(s*u[-1])]);vec=u[:,None]
    else:
        if type(modes) is not int or not 1<=modes<min(8,N):raise ValueError("bounded mode count")
        # Deterministic nonzero starting vector; no published frequencies
        # or native outputs used as shifts or initial guesses.
        lam,vec=eigsh(K,k=modes,M=B,sigma=0.,which="LM",tol=5e-13,
                      v0=np.linspace(1.,2.,N+1),maxiter=5000)
        ix=np.argsort(lam);lam=lam[ix];vec=vec[:,ix]
    if np.any(~np.isfinite(lam)) or np.any(lam<=0):raise RuntimeError("nonpositive scalar eigenvalue")
    rows=[]
    x=np.linspace(0,1,N+1);mid=(np.arange(N)+.5)/N
    s_mid=bg.state(bg.R*mid)
    for j,l in enumerate(lam):
        a=vec[:,j];a=a/np.max(abs(a))
        U=x**ell*a
        # Piecewise analytic U_x', evaluate strictly inside cells; W and V
        # reconstructed only for nodal diagnostics, not solver RHS.
        Fmid=.5*(a[:-1]+a[1:])
        du=ell*mid**(ell-1)*Fmid+mid**ell*N*np.diff(a)
        W=-bg.R*mid*mid*np.exp(2*s_mid["Phi"]-s_mid["Lambda"])*du
        V=np.exp(2*bg.state(bg.R*x)["Phi"])*U
        vv=K@a;bb=l*(B@a);res=np.linalg.norm(vv-bb)/(np.linalg.norm(vv)+np.linalg.norm(bb))
        f=C_KM_S/(2*math.pi*bg.R*bg.eos.length_km)*math.sqrt(l)
        sig=math.sqrt(l/(bg.M/bg.R))
        rows.append(dict(eigenvalue_omega_R_over_c_squared=float(l),frequency_hz=f,sigma_bar=sig,
                         U_nodes=nodes(U),W_nodes=nodes(W),V_nodes=nodes(V),matrix_residual=float(res),
                         mass_norm=float(a@(B@a)),stiffness_norm=float(a@(K@a)),
                         profile=dict(x=x.tolist(),U=U.tolist(),W_mid=W.tolist(),V=V.tolist())))
    return dict(background=bg.summary(),N=N,gauss=gauss,surface_mass=s if include_surface else 0.,
                modes=rows,method="radial_DOP853_scalar_regularized_P1_Galerkin",
                independent_of_production=True,scope="smooth equilibrium-barotropic finite positive frequency; sampled eigenpairs, not global completeness")

def discrete_mp_eigenvalues(bg,N,*,gauss=6,count=2,dps=50):
    """High-precision independent inertia bisection of the *same* discrete
    tridiagonal pencil. Assembly and TOV are still binary64; this isolates
    algebraic root/eigensolver sensitivity, not continuum truncation error.
    """
    import mpmath as mp
    if bg.eos.kind=="constant_energy" or not 1<=count<=3 or not 30<=dps<=80:raise ValueError("positive-definite polytropic mass and bounded precision")
    K,B,_=weak_matrices(bg,N,gauss=gauss)
    with mp.workdps(dps):
        kd,ko,bd,bo=[[mp.mpf(float(x)) for x in v] for v in (K.diagonal(),K.diagonal(1),B.diagonal(),B.diagonal(1))]
        tiny=mp.power(10,-dps+5)
        def inertia(lam):
            p=kd[0]-lam*bd[0];negative=int(p<0)
            for i in range(1,len(kd)):
                if abs(p)<tiny:p=-tiny
                p=kd[i]-lam*bd[i]-(ko[i-1]-lam*bo[i-1])**2/p
                negative+=int(p<0)
            return negative
        assert inertia(mp.mpf(0))==0
        top=mp.mpf(1)
        for i in range(16):
            if inertia(top)>=count:break
            top*=2
        else:raise RuntimeError("bounded inertia bracket failed")
        result=[]
        for j in range(count):
            lo=mp.mpf(0);hi=top
            for k in range(100):
                mid=(lo+hi)/2
                if inertia(mid)<=j:lo=mid
                else:hi=mid
                if hi-lo<=mp.mpf("1e-22"):break
            l=(lo+hi)/2
            result.append(dict(eigenvalue_decimal=mp.nstr(l,32),bracket_width_decimal=mp.nstr(hi-lo,8),
                inertia_ends=[inertia(lo),inertia(hi)],frequency_hz=float(mp.mpf(C_KM_S)/(2*mp.pi*mp.mpf(bg.R)*mp.mpf(bg.eos.length_km))*mp.sqrt(l))))
    return dict(dps=dps,N=N,gauss=gauss,method="mpmath_LDL_inertia_bisection_binary64_assembled_pencil",modes=result,
                scope="arithmetic eigensolver cross-check only; not arbitrary precision continuum coefficients")

def integrate_newtonian_n1(rho_c,K_SI=.01):
    """Independent dimensionless numerical Lane-Emden solve."""
    a=newtonian_n1(rho_c,K_SI)
    z0=1e-5
    def rhs(z,y):return [y[1],-2*y[1]/z-y[0]]
    def event(z,y):return y[0]
    event.terminal=True;event.direction=-1
    s=solve_ivp(rhs,(z0,4.),[1-z0*z0/6,-z0/3],rtol=1e-12,atol=1e-14,
                method="DOP853",max_step=.02,events=event,dense_output=True)
    if not s.success or len(s.t_events[0])!=1:raise RuntimeError("Lane-Emden event unresolved")
    z=float(s.t_events[0][0]);d=float(s.y_events[0][0,1])
    return dict(R_m=a["a_m"]*z,M_kg=-4*math.pi*rho_c*a["a_m"]**3*z*z*d,
                xi_surface=z,nfev=s.nfev,profile_max_abs=float(np.max(abs(s.sol(np.linspace(z0,z,99))[0]-np.sinc(np.linspace(z0,z,99)/math.pi)))))
