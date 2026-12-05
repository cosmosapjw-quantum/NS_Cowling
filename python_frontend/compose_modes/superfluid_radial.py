"""Decoupled counter-moving modes on a spherical npe GR background.

Gualtieri et al. (arXiv:1404.7512), Eqs. (64)-(66), (69). x=r/R
uses the full *stellar* R. U=x^l delta_mu_lm, k=omega R/c. Supplied
h and B must use coherent units (h*B dimensionless); Phi=nu/2,
Lambda=lambda/2. No metric/baryon radiation in this s=0 sector.
"""
from dataclasses import dataclass
from functools import cached_property

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.linalg import eigh
from scipy.optimize import brentq


@dataclass(frozen=True)
class CounterflowProfile:
    x: np.ndarray
    h: np.ndarray
    B: np.ndarray
    Phi: np.ndarray
    Lambda: np.ndarray
    outer: str = "crust"
    inner: str = "center"

    def __post_init__(self):
        for key in ("x", "h", "B", "Phi", "Lambda"):
            a = np.array(getattr(self,key),dtype=float,copy=True)
            if a.ndim != 1 or not np.isfinite(a).all():
                raise ValueError("nonfinite or nonvector profile: " + key)
            a.flags.writeable = False
            object.__setattr__(self,key,a)
        if (len(self.x)<4 or not all(a.shape==self.x.shape for a in (self.h,self.B,self.Phi,self.Lambda))
                or self.x[0]<0 or self.x[-1]>1 or np.any(np.diff(self.x)<=0)):
            raise ValueError("incompatible monotone radius profile")
        if (np.any(self.B>=0) or np.any(self.h[1:-1]<=0)
                or np.any(self.h<0) or np.any(-self.h*self.B*np.exp(-self.Phi)>1+1e-10)):
            raise ValueError("unstable, inactive interior or acausal counter-current coefficients")
        if self.inner=="center":
            if self.x[0]!=0 or self.h[0]<=0 or abs(self.Lambda[0])>1e-9:
                raise ValueError("regular center requires x=0, Lambda=0 and positive h")
        elif self.inner!="thermal" or self.x[0]==0 or self.h[0]!=0:
            raise ValueError("thermal inner boundary requires finite radius and h=0")
        if self.outer not in ("crust","thermal") or (self.outer=="crust")!=(self.h[-1]>0):
            raise ValueError("crust requires positive h; thermal surface requires h=0")

    @cached_property
    def splines(self):
        # Constant rescaling leaves eigenvalues, modes and local speeds invariant.
        scale = np.max(self.h)
        values = np.stack((self.h/scale,self.B*scale,self.Phi,self.Lambda),axis=-1)
        return PchipInterpolator(self.x,values,axis=0,extrapolate=False)

    def coefficients(self,x,ell):
        h,B,phi,lam = np.moveaxis(self.splines(x),-1,0)
        p = x*x*h*np.exp(-lam)
        q = ell*(ell+1)*h*np.exp(lam)
        w = -x*x*np.exp(lam-phi)/B
        return p,q,w


def _degree(ell):
    if type(ell) is not int or ell<0:
        raise ValueError("ell must be a nonnegative integer")


def counterflow_fem(profile,ell,*,cells=96,modes=3):
    """Conforming P1 weak form; finite-energy natural flux at each contact."""
    _degree(ell)
    if type(cells) is not int or not 8<=cells<=1024 or type(modes) is not int or not 1<=modes<cells:
        raise ValueError("unsupported mesh or mode count")
    nodes = np.linspace(profile.x[0],profile.x[-1],cells+1)
    qx,qw = np.polynomial.legendre.leggauss(6)
    shape = np.array([(1-qx)/2,(1+qx)/2])
    widths = np.diff(nodes)
    x = nodes[:-1,None]+widths[:,None]*(1+qx)/2
    p,q,w = profile.coefficients(x,ell)
    stiff = np.zeros((cells+1,cells+1))
    mass = np.zeros_like(stiff)
    j = np.arange(cells)
    for a in range(2):
        for b in range(2):
            grad_product = (1 if a==b else -1)/widths**2
            basis_product = shape[a]*shape[b]
            stiff[j+a,j+b] += (p*grad_product[:,None]+q*basis_product)@qw*widths/2
            mass[j+a,j+b] += (w*basis_product)@qw*widths/2
    # For ell>0 regularity sets U(0)=0. ell=0 keeps the physical constant
    # zero solution. A shell admits finite U at its inner thermal boundary.
    start = int(profile.inner=="center" and ell>0)
    lam,v = eigh(stiff[start:,start:],mass[start:,start:],subset_by_index=(0,modes-1))
    if ell==0:
        if abs(lam[0])>5e-9*max(1.,np.max(abs(lam))):
            raise ArithmeticError("constant null mode lost")
        lam[0]=0.
    if np.any(lam<0):
        raise ArithmeticError("negative eigenvalue of positive weak form")
    u = np.zeros((cells+1,modes))
    u[start:]=v
    for j in range(modes):
        peak = np.argmax(abs(u[:,j]))
        u[:,j] /= u[peak,j]
    return dict(k=np.sqrt(lam),x=nodes,U=u)


def shoot_counterflow(profile,ell,bracket,*,rtol=2e-9,max_step_fraction=.025,max_evaluations=60000):
    """Independent flux shooting, two-sided matching and off-mesh root refinement.

    The supplied k bracket must isolate one positive root. A thermal endpoint
    uses the regular branch (zero flux), excluding the logarithmic solution.
    """
    _degree(ell)
    lo, hi = map(float,bracket)
    if (not 0<lo<hi or not 0<rtol<.02 or not 0<max_step_fraction<=.2
            or type(max_evaluations) is not int or max_evaluations<1):
        raise ValueError("invalid positive root bracket or integration controls")
    a,b = float(profile.x[0]),float(profile.x[-1])
    width = b-a
    mid = (a+b)/2
    eps = 1e-6*width
    def start(edge,step,k):
        if edge==0:
            # U ~ x^ell. Keep U'=ell/x after choosing U=1 at eps.
            p,_,_ = profile.coefficients(step,ell)
            return step,[1.,p*ell/step]
        if edge==b and profile.outer=="crust":
            return edge,[1.,0.]
        _,_,w = profile.coefficients(edge,ell)
        x0=edge+step
        norm_hprime = profile.splines.derivative()(edge)[0]
        slope_p=edge**2*np.exp(-profile.splines(edge)[3])*norm_hprime
        if slope_p==0:
            raise ValueError("thermal shooting expects a simple zero of h")
        # h(edge)=0 exactly in the supplied endpoint samples (q=0).
        source=-k*k*w
        return x0,[1+step*source/slope_p,step*source]
    def residual(k):
        if k in residual_cache:
            return residual_cache[k]
        def rhs(x,state):
            nonlocal evaluations
            if evaluations>=max_evaluations:
                raise ArithmeticError("shooting RHS budget exhausted")
            evaluations+=1
            p,q,w=profile.coefficients(x,ell)
            return [state[1]/p,(q-k*k*w)*state[0]]
        vectors=[]
        for edge,dx in ((a,eps),(b,-eps)):
            x0,y0=start(edge,dx,k)
            sol=solve_ivp(rhs,(x0,mid),y0,method="DOP853",rtol=rtol,atol=rtol*1e-4,
                          max_step=width*max_step_fraction)
            if not sol.success:
                raise ArithmeticError(sol.message)
            v=sol.y[:,-1]
            vectors.append(v/np.linalg.norm(v))
        left,right=vectors
        residual_cache[k]=float(left[0]*right[1]-left[1]*right[0])
        return residual_cache[k]
    residual_cache={}
    evaluations=0
    root=brentq(residual,lo,hi,xtol=2e-11)
    return dict(k=root,residual=residual(root),rhs_evaluations=evaluations)
