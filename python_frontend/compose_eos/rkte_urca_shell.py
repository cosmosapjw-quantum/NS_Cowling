"""Near-Fermi-shell Urca kernel, natural energy units x=(E-mu)/(k_B T).
Constant angular matrix element and Fermi-surface DOS; linearized dispersions.
Exact upper-triangle layer geometry with neutrino momentum. NOT full RMF rate.
All derivatives in eta are at fixed Fermi momenta, T and velocities.
"""
import numpy as np
from scipy.special import expit
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.optimize import brentq,linprog
DREF=17*np.pi**4/60

def phase(z,d):
    """z^2 angle fraction and its z derivative, d=momentum excess / T."""
    z=np.maximum(z,0.)
    out=np.where(d>=z,z*z,np.where(d<=-z,0.,.5*z*(z+d)))
    dz=np.where(d>=z,2*z,np.where(d<=-z,0.,z+.5*d))
    return out,np.where(z>0,dz,0.)

def angular_exact(pn,pp,pl,k):
    """Exact angular fraction for constant matrix element, k>0.
    Relative to angle-allowed Fermi-surface result; valid arbitrary triangles.
    """
    return np.maximum(0,np.minimum(pn+k,pp+pl)-np.maximum(abs(pn-k),abs(pp-pl)))/(2*k)

class ShellKernel:
    def __init__(self, order=8, inner=20, cutoff=48.):
        # Fixed panel boundaries resolve the thermal occupancy factors.
        self.L=cutoff; self.order=order; self.inner=inner
        edges=np.unique(np.r_[-cutoff,[-32,-16,-8,-4,0,4,8,16,32],cutoff]);edges=edges[(edges>=-cutoff)&(edges<=cutoff)]
        x,w=leggauss(order);lo=edges[:-1,None];hi=edges[1:,None]
        a=((lo+hi)/2+(hi-lo)/2*x).ravel();wa=((hi-lo)/2*w).ravel()
        v,b=np.meshgrid(a,a,indexing='ij');self.v=v.ravel();self.b=b.ravel();self.w=(np.outer(wa,wa)*expit(-v)*expit(-b)).ravel()
        self.x,self.wx=leggauss(inner)
    def branch(self,margin,vel,eta=0.,sign=1):
        """sign +1 decay, -1 capture after all fermion deviations are reversed.
        u=x_n, v=-x_p, b=-x_l for decay; z=u+v+b+sign*eta.
        d=margin-sign*(u/v_n+v/v_p+b/v_l).
        Integrate u with exact breakpoints z=0 and d=+-z.
        """
        vn,vp,vl=map(float,vel)
        if not np.all(np.isfinite([margin,vn,vp,vl,eta])) or not all(0<x<=1 for x in vel): raise ValueError('finite margin and 0<v_i<=1 required')
        v,b,w=self.v,self.b,self.w
        a=-sign/vn; B=margin-sign*(v/vp+b/vl); h=v+b+sign*eta
        # d-z=(a-1)u+B-h, d+z=(a+1)u+B+h
        cuts=[np.full_like(h,-self.L),np.full_like(h,self.L),np.clip(-h,-self.L,self.L)]
        for den,num in [(a-1,B-h),(a+1,B+h)]:
            if abs(den)>1e-14:cuts.append(np.clip(-num/den,-self.L,self.L))
        cuts=np.sort(cuts,axis=0);total=np.zeros(2)
        for l,r in zip(cuts[:-1],cuts[1:]):
            half=(r-l)/2;u=((r+l)/2)[:,None]+half[:,None]*self.x
            z=u+h[:,None];d=a*u+B[:,None];p,dp=phase(z,d)
            q=(w*half)[:,None]*self.wx*expit(-u)
            total+=np.array([np.sum(q*p),np.sum(q*dp)])
        return total
    def response(self,margin,vel,eta=0.):
        d,dd=self.branch(margin,vel,eta,+1);c,dc=self.branch(margin,vel,eta,-1)
        return np.array([d,c,(d-c)/DREF,(dd+dc)/DREF])
    def balance(self,margin,vel,mu_ratio):
        if mu_ratio<=0:raise ValueError('positive MU ratio required')
        def f(e):return self.response(margin,vel,e)[2]+mu_ratio*mu_net(e)
        lo,hi=-40.,40.
        if f(lo)*f(hi)>=0:raise RuntimeError('balance bracket unresolved')
        eta=brentq(f,lo,hi,xtol=1e-9)
        return eta,self.response(margin,vel,eta)[3]+mu_ratio*mu_slope(eta)

def f5(x):return (x*x+np.pi**2)*(x*x+9*np.pi**2)*expit(-x)/24
MREF=4*quad(lambda z:z*f5(z),0,100,epsabs=1e-10)[0]
def mu_net(eta):return quad(lambda z:z*z*(f5(z-eta)-f5(z+eta)),0,100+abs(eta),epsabs=1e-8)[0]/MREF
def mu_slope(eta):return 2*quad(lambda z:z*(f5(z-eta)+f5(z+eta)),0,100+abs(eta),epsabs=1e-8)[0]/MREF

def tail_exponents(vel):
    """Laplace exponents on forbidden side m=-L; scale normalized to L=1."""
    a=1/np.asarray(vel,float)
    return 1/(a.max()-a.min()) if a.max()>a.min() else np.inf,1/(1+a.max())

def tail_lp(vel,sign):
    # u = u+ - u-, cost sum positive parts, sum u>=0,
    # (1-sign/v) dot u >= 1. All LP variables nonnegative.
    coeff=1-sign/np.asarray(vel,float)
    o=linprog([1]*3+[0]*3,A_ub=[[-1]*3+[1]*3,np.r_[-coeff,coeff]],b_ub=[0,-1],bounds=(0,None),method='highs')
    return o.fun if o.success else np.inf
