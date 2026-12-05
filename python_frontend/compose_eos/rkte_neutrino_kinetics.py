"""Independent quasiparticle NC diagnostics and ideal lepton mixture. No transport claim."""
import numpy as np
from scipy.special import expit
from scipy.integrate import quad
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
from .rkte_helmholtz import electron
HC=197.3269804;GF=1.1663787e-11;GA=1.2723;SW=.23129;MMU=105.6583755;Mmu=MMU
def muf(d,m,t):
    pF=HC*np.cbrt(3*np.pi**2*d);ef=np.hypot(pF,m)
    def density(mu):
        base=max(mu*mu-m*m,0)**1.5/(3*np.pi**2*HC**3) if mu>m else 0
        def dos(x):
            e=mu+t*x
            return e*np.sqrt(max((e-m)*(e+m),0)) if e>m else 0.
        c=quad(lambda x:expit(-x)*(dos(x)-dos(-x)),0,48,epsabs=1e-7,points=[min(48,max(0,(mu-m)/t))])[0]*t/(np.pi**2*HC**3)
        return base+c
    return brentq(lambda mu:density(mu)-d,m-50*t,ef+50*t,xtol=1e-10)

def blocking(n,m,T,q,order=48):
    """Static structure factor S(q), finite T, includes spin in density.
    Normalize by the same quadrature density, separately verify exact density.
    """
    pf=HC*np.cbrt(3*np.pi**2*n);mu=muf(n,m,T);vf=pf/np.hypot(pf,m)
    a,w=leggauss(order);b,v=leggauss(order)
    pmax=np.sqrt(max((mu+40*T)**2-m*m,1e-20))
    edges=np.unique(np.clip([0,pf-16*T/vf,pf,pf+16*T/vf,pmax],0,pmax))
    p=np.concatenate([(l+r)/2+(r-l)/2*a for l,r in zip(edges[:-1],edges[1:])])
    w=np.concatenate([(r-l)/2*w for l,r in zip(edges[:-1],edges[1:])])
    occ=expit((mu-np.hypot(p,m))/T);base=w*p*p*occ;norm=base.sum()
    q=np.atleast_1d(q);p2=p[None,:,None]**2+q[:,None,None]**2+2*p[None,:,None]*q[:,None,None]*b[None,None,:]
    out=expit((np.sqrt(np.maximum(p2,0.)+m*m)-mu)/T)
    s=np.einsum('p,qpz,z->q',base,out,v/2)/norm
    return s,float(norm/(np.pi**2*HC**3)/n-1)

def opacity(n,Y,T,Ee,masses,order=32):
    a,w=leggauss(24);q=Ee*np.sqrt(2*(1-a))
    sig=[];free=[];err=[]
    for d,m,CV,CA in [(n*(1-Y),masses[0],-.5,-GA/2),(n*Y,masses[1],.5-2*SW,GA/2)]:
        S,e=blocking(d,m,T,q,order)
        ds=GF*GF*Ee*Ee*HC*HC/(2*np.pi)*((1+a)*CV**2+(3-a)*CA**2)*(1-a)
        sig.append(float(d*np.dot(w,ds*S)*1e18))
        free.append(float(d*np.dot(w,ds)*1e18));err.append(abs(e))
    return sum(sig),sum(free),max(err)

def muons(n,Y):
    b=3*np.pi**2*HC**3*n*Y
    f=lambda mu:mu**3+max(mu*mu-MMU*MMU,0.)**1.5-b
    z=brentq(f,0,np.cbrt(b));nm=max(z*z-MMU*MMU,0.)**1.5/(3*np.pi**2*HC**3)
    return np.cbrt(b),z,nm/(n*Y)

def response(n,m,T,q,omega,order=24,mu=None):
    q,omega=np.broadcast_arrays(q,omega);d=q*q-omega*omega
    if np.any(d<=0):raise ValueError('strict spacelike q required')
    lo=.5*(-omega+q*np.sqrt(1+4*m*m/d))
    mu=muf(n,m,T) if mu is None else mu
    hi=np.maximum(lo+40*T,mu+np.maximum(0.,-omega)+40*T)
    ends=np.sort(np.stack([lo,hi,np.clip(mu-16*T,lo,hi),np.clip(mu+16*T,lo,hi),np.clip(mu-omega-16*T,lo,hi),np.clip(mu-omega+16*T,lo,hi)]),axis=0)
    x,w=leggauss(order);ans=np.zeros_like(q)
    for a,b in zip(ends[:-1],ends[1:]):
        e=(a+b)[...,None]/2+(b-a)[...,None]*x/2
        v=e*(e+omega[...,None])*expit((mu-e)/T)*expit((e+omega[...,None]-mu)/T)
        ans+=(b-a)/2*np.sum(v*w,axis=-1)
    return ans/(2*np.pi**2*HC**3*n*q)

def transport(n,Y,T,Ein,masses,order=24):
    x,w=leggauss(order);c,wa=leggauss(order)
    # split outgoing energy around elastic point and thermal scale;
    # upscattering tail cut at E+35T; inspect cutoff by convergence.
    ends=np.unique(np.clip([0.,Ein-6*T,Ein,Ein+6*T,Ein+16*T,Ein+35*T],0,Ein+35*T))
    Ep=np.concatenate([(a+b)/2+(b-a)/2*x for a,b in zip(ends[:-1],ends[1:])]);we=np.concatenate([(b-a)/2*w for a,b in zip(ends[:-1],ends[1:])])
    q=np.sqrt(Ein**2+Ep[:,None]**2-2*Ein*Ep[:,None]*c);om=Ein-Ep[:,None];total=0.
    for n0,m,CV,CA in [(n*(1-Y),masses[0],-.5,-GA/2),(n*Y,masses[1],.5-2*SW,GA/2)]:
        S=response(n0,m,T,q,om,order)
        ds=GF**2*HC**2*Ep[:,None]**2/(2*np.pi)*((1+c)*CV**2+(3-c)*CA**2)*(1-c)
        total+=n0*np.einsum('i,j,ij->',we,wa,ds*S)*1e18
    return float(total)

def mu_gas(T,mu,m=Mmu,order=64):
    # number, pressure, energy, susceptibility in MeV/fm units.
    x,w=leggauss(order);pm=np.sqrt(max((abs(mu)+40*T)**2-m*m,0.));pF=np.sqrt(max(mu*mu-m*m,0.))
    vf=max(pF/max(abs(mu),m),.03)
    edges=np.unique(np.clip([0.,pF-16*T/vf,pF,pF+16*T/vf,pm],0.,pm));v=np.zeros(4)
    for a,b in zip(edges[:-1],edges[1:]):
        p=(a+b)/2+(b-a)/2*x;en=np.hypot(p,m);f=expit((mu-en)/T);g=expit((-mu-en)/T)
        v+=(b-a)/2*np.array([np.dot(w,p*p*(f-g)),np.dot(w,p**4/(3*en)*(f+g)),np.dot(w,p*p*en*(f+g)),np.dot(w,p*p*(f*(1-f)+g*(1-g))/T)])
    return v/(np.pi**2*HC**3)

def electron_mu(T,mu):
    n=(mu**3+np.pi**2*mu*T*T)/(3*np.pi**2*HC**3)
    P=(mu**4/(12*np.pi**2)+mu*mu*T*T/6+7*np.pi**2*T**4/180)/HC**3
    return n,P,3*P,(3*mu**2+np.pi**2*T*T)/(3*np.pi**2*HC**3)

def share(n,Y,T,order=64):
    mu0=electron(n,Y,T)[0]
    def f(m):return electron_mu(T,m)[0]+mu_gas(T,m,order=order)[0]-n*Y
    mu=brentq(f,0.,float(mu0),xtol=1e-10)
    ne,pe,ee,ce=electron_mu(T,mu);nm,pm,em,cm=mu_gas(T,mu,order=order)
    return dict(mu=float(mu),Ye=float(ne/n),Ymu=float(nm/n),P=float(pe+pm),E=float(ee+em),s=float((ee+em+pe+pm-mu*(ne+nm))/(T*n)),charge_error=float(abs(ne+nm-n*Y)),sharing_hessian=float(n*(1/ce+1/cm)))
