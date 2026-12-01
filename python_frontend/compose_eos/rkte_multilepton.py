"""SFHo baryon free energy + independent ideal electron and muon charges.
T=k_B T in MeV, n fm^-3, f MeV/baryon. Normal homogeneous matter only.
The static stellar bridge uses beta-equilibrium isentropes and a declared
inherited crust; not kinetic stationarity or radiation-supported TOV.
"""
import math
from functools import lru_cache
import numpy as np
from scipy.interpolate import CubicSpline, CubicHermiteSpline, PchipInterpolator
from scipy.optimize import brentq
from scipy.special import expit
from numpy.polynomial.legendre import leggauss
from .rkte_helmholtz import HelmholtzEOS, electron, HC, MN, YS, YC, TS
from .rkte_lagrangian_star import EOS, polyfast
from .rkte_neutrino_kinetics import electron_mu
MMU=105.6583755
@lru_cache(maxsize=8)
def gauss(order):
    return leggauss(order)

def massive(T,mu,m=MMU,order=48):
    if T<=0 or mu<0:raise ValueError("positive T and nonnegative mu")
    x,w=gauss(order);pm=np.sqrt(max((mu+45*T)**2-m*m,0.))
    pf=np.sqrt(max(mu*mu-m*m,0.));vf=max(pf/max(mu,m),.025)
    ed=np.unique(np.clip([0.,pf-18*T/vf,pf,pf+18*T/vf,pm],0,pm))
    v=np.zeros(4)
    for a,b in zip(ed[:-1],ed[1:]):
        p=(a+b)/2+(b-a)/2*x;en=np.hypot(p,m)
        f=expit((mu-en)/T);g=expit((-mu-en)/T)
        v+=(b-a)/2*np.array([w@(p*p*(f-g)),w@(p**4/(3*en)*(f+g)),w@(p*p*en*(f+g)),w@(p*p*(f*(1-f)+g*(1-g))/T)])
    return v/(np.pi**2*HC**3)

def muon_at_density(nmu,T,order=48):
    if nmu<0:raise ValueError("negative net muon density")
    if nmu==0:mu=0.
    else:
        pf=HC*np.cbrt(3*np.pi**2*nmu)
        mu=brentq(lambda z:massive(T,z,order=order)[0]-nmu,0.,np.hypot(pf,MMU)+45*T,xtol=1e-10)
    return mu,massive(T,mu,order=order)

class BaryonFit:
    def __init__(self,rows,raw,degree=9,omit_T=None):
        initial=HelmholtzEOS(rows,raw,degree=degree)
        self.xx=initial.xx;self.fitrows=initial.fitrows;self.deg=degree
        a=self.fitrows;self.coeff=[]
        for x in self.xx:
            b=a[np.isclose(np.log(a[:,1]),x,rtol=0.,atol=1e-12)]
            if omit_T is not None:b=b[~np.isclose(b[:,0],omit_T)]
            t=b[:,0];y=b[:,2];z=(y-YC)/YS;u=(t/TS)**2
            V=np.einsum('ij,ik->ijk',np.stack([u**i for i in range(3)],1),np.stack([z**j for j in range(degree+1)],1)).reshape(len(b),-1)
            self.coeff.append(np.linalg.lstsq(V,MN*b[:,8],rcond=None)[0].reshape(3,degree+1))
        self.spl=CubicSpline(self.xx,np.array(self.coeff),axis=0);self.sd=self.spl.derivative()
    def vals(self,n,Y):
        x=math.log(n);z=(Y-YC)/YS
        if not (self.xx[0]-1e-10<=x<=self.xx[-1]+1e-10 and .02-1e-10<=Y<=.13+1e-10):
            raise ValueError(("core fit domain",n,Y))
        A=np.asarray(self.spl(x));D=np.asarray(self.sd(x))
        yp=np.array([z**i for i in range(self.deg+1)])
        yd=np.array([0.]+[i*z**(i-1)/YS for i in range(1,self.deg+1)])
        return A@yp,D@yp,A@yd
    def baryon(self,n,T,Y):
        a,d,b=self.vals(n,Y);u=(T/TS)**2;v=np.array([1.,u,u*u])
        return MN+a@v,n*d@v,-(2*a[1]+4*a[2]*u)*T/TS**2,b@v
    def matter(self,n,T,Ye,Ymu,order=48):
        Y=Ye+Ymu;fb,pb,sb,mb=self.baryon(n,T,Y)
        me,fe,pe,se=electron(n,Ye,T)
        mm,z=muon_at_density(n*Ymu,T,order)
        nm,pm,em,ch=z
        sm=(em+pm-mm*nm)/(T*n);fm=(mm*nm-pm)/n
        return dict(f=float(fb+fe+fm),p=float(pb+pe+pm),s=float(sb+se+sm),e=float(fb+fe+fm+T*(sb+se+sm)),mu_e=float(mb+me),mu_mu=float(mb+mm),mue=float(me),mumu=float(mm),Yp=float(Y))
    def beta(self,n,T,with_mu=True,order=48):
        def lep(Y):
            if not with_mu:
                m,fe,p,s=electron(n,Y,T);return m,Y,0.,fe,p,s
            mu=brentq(lambda m:electron_mu(T,m)[0]+massive(T,m,order=order)[0]-n*Y,0.,float(electron(n,Y,T)[0])+1e-6,xtol=1e-9)
            ne,pe,ee,_=electron_mu(T,mu);nm,pm,em,_=massive(T,mu,order=order)
            return mu,ne/n,nm/n,mu*Y-(pe+pm)/n,pe+pm,(ee+em+pe+pm-mu*n*Y)/(T*n)
        def residual(Y):return self.baryon(n,T,Y)[3]+lep(Y)[0]
        Y=brentq(residual,.02000001,.12999999,xtol=2e-11)
        mu,Ye,Ymu,fl,pl,sl=lep(Y);f,p,s,b=self.baryon(n,T,Y)
        return dict(n=float(n),T=float(T),Yp=float(Y),Ye=float(Ye),Ymu=float(Ymu),mu=float(mu),f=float(f+fl),s=float(s+sl),e=float(f+fl+T*(s+sl)),p=float(p+pl),affinity=float(-b-mu))
    def isentrope(self,n,s,with_mu=True,order=48):
        T=brentq(lambda T:self.beta(n,T,with_mu,order)['s']-s,.1,4.95,xtol=1e-9)
        return self.beta(n,T,with_mu,order)

class EquilibriumBarotrope(EOS):
    """Fixed s beta-equilibrated core and common inherited crust.
    Hermite interpolation of e with derivative p/n on log density.
    """
    def __init__(self,rows,raw,core,s,with_mu=True):
        super().__init__(rows,raw);self.sfix=s;self.xmax=math.log(core[-1]['n']);self.nmax=core[-1]['n']
        n=np.array([q['n'] for q in core]);x=np.log(n)
        self.joinlo=x[0];self.joinhi=math.log(.22)
        ee=[];pp=[];aux=[]
        for q in core:
            N=q['n'];xx=math.log(N);u=np.clip((xx-self.joinlo)/(self.joinhi-self.joinlo),0,1);w=u**3*(10-15*u+6*u*u);dw=30*u*u*(1-u)**2/(self.joinhi-self.joinlo)
            e0,p0,t0,_,y0=super().scalar(N,s)
            ee.append((1-w)*e0+w*q['e']);pp.append((1-w)*p0+w*q['p']+N*dw*(q['e']-e0))
            aux.append([(1-w)*t0+w*q['T'],(1-w)*y0+w*q['Ye'],w*q['Ymu']])
        self.spline=CubicHermiteSpline(x,ee,np.array(pp)/n,extrapolate=False)
        self.E=polyfast(self.spline);self.Pn=polyfast(self.spline.derivative())
        self.aux=PchipInterpolator(x,aux,axis=0)
        a=np.linspace(x[0],x[-1],max(2049,len(x)*8));p=np.exp(a)*self.spline.derivative()(a)
        if np.any(np.diff(p)<=0):raise ValueError(('nonmonotone blend',float(np.min(np.diff(p))),float(np.exp(a[np.argmin(np.diff(p))]))))
        self.pjoin=float(p[0]);self.pmax=float(p[-1]);self.inv=PchipInterpolator(np.log(p),a)
    def scalar(self,n,s,Y=None):
        if abs(s-self.sfix)>1e-12:raise ValueError("barotrope fixed entropy")
        x=math.log(n)
        if x<=self.joinlo:return super().scalar(n,s,None)
        if x>self.xmax+1e-10:raise ValueError('core domain')
        T,Ye,Ymu=self.aux(x)
        return self.E(x),n*self.Pn(x),float(T),0.,float(Ye+Ymu)
    def density(self,p,s,Y=None):
        if p<=0:return 0.
        if p<=self.pjoin:
            # base inversion on the qualified crust only
            return math.exp(brentq(lambda x:super(EquilibriumBarotrope,self).scalar(math.exp(x),s,None)[1]-p,-70.,self.joinlo,xtol=3e-12))
        if p>self.pmax:raise ValueError('pressure above table')
        x=float(self.inv(np.log(p)))
        return math.exp(brentq(lambda z:math.exp(z)*self.Pn(z)-p,max(self.joinlo,x-.02),min(self.xmax,x+.02),xtol=3e-12))
