"""Internal10: scalar Helmholtz reconstruction and Legendre-transform EOS.
Core: fit source SFHo baryonic free energy plus massless ideal e+- gas.
x=ln(n/fm^-3), T in MeV, s in k_B per baryon, Y charge per baryon.
Cubic density spline of coefficients, local polynomial in T^2 and Y.
Crust: inherited pressure-integrated low-T proxy, smooth blend of energies.
No muons, pairing, transport, or exact T=0 data.
"""
import numpy as np,math,json
from bisect import bisect_right
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
try:
 from .rkte_lagrangian_star import EOS,HC,MN
except ImportError:
 from rkte_lagrangian_star import EOS,HC,MN
YS=.04; YC=.075; TS=5.
def electron(n,Y,T):
    # massless e+- gas, exact within approximation; unique cubic root.
    a=np.pi**2*T*T; b=3*np.pi**2*HC**3*n*Y
    mu=np.cbrt(b)
    for _ in range(5):mu-=(mu**3+a*mu-b)/(3*mu**2+a)
    p=(mu**4/12+np.pi**2*mu**2*T*T/6+7*np.pi**4*T**4/180)/(np.pi**2*HC**3)
    s=(mu*mu*T/3+7*np.pi**2*T**3/45)/(HC**3*n)
    return mu,mu*Y-p/n,p,s
def hor(c,z):
    v=0.
    for a in reversed(c):v=v*z+a
    return v
class HelmholtzEOS(EOS):
    def __init__(self,rows,raw,cut=1e-6,degree=5,omit_T=None):
        super().__init__(rows,raw,cut=cut)
        a=raw[(raw[:,1]>=.1)&(raw[:,1]<=1.1)&(raw[:,2]>=.02)&(raw[:,2]<=.13)]
        T,n,Y=a[:,:3].T;self.fitrows=a.copy();self.deg=degree
        self.xx=np.log(np.unique(n));self.ncore_min=float(np.exp(self.xx[0]))
        self.xmax=np.log(.95);self.nmax=.95;self.blendlo=np.log(.12);self.blendhi=np.log(.20)
        self.coeff=[]
        for xi in self.xx:
            b=a[np.isclose(np.log(n),xi,atol=1e-12,rtol=0.)]
            if omit_T is not None:b=b[~np.isclose(b[:,0],omit_T)]
            t=b[:,0];y=b[:,2];z=(y-YC)/YS;u=(t/TS)**2
            V=np.einsum('ij,ik->ijk',np.stack([u**i for i in range(3)],1),np.stack([z**j for j in range(degree+1)],1)).reshape(len(b),-1)
            _,fe,_,_=electron(b[:,1],y,t)
            c=np.linalg.lstsq(V,MN*b[:,8]+fe,rcond=None)[0].reshape(3,degree+1)
            self.coeff.append(c)
        self.spl=CubicSpline(self.xx,np.array(self.coeff),axis=0);self.sd=self.spl.derivative()
        self._x=self.spl.x.tolist();self._c=self.spl.c.tolist();self._d=self.sd.c.tolist()
    def vals(self,n,Y):
        x=math.log(n);z=(Y-YC)/YS
        if not (self.xx[0]-1e-10<=x<=self.xx[-1]+1e-10 and .02-1e-10<=Y<=.13+1e-10):
            raise ValueError(('core fit domain',n,Y))
        # evaluate coefficients in Y and x, first derivatives.
        j=min(max(bisect_right(self._x,x)-1,0),len(self._x)-2);h=x-self._x[j]
        A=np.asarray(self.spl(x));D=np.asarray(self.sd(x))
        yp=np.array([z**i for i in range(self.deg+1)]);yd=np.array([0.]+[i*z**(i-1)/YS for i in range(1,self.deg+1)])
        return A@yp,D@yp,A@yd
    def helm(self,n,T,Y):
        a,d,b=self.vals(n,Y);u=(T/TS)**2;v=np.array([1.,u,u*u])
        f=MN+a@v;S=-(2*a[1]+4*a[2]*u)*T/TS**2;cv=-(2*a[1]+12*a[2]*u)*T/TS**2
        return f,n*(d@v),S,cv,b@v
    def core(self,n,s,Y):
        a,d,b=self.vals(n,Y)
        # invert s=-f_T, with a checked monotone root.
        alpha=-2*a[1]/TS**2; beta=-4*a[2]/TS**4
        if alpha<=0 or alpha+3*beta*TS**2<=0:raise ValueError(('negative heat capacity',n,Y,alpha,beta))
        t=s/alpha
        for _ in range(6):t-=(alpha*t+beta*t**3-s)/(alpha+3*beta*t*t)
        if not (0<=t<=TS and abs(alpha*t+beta*t**3-s)<1e-9):raise ValueError(('entropy inverse',n,s,Y,t))
        u=(t/TS)**2;v=np.array([1.,u,u*u])
        return MN+a@v+t*s,n*(d@v),t,b@v
    def scalar(self,n,s,Y=None):
        if Y is None:raise ValueError('explicit Lagrangian composition required')
        x=math.log(n)
        if x<=self.blendlo:return super().scalar(n,s,Y)
        v=self.core(n,s,Y)
        if x>=self.blendhi:return *v,Y
        e,p,t,mu,_=super().scalar(n,s,Y)
        u=(x-self.blendlo)/(self.blendhi-self.blendlo);w=u**3*(10+u*(-15+6*u));dw=30*u*u*(1-u)**2/(self.blendhi-self.blendlo)
        return (1-w)*e+w*v[0],(1-w)*p+w*v[1]+n*dw*(v[0]-e),(1-w)*t+w*v[2],(1-w)*mu+w*v[3],Y
    def state(self,n,s,Y=None):
        if np.ndim(n)==0:return self.scalar(float(n),float(s),Y)
        a,b,c=np.broadcast_arrays(n,s,Y)
        return tuple(np.array([self.scalar(float(x),float(y),float(z)) for x,y,z in zip(a.ravel(),b.ravel(),c.ravel())]).T.reshape((5,)+a.shape))
    def density(self,p,s,Y=None):
        if p<=0:return 0.
        guess=self.xmin+np.log(p/self.pmin)/self.gamma if p<self.pmin else float(self.qinv(np.clip(np.log(p),np.log(self.pmin),np.log(self.rawcold[-1,3]))))
        def f(x):return self.scalar(math.exp(x),s,Y)[1]-p
        xmax=self.xmax if .02<=Y<=.13 else self.blendlo
        if f(xmax)<0:raise ValueError(("pressure outside composition-qualified domain",p,s,Y))
        lo=max(-70.,min(xmax-.01,guess-.18));hi=min(xmax,guess+.18)
        if lo>=hi:lo=hi-.5
        if f(lo)>0:lo=-70.
        if f(hi)<0:hi=xmax
        if f(lo)>0 or f(hi)<0:raise ValueError(('pressure inversion',p,s,Y))
        return math.exp(brentq(f,lo,hi,xtol=5e-12))
