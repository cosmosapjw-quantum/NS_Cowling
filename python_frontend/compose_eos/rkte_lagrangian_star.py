"""Source-calibrated isentropic / Lagrangian-profile stars.
All local thermodynamic quantities in MeV and fm^-3, r,m,a in km.
a = G*m_n*N_enclosed/c^2 in km. s in k_B/baryon, T in MeV.
Cold base is pressure-integrated 0.1 MeV SFHo npe; no muons.
Tail and thermal/chemical fits are declared model approximations.
"""
import numpy as np
import math
from bisect import bisect_right
from scipy.interpolate import PchipInterpolator, CubicSpline
from scipy.optimize import brentq
from scipy.integrate import solve_ivp, simpson
MN=939.56535; HC=197.3269804; ME=.51099895
G=6.67430e-11; C=299792458.; MS=1.98847e30
CONV=G/C**4*1.602176634e32*1e6
MSKM=G*MS/C**2/1000
def polyfast(p):
    x=p.x.tolist();c=p.c.T.tolist()
    def f(v):
       j=min(max(bisect_right(x,v)-1,0),len(c)-1);u=v-x[j];z=0.
       for k in c[j]:z=z*u+k
       return z
    return f
class EOS:
 def __init__(self,rows,raw,cut=1e-6,gamma=4/3):
    a=np.array([r for r in rows if r[0]==.1 and r[2] is not None and r[1]>=cut]);n=a[:,1];p=a[:,3]
    self.nmin=n[0];self.nmax=n[-1];self.xmin=np.log(n[0]);self.xmax=np.log(n[-1]);self.gamma=gamma
    self.pmin=p[0];self.qmin=p[0]/n[0];self.q=PchipInterpolator(np.log(n),p/n);self.qd=self.q.derivative();self.I=self.q.antiderivative()
    k=np.argmin(abs(n-.33113112));self.eanchor=a[k,4]/n[k];self.Ianchor=self.I(np.log(n[k]))
    self.emin=self.eanchor+self.I(self.xmin)-self.Ianchor
    self.evac=self.emin-self.qmin/(gamma-1)
    self.Y=PchipInterpolator(np.log(n),a[:,2]);self.Yd=self.Y.derivative()
    h=np.array([r for r in rows if r[0]==1. and r[2] is not None and r[1]>=.1584]);self.xh=np.log(h[:,1]);self.x0=self.xh[0]
    self.B=CubicSpline(self.xh,np.log(1/(2*h[:,5])));self.Bd=self.B.derivative()
    # H=-d(chemical affinity)/dY at cold beta equilibrium.
    H=[]
    for N in h[:,1]:
       z=raw[(raw[:,0]==.1)&(raw[:,1]==N)]; y=float(self.Y(np.log(N)));pf=HC*np.cbrt(3*np.pi**2*N*y)
       H.append(MN*PchipInterpolator(z[:,2],z[:,6]).derivative()(y)+pf**2/(3*y*np.hypot(pf,ME)))
    if min(H)<=0:raise ValueError('negative core composition Hessian')
    self.H=CubicSpline(self.xh,np.log(H));self.Hd=self.H.derivative()
    self.bl=np.log(.08);self.bh=self.x0
    self.qinv=PchipInterpolator(np.log(p),np.log(n))
    self.rawcold=a
    self._q=polyfast(self.q);self._qd=polyfast(self.qd);self._I=polyfast(self.I)
    self._Y=polyfast(self.Y);self._Yd=polyfast(self.Yd)
    self._B=polyfast(self.B);self._Bd=polyfast(self.Bd);self._H=polyfast(self.H);self._Hd=polyfast(self.Hd)
 def smooth(self,x):
    t=np.clip((x-self.bl)/(self.bh-self.bl),0.,1.);w=t**3*(10+t*(-15+6*t))
    dw=30*t*t*(1-t)**2/(self.bh-self.bl)
    return w,dw
 def props(self,n):
    # scalar or vector, log derivatives. n>0.
    x=np.log(n);xx=np.maximum(x,self.xmin)
    low=x<self.xmin
    q=np.where(low,self.qmin*np.exp((self.gamma-1)*(x-self.xmin)),self.q(xx))
    qd=np.where(low,(self.gamma-1)*q,self.qd(xx))
    e=np.where(low,self.evac+q/(self.gamma-1),self.eanchor+self.I(xx)-self.Ianchor)
    y=self.Y(xx);yd=np.where(low,0,self.Yd(xx))
    w,wd=self.smooth(x)
    # Extend log b and log H linearly from first core point before taper.
    lx=np.maximum(x,self.x0)
    bc=self.B(lx)+np.minimum(x-self.x0,0)*self.Bd(self.x0)
    bcd=self.Bd(lx)
    bt=self.B(self.x0)+(2/3)*(x-self.x0)
    b=np.exp(w*bc+(1-w)*bt);bd=b*(wd*(bc-bt)+w*bcd+(1-w)*2/3)
    hc=np.exp(self.H(lx)+np.minimum(x-self.x0,0)*self.Hd(self.x0))
    H=w*hc;Hd=(wd+w*self.Hd(lx))*hc
    return e,q,qd,y,yd,b,bd,H,Hd
 def scalar(self,n,s,Y=None):
    x=math.log(n)
    if x<self.xmin:
       q=self.qmin*math.exp((self.gamma-1)*(x-self.xmin));e=self.evac+q/(self.gamma-1);y=self._Y(self.xmin);yd=0.
    else:
       q=self._q(x);e=self.eanchor+self._I(x)-self.Ianchor;y=self._Y(x);yd=self._Yd(x)
    t=max(0.,min(1.,(x-self.bl)/(self.bh-self.bl)));w=t*t*t*(10+t*(-15+6*t));wd=30*t*t*(1-t)**2/(self.bh-self.bl)
    lx=max(x,self.x0);bc=self._B(lx)+min(x-self.x0,0.)*self._Bd(self.x0);bcd=self._Bd(lx);bt=self._B(self.x0)+(2/3)*(x-self.x0)
    b=math.exp(w*bc+(1-w)*bt);bd=b*(wd*(bc-bt)+w*bcd+(1-w)*2/3)
    hc=math.exp(self._H(lx)+min(x-self.x0,0.)*self._Hd(self.x0));H=w*hc;Hd=(wd+w*self._Hd(lx))*hc
    z=0. if Y is None else Y-y
    return e+b*s*s+.5*H*z*z,n*(q+bd*s*s+.5*Hd*z*z-H*z*yd),2*b*s,H*z,y
 def state(self,n,s,Y=None):
    if np.ndim(n)==0:return self.scalar(float(n),float(s),Y)
    e,q,_,y,yd,b,bd,H,Hd=self.props(n)
    if Y is None:Y=y
    z=Y-y
    return (e+b*s*s+.5*H*z*z,n*(q+bd*s*s+.5*Hd*z*z-H*z*yd),2*b*s,H*z,y)
 def density(self,p,s,Y=None):
    if p<=0:return 0.
    # Explicit domain. Bracket using cold inverse or analytic tail.
    guess=self.xmin+np.log(p/self.pmin)/self.gamma if p<self.pmin else float(self.qinv(np.clip(np.log(p),np.log(self.pmin),np.log(self.rawcold[-1,3]))))
    def f(x):return self.scalar(math.exp(x),s,Y)[1]-p
    lo=max(-70.,guess-.5);hi=min(self.xmax,guess+.5)
    if f(lo)>0:lo=-70.
    if f(hi)<0:hi=self.xmax
    if f(lo)>0 or f(hi)<0:raise ValueError(('pressure inversion outside EOS',p,s,Y))
    return np.exp(brentq(f,lo,hi,xtol=3e-12))
 def audit(self):
    a=self.rawcold;E=self.props(a[:,1])[0];rel=(E-a[:,4]/a[:,1])/a[:,4]*a[:,1]
    n=np.geomspace(self.nmin,self.nmax,1200)
    res={}
    for s in [0,.04,.08,.10]:
       e,p,T,_,y=self.state(n,s)
       cs=np.gradient(p,n)/np.gradient(n*e,n)
       res[str(s)]=dict(min_dp=float(np.min(np.diff(p))),min_cs2=float(cs.min()),max_cs2=float(cs.max()),max_T=float(T.max()))
    return dict(max_cold_energy_rel=float(max(abs(rel))),vacuum_energy_MeV=float(self.evac),core_H_range=[float(np.exp(self.H(self.xh)).min()),float(np.exp(self.H(self.xh)).max())],paths=res)
def star(eos,nc,sfun,Yfun=None,rtol=2e-8,max_step=.16,pstop=0.,nprofile=401):
    s0=float(sfun(0.));y0=None if Yfun is None else float(Yfun(0.));ec,pc,*_=eos.scalar(nc,s0,y0)
    r0=1e-5;m0=4*np.pi/3*r0**3*nc*ec*CONV;a0=4*np.pi/3*r0**3*nc*MN*CONV
    def rhs(r,z):
       m,x,a,nu=z;s=float(sfun(a));Y=None if Yfun is None else float(Yfun(a))
       p=max(x,0.)**4;B=1-2*m/r
       if B<=0:raise ValueError('horizon')
       dnu=(m+4*np.pi*r**3*p*CONV)/(r*r*B)
       if x<=0.:
          # P~K n^(4/3), finite derivative of P^(1/4). Used only in event trial.
          if eos.gamma!=4/3:raise ValueError('surface continuation requires gamma=4/3')
          return [0.,-eos.evac*eos.nmin/eos.pmin**.75*dnu/4,0.,dnu]
       n=eos.density(p,s,Y);e,*_=eos.scalar(n,s,Y);rho=n*e
       return [4*np.pi*r*r*CONV*rho,-(rho+p)*dnu/(4*x**3),4*np.pi*r*r*CONV*MN*n/np.sqrt(B),dnu]
    def event(r,z):return z[1]-pstop**.25
    event.terminal=True;event.direction=-1
    sol=solve_ivp(rhs,(r0,60.),[m0,pc**.25,a0,0.],rtol=rtol,atol=[rtol*1e-3,rtol*1e-3,rtol*1e-3,rtol*1e-3],max_step=max_step,events=event,dense_output=True,method='DOP853')
    if not sol.success or len(sol.t_events[0])!=1:raise RuntimeError(sol.message)
    R=sol.t[-1];m,x,A,nu=sol.y[:,-1];shift=.5*np.log(1-2*m/R)-nu
    # sample at fixed enclosed baryon labels, including center and surface.
    rr=np.unique(np.r_[r0, np.linspace(r0,R, max(nprofile*4,501)), R])
    aa=sol.sol(rr)[2];mask=np.r_[True,np.diff(aa)>0];ainv=PchipInterpolator(aa[mask],rr[mask],extrapolate=False)
    ag=np.linspace(0,A,nprofile);rgrid=ainv(np.clip(ag,aa[mask][0],aa[mask][-1]));z=sol.sol(rgrid)
    ns=[];ts=[];ys=[];muc=[];ss=[];ps=[];ee=[]
    for k,ak in enumerate(ag):
       s=float(sfun(ak));Y=None if Yfun is None else float(Yfun(ak));p=max(z[1,k],0.)**4
       if k==nprofile-1 and pstop==0.:n=0.;e=eos.evac;temp=mu=0.;y=float(eos.Y(eos.xmin)) if Y is None else Y;p=0.
       else:
         n=eos.density(p,s,Y);e,_,temp,mu,y=eos.scalar(n,s,Y);y=y if Y is None else Y
       ns.append(n);ts.append(temp);ys.append(y);muc.append(mu);ss.append(s);ps.append(p);ee.append(e)
    return dict(nc=float(nc),M=float(m/MSKM),R=float(R),Mb=float(A/MSKM),A=float(A),pstop=pstop,profile=np.column_stack([ag,rgrid,z[0]/MSKM,ns,ts,ys,ss,muc,z[3]+shift,ps,ee]))
def match(eos,target,sfun,Yfun=None,bracket=(.22,.92),**kw):
    cache={}
    trial=dict(kw);trial["nprofile"]=3
    def f(nc):
       z=star(eos,nc,sfun,Yfun,**trial);cache[nc]=z;return z['Mb']-target
    nc=brentq(f,*bracket,xtol=3e-10)
    return star(eos,nc,sfun,Yfun,**kw)
def energy_variation(z,ds,dy):
    a,r,m,n,T,Y,s,mu,nu,p,e=z['profile'].T
    return simpson(np.exp(nu)*(T*ds(a)+mu*dy(a)),x=a)/(MN*MSKM)

def first_law_mass_variation(z,ds,dy,dMb=0.,dR=0.):
    """First variation in solar-mass units, with finite-pressure wall term.
    The profile is in geometric baryon-rest-mass coordinates a (km).
    At a nonzero pressure cutoff the wall is formal, not a vacuum surface.
    """
    a,r,m,n,T,Y,s,mu,nu,p,e=z['profile'][-1]
    h=e+(p/n if n>0 else 0.)
    return energy_variation(z,ds,dy)+np.exp(nu)*h/MN*dMb-4*np.pi*r*r*p*CONV/MSKM*dR

def thermal_shift_state(eos,n,s,Y,k,kd):
    """Candidate energy with equilibrium Y0(n)+k(n)s^2, kd=d k/d log n.
    Retain all derivatives of this shifted equilibrium. Not used in baseline runs.
    """
    e,q,qd,y,yd,b,bd,H,Hd=eos.props(n)
    z=Y-y-k*s*s
    return e+b*s*s+.5*H*z*z,n*(q+bd*s*s+.5*Hd*z*z-H*z*(yd+kd*s*s)),2*s*(b-H*k*z),H*z
