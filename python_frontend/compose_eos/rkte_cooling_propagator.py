"""Time-dependent passive radial FEM. Time at infinity [s]; T is k_B Tinf [MeV].
Input archived quadrature from RKTE Internal04, cold background, no thermal feedback.
Mass-normalized nodal q; v = dq/dt; local y = sqrt(n*kg) L^T x (H=L L^T).
Two-stage L-stable SDIRK in log cooling coordinate. No diagonalization of changing R.
"""
from __future__ import annotations
import numpy as np
from scipy.linalg import solve_banded, eigh_tridiagonal
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from .rkte_nonauto import GAMMA,sdirk2_step
C=299792.458

def tridot(d,o,x):
    r=d*x;r[:-1]+=o*x[1:];r[1:]+=o*x[:-1];return r

def solve_tri(d,o,b):
    ab=np.zeros((3,len(d)));ab[0,1:]=o;ab[1]=d;ab[2,:-1]=o
    return solve_banded((1,1),ab,b,check_finite=False)

def gate(x,interp,lo):
    xx=-np.abs(x);v=np.exp(interp(np.maximum(xx,lo)));v=np.where(xx<lo,0.,v)
    return np.where(x>=0,1-v,v)

class RadialSystem:
    def __init__(self,q,m,kernels):
        self.q=q;self.m=m;self.N=len(m);self.i=q['i'].astype(int);i=self.i
        if np.any(i<0) or np.any(i>=self.N-1):raise ValueError('bad element index')
        self.kernels=[(PchipInterpolator(k['margin'],np.log(k['slope'])),k['margin'][0]) for k in kernels]
        md=np.sqrt(m['Md']);self.md=md;self.massd=np.ones(self.N);self.masso=m['Mo'][:-1]/(md[:-1]*md[1:]);
        self.D0=np.sign(q['g01'])*np.sqrt(q['g0'])/md[i];self.D1=np.sqrt(q['g1'])/md[i+1]
        a=q['H11'];b=q['H12'];c=q['H22'];active=a>0
        self.l11=np.sqrt(np.where(active,a,1.));self.l21=np.where(active,b/self.l11,0.);self.l22=np.sqrt(np.where(c>0,c-self.l21**2,1.));self.detH=(self.l11*self.l22)**2
        nkg=np.sqrt(q['n']*q['kg']);self.k=np.stack([nkg*q['d1']/self.l11,nkg*(q['d2']-self.l21*q['d1']/self.l11)/self.l22],axis=1)
        self.k[~active]=0.;self.k[c<=0,1]=0.;self.kf=q['kg']*q['Kf'];self.k0=self.kf-np.sum(self.k*self.k,axis=1)
        self.gd,self.go=self._assemble_gravity();self.af=self.assemble(self.kf);self.a0=self.assemble(self.k0)
        self.lapse=np.exp(q['nu'])
    def _assemble_gravity(self):
        q=self.q;i=self.i;v=self.md
        d=-(np.bincount(i,q['Q']*q['m0'],minlength=self.N)+np.bincount(i+1,q['Q']*q['m1'],minlength=self.N))/v**2
        o=-np.bincount(i,q['Q']*q['m01'],minlength=self.N-1)/(v[:-1]*v[1:]);return d,o
    def assemble(self,K):
        i=self.i
        d=self.gd+np.bincount(i,K*self.D0**2,minlength=self.N)+np.bincount(i+1,K*self.D1**2,minlength=self.N)
        o=self.go+np.bincount(i,K*self.D0*self.D1,minlength=self.N-1);return d,o
    def D(self,x):return self.D0*x[self.i]+self.D1*x[self.i+1]
    def DT(self,u):return np.bincount(self.i,self.D0*u,minlength=self.N)+np.bincount(self.i+1,self.D1*u,minlength=self.N)
    def rates(self,T):
        q=self.q;theta=T/.1;loc=T/self.lapse;me=q['DUe0']*theta**4*gate(q['margin_e']/loc,*self.kernels[0])+q['MUe']*theta**6;mm=q['DUmu0']*theta**4*gate(q['margin_mu']/loc,*self.kernels[1])+q['MUmu']*theta**6
        me*=self.lapse;mm*=self.lapse
        r11=me*self.l11**2+mm*self.l21**2;r12=mm*self.l21*self.l22;r22=mm*self.l22**2
        return r11,r12,r22,me*mm*self.detH
    @staticmethod
    def J(r,h,x):
        a,b,c,det=r;den=1+h*(a+c)+h*h*det
        return np.stack([((1+h*c)*x[:,0]-h*b*x[:,1])/den,((1+h*a)*x[:,1]-h*b*x[:,0])/den],axis=1)
    def response(self,r,s):
        jk=self.J(r,1/s,self.k);return self.k0+np.sum(self.k*jk,axis=1)
    def mode(self,T):
        r=self.rates(T)
        def eigen(s,vec=False):
            a,b=self.assemble(self.response(r,s));a+=(s/C)**2*self.massd;b+=(s/C)**2*self.masso
            z=eigh_tridiagonal(a,b,select='i',select_range=(0,0),eigvals_only=not vec,tol=1e-18,lapack_driver='stebz')
            return z if vec else float(z[0])
        s=np.exp(brentq(lambda x:eigen(np.exp(x)),-45,12,xtol=1e-10));e,v=eigen(s,True);q=v[:,0];q*=np.sign(q@self.md) or 1.;
        q/=np.sqrt(q@tridot(self.massd,self.masso,q));y=(self.k-self.J(r,1/s,self.k))*self.D(q)[:,None]
        return s,(q,s*q,y)
    def stage(self,state,r,h,static=False):
        q,v,y=state;jy=self.J(r,h,y);jk=self.J(r,h,self.k);K=self.k0+np.sum(self.k*jk,axis=1);d,o=self.assemble(K)
        rhs=self.DT(np.sum(self.k*jy,axis=1))
        if not static:
            f=1/(h*C)**2;d+=f*self.massd;o+=f*self.masso;rhs+=f*tridot(self.massd,self.masso,q+h*v)
        qn=solve_tri(d,o,rhs);yn=jy+(self.k-jk)*self.D(qn)[:,None];vn=(qn-q)/h
        return qn,vn,yn
    def equilibrate_mechanics(self,y):
        return solve_tri(*self.af,self.DT(np.sum(self.k*y,axis=1)))
    def energy(self,state):
        q,v,y=state;w=y-self.k*self.D(q)[:,None]
        return .5*(v@tridot(self.massd,self.masso,v)/C**2+q@tridot(*self.a0,q)+np.sum(w*w))
    def dissipation(self,state,r):
        q,v,y=state;w=y-self.k*self.D(q)[:,None];a,b,c,_=r
        return np.sum(a*w[:,0]**2+2*b*w[:,0]*w[:,1]+c*w[:,1]**2)
    def norm(self,q):return np.sqrt(q@tridot(self.massd,self.masso,q))
    def propagate(self,clock,steps,T_hi=.1,T_lo=.005,static=False,init=None):
        gam=GAMMA;xmax=np.log(T_hi/T_lo);dx=xmax/steps
        s,st=self.mode(T_hi);state=st if init is None else init;ref=state[0].copy();rows=[];clock_int=0.;E0=self.energy(state);work=0.
        def record(x):
            q,v,y=state;T=T_hi*np.exp(-x);rows.append((T,clock_int,self.norm(q),q@tridot(self.massd,self.masso,ref),self.energy(state),work))
        record(0.)
        for i in range(steps):
            x=i*dx;t1=T_hi*np.exp(-(x+gam*dx));t2=T_hi*np.exp(-(x+dx));h1=gam*dx*clock(t1);h2=gam*dx*clock(t2)
            r1=self.rates(t1);r2=self.rates(t2);a,b=sdirk2_step(state,lambda rhs,h:self.stage(rhs,r1,h1,static),lambda rhs,h:self.stage(rhs,r2,h2,static),dx)
            work+=dx*((1-gam)*clock(t1)*self.dissipation(a,r1)+gam*clock(t2)*self.dissipation(b,r2));clock_int+=dx*((1-gam)*clock(t1)+gam*clock(t2));state=b
            if (i+1)%max(1,steps//100)==0 or i==steps-1:record(x+dx)
        return np.array(rows),state,dict(s0=float(s),E0=float(E0),energy_balance=float((self.energy(state)-E0+work)/max(abs(E0),abs(work),1e-300)))
