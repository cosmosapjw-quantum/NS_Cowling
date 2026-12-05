"""Moving homogeneous lab-frame collision cell.
Conservative fluid variables D=n gamma, E_m=h gamma^2-p, S_m=h gamma^2 beta,
D Y_l. No gravity/streaming; coefficients lagged, radiation BE.
The primitive solver uses the same EOS for energy and pressure.
"""
import numpy as np
from scipy.optimize import root
from scipy.special import expit,xlogy
from .rkte_radiation_force import collision

def primitives_to_conserved(model,n,T,Y,beta):
    if abs(beta)>=1:raise ValueError("subluminal velocity")
    a=model.matter(n,T,*Y);gam=1/np.sqrt(1-beta*beta);h=n*a['e']+a['p']
    return n*gam,h*gam**2-a['p'],h*gam**2*beta,np.asarray(Y)*n*gam

def recover(model,D,E,S,Q,guess):
    Y=np.asarray(Q)/D
    if np.any(Y<=0) or not .02<Y.sum()<.13:raise ValueError("charge domain")
    scale=max(abs(E),1.)
    def f(v):
        beta,T=v
        if abs(beta)>=.8 or not .1<T<4.95:return np.array([1e4+abs(beta),1e4+abs(T)])
        n=D*np.sqrt(1-beta*beta);_,e,s,_=primitives_to_conserved(model,n,T,Y,beta)
        return np.array([(e-E)/scale,(s-S)/scale])
    r=root(f,guess,tol=1e-11)
    if np.linalg.norm(f(r.x),np.inf)>1e-12:raise ValueError(("primitive recovery",r.message,r.x,f(r.x)))
    b,t=r.x;n=D*np.sqrt(1-b*b)
    return n,t,Y,b,float(max(abs(f(r.x)))*scale)

def be_cell(f,j,chi,K,W,dt,tol=2e-13):
    old=np.asarray(f);f=old.copy();scale=1/(1+dt*(j+chi+K.sum(1)))
    def res(x,der=False):
        if der:
            C,J=collision(x,j,chi,K,W,True)
            return (x-old-dt*C)*scale,(np.eye(len(x))-dt*J)*scale[:,None]
        return (x-old-dt*collision(x,j,chi,K,W))*scale
    for it in range(30):
        r,A=res(f,True);err=float(max(abs(r)))
        if err<tol:break
        df=np.linalg.solve(A,-r)
        for k in [1.,.5,.25,.125,.0625,.03125]:
            z=np.clip(f+k*df,0.,1.)
            if max(abs(res(z)))<err:f=z;break
        else:raise ValueError(('cell Newton',it,err))
    if err>=tol:raise ValueError('cell not converged')
    return f,err

def entropy_radiation(f,W):
    return float(np.sum(W*(-xlogy(f,f)-xlogy(1-f,1-f))))

def source_entropy(f,j,chi,K,W,ec,T,mu,sign):
    """Positive pair entropy expression and independent first-law evaluation.
    ec=gamma(E-beta p) comoving energy. mu matter composition conjugate.
    """
    if np.any((f<=0)|(f>=1)) or T<=0:raise ValueError("interior entropy domain")
    cc=j*(1-f)-chi*f;C=collision(f,j,chi,K,W)
    F=j*(1-f);R=chi*f;ok=(F>0)&(R>0)
    ccprod=np.sum(W[ok]*(F[ok]-R[ok])*(np.log(F[ok])-np.log(R[ok])))
    a=W[:,None]*K*f[:,None]*(1-f[None,:]);i=np.triu_indices(len(f),1)
    fwd,rev=a[i],a.T[i];ok=(fwd>0)&(rev>0)
    ncprod=np.sum((fwd[ok]-rev[ok])*(np.log(fwd[ok])-np.log(rev[ok])))
    ent=-W@(ec*C)/T-sign*mu*(W@cc)/T+W@(C*np.log((1-f)/f))
    return float(ccprod+ncprod),float(ent)
