"""Detailed-balance NC graph appended to the Internal13 CC Gram generator.
Fixed density, equilibrium state, positive matter Hessian. Local proper time.
No escape rate inferred from stellar transport.
"""
import numpy as np
from scipy.linalg import eigh
from scipy.special import expit
from .rkte_collision_cell import gram_generator

def nc_columns(T,H,E,a,K,Q,den,species=4):
    """Columns of whitened linearised NC dissipative generator.
    a is states per baryon on one species' energy grid, K includes target weights.
    """
    E,a,K=map(np.asarray,(E,a,K));N=len(E)
    f=expit(-E/T);pairs=np.triu_indices(N,1);i,j=pairs
    fwd=a[i]*K[i,j]*f[i]*(1-f[j]);rev=a[j]*K[j,i]*f[j]*(1-f[i])
    err=float(np.max(abs(fwd-rev))/max(np.max(abs(fwd)),1e-300))
    ell=.5*(fwd+rev);u=np.sqrt(ell/T)
    b=np.zeros((3+species*N,species*len(i)))
    for sp in range(species):
        off=sp*len(i);ix=np.arange(len(i))+off
        b[:3,ix]=(Q[:,0,None]*((E[i]-E[j])/T*u)[None,:])
        b[3+sp*N+i,ix]=-den[sp*N+i]/a[i]*u
        b[3+sp*N+j,ix]=den[sp*N+j]/a[j]*u
    return b,err

def decompose(G):
    A=G[:3,:3];B=G[:3,3:];C=G[3:,3:]
    ev,V=eigh(C)
    if ev[0]<=0:raise ValueError("strictly positive radiation block required")
    W=(B@V)/np.sqrt(ev)[None,:]
    S=A-W@W.T
    return ev,W,S

def memory(ev,W,S,z,kappa=0.):
    """PSD Schur limit plus a sum of matrix-valued relaxation terms.
    Exact for positive C. Closed-cell S may be roundoff-sized, not forced to zero.
    """
    zz=z+kappa
    return S+(W*(zz/(zz+ev))[None,:])@W.T
