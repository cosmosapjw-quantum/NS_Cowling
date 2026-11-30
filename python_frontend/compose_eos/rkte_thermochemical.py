"""Thermo-chemical first law and finite-dimensional moving-storage diagnostics.

T means k_B T in MeV, e and f are MeV per baryon, entropy is in k_B
per baryon. Rates are per fm^3 per local second. The functions do not
assume detailed balance, GR hydrostatic evolution, or a constitutive closure.
"""
from __future__ import annotations
import numpy as np
from scipy.linalg import eigvalsh


def thermal_rhs(T, n, cv, e_y, affinity, net, emissivity):
    a=np.asarray([T,n,cv,e_y,affinity,net,emissivity],float)
    if not np.all(np.isfinite(a)) or min(T,n,cv)<=0 or emissivity<0:
        raise ValueError('finite positive T, n, cv and nonnegative emissivity required')
    dy=net/n; loss=emissivity/n
    return np.array([(-loss-e_y*dy)/cv,dy,loss,(affinity*dy-loss)/T])


def event_tangent(P,F,normal):
    """Project fixed-time tangent to a transverse, autonomous event surface."""
    P=np.asarray(P,float);F=np.asarray(F,float);normal=np.asarray(normal,float)
    d=normal@F
    if abs(d)<=32*np.finfo(float).eps*np.linalg.norm(normal)*np.linalg.norm(F):
        raise ValueError('nontransverse event')
    return P-np.outer(F,normal@P)/d


def storage_derivative(A,S,Sdot):
    A=np.asarray(A,float);S=np.asarray(S,float);Sdot=np.asarray(Sdot,float)
    return A.T@S+S@A+Sdot


def moving_cone_certificate(S,R,Sdot,beta):
    """Minimum eigenvalue of S R S - Sdot/2 + beta S.
    Nonnegative is sufficient for E' <= 2 beta E for y'=-R S y.
    This is a floating-point diagnostic, not an interval certificate.
    """
    S=np.asarray(S,float);R=np.asarray(R,float);Sdot=np.asarray(Sdot,float)
    if not all(np.allclose(x,x.T,rtol=1e-12,atol=1e-12) for x in [S,R,Sdot]):
        raise ValueError('symmetric inputs required')
    if np.linalg.eigvalsh(R)[0]<-1e-12:raise ValueError('R not PSD')
    return float(eigvalsh(S@R@S-.5*Sdot+beta*S)[0])


def change_coordinates(A,S,Sdot,Q,Qdot):
    """w=Q(t)y, including connection term and moving storage metric."""
    A,S,Sdot,Q,Qdot=map(lambda z:np.asarray(z,float),(A,S,Sdot,Q,Qdot))
    U=np.linalg.inv(Q);Ud=-U@Qdot@U
    return (Q@A@U+Qdot@U,U.T@S@U,Ud.T@S@U+U.T@Sdot@U+U.T@S@Ud)


def metric_log_norm(A,W,Wdot):
    """Instantaneous upper logarithmic norm in SPD moving metric W."""
    W=np.asarray(W,float);np.linalg.cholesky(W)
    return float(.5*eigvalsh(storage_derivative(A,W,Wdot),W)[-1])
