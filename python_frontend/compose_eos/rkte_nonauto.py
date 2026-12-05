"""Reusable nonautonomous internal-state time stepping and energy diagnostics.
The stage callback solves (I-h A(t)) X = rhs, h>0. Tuple states supported.
"""
import numpy as np
from scipy.linalg import eigh
GAMMA=1-1/np.sqrt(2)

def sdirk2_step(state,stage1,stage2,h):
    """L-stable two-stage SDIRK, stage callbacks take (rhs, gamma*h)."""
    a=stage1(state,GAMMA*h)
    rhs=tuple(u+(1-GAMMA)/GAMMA*(v-u) for u,v in zip(state,a))
    b=stage2(rhs,GAMMA*h)
    return a,b

def quasistatic_hessian(Af,B):
    """H=I-B^T Af^-1 B; Af SPD, B maps internal coordinates to force."""
    Af=np.asarray(Af,float);B=np.asarray(B,float)
    np.linalg.cholesky(Af)
    return np.eye(B.shape[1])-B.T@np.linalg.solve(Af,B)

def cone_certificate(S,R):
    """Fixed symmetric S with index one and SPD R. D+sigma*S >=0.
    Returns sigma and the minimum eigenvalue of the congruent certificate.
    This is a numerical diagnostic, not an interval-certified eigenvalue bound.
    """
    S=np.asarray(S,float);R=np.asarray(R,float)
    if not np.allclose(S,S.T,rtol=1e-12,atol=1e-12) or not np.allclose(R,R.T,rtol=1e-12,atol=1e-12):raise ValueError('symmetric S,R required')
    if np.sum(np.linalg.eigvalsh(S)<0)!=1:raise ValueError('one negative eigenvalue required')
    L=np.linalg.cholesky(R);w=eigh(L.T@S@L,eigvals_only=True);sigma=-w[0]
    return float(sigma),float(np.min(w*(w+sigma)))
