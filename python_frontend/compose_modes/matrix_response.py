"""Isentropic, charge-neutral beta relaxation in two composition variables.

Rows of the reduced table are [h, D1, D2, b1, b2]. The b are inverse
compressibility relaxation poles per proper second, not eigenvalues of LH.
See docs/production/MULTICOMPONENT.md for the derivation and scalar limit.
"""
from __future__ import annotations

import math

import numpy as np

from compose_eos.artifact import digest
from .stratified import _response


def _real(x, name):
    a = np.asarray(x)
    if a.dtype.kind not in "iuf" or (not isinstance(x,np.ndarray) and
            any(isinstance(v,(bool,np.bool_)) for v in np.asarray(x,dtype=object).flat)):
        raise ValueError(f"expected real {name}")
    a = a.astype(float)
    if not np.isfinite(a).all():
        raise ValueError(f"nonfinite {name}")
    return a


def _symmetric(a, name):
    scale = np.max(abs(a),axis=(-1,-2),keepdims=True)
    if np.any(abs(a-a.swapaxes(-1,-2))>32*np.finfo(float).eps*scale):
        raise ValueError(f"nonsymmetric {name}")
    return .5*a+.5*a.swapaxes(-1,-2)


def inverse_poles(chi_eq, mu_b, H, yprime, mobility):
    """Return (nonnegative inverse-gap weights, proper pole rates).

    H is the fixed-n,s energy Hessian in MeV per baryon, mu_b=(e+p)/n
    in MeV, yprime=dY_beta/d ln n. The Onsager mobility in 1/(MeV s)
    multiplies minus the energy gradient, including the factor 1/n.
    Use single rows or matching batches with trailing shapes (), (), (2,2),
    (2,), (2,2). No implicit broadcasting of unrelated density grids.
    """
    ce,mu,H,d,L = (_real(a,k) for a,k in zip((chi_eq,mu_b,H,yprime,mobility),
                    ("chi_eq","mu_b","H","yprime","mobility"),strict=True))
    shape = ce.shape
    if (ce.size==0 or mu.shape!=shape or H.shape!=shape+(2,2) or
            L.shape!=H.shape or d.shape!=shape+(2,) or
            np.any((ce<=0)|(ce>1)|(mu<=0))):
        raise ValueError("incompatible shapes, enthalpy or sound speed")
    H,L = _symmetric(H,"H"),_symmetric(L,"mobility")
    kinetic = np.linalg.eigvalsh(L)
    if (np.any(L.diagonal(axis1=-2,axis2=-1)<0) or
            np.any(kinetic[...,0]<-32*np.finfo(float).eps*kinetic[...,1])):
        raise ValueError("negative mobility")
    with np.errstate(invalid="raise",divide="raise",over="raise"):
        try:
            C = np.linalg.cholesky(H)
        except np.linalg.LinAlgError as exc:
            raise ValueError("H must be positive definite") from exc
        Ct = C.swapaxes(-1,-2)
        u = (Ct@d[...,None])/np.sqrt(mu)[...,None,None]
        strength = np.sum(u[...,0]**2,axis=-1)
        cf = ce+strength
        if np.any(cf>1):
            raise ValueError("acausal frozen sound speed")
        # Whiten the positive-definite generalized mass matrix G. Use
        # a congruence throughout. LH itself generally is nonsymmetric.
        G = np.eye(2)+(u@u.swapaxes(-1,-2))/ce[...,None,None]
        P = np.linalg.cholesky(G)
        Kt = np.linalg.solve(P,Ct)
        A = Kt@L@Kt.swapaxes(-1,-2)
        b,V = np.linalg.eigh(.5*(A+A.swapaxes(-1,-2)))
        if np.any(b[...,0] < -64*np.finfo(float).eps*b[...,1]):
            raise ArithmeticError("negative relaxation pole")
        b = np.maximum(0.,b)
        # Preserve exact kinetic null spaces even after a congruence.
        b[...,0] = np.where(kinetic[...,0]<=0.,0.,b[...,0])
        z = V.swapaxes(-1,-2)@np.linalg.solve(P,u)
        D = (z[...,0]/ce[...,None])**2
        if not (np.isfinite(b).all() and np.isfinite(D).all() and
                np.allclose(D.sum(axis=-1),strength/(ce*cf),rtol=5e-12,atol=0.)):
            raise ArithmeticError("inverse-gap sum rule")
    return D,b


def inverse_change(hz, weights, poles, lapse=1., fraction=1.):
    """Correction to frozen inverse sound speed at complex cyclic Hz."""
    if not np.isfinite(hz) or hz.real<=0 or not 0<=fraction<=1:
        raise ValueError("requires positive real frequency and a fraction in [0,1]")
    b = fraction*poles*np.asarray(lapse)[...,None]
    return np.sum(weights*(b/(b-1j*math.tau*hz)),axis=-1)


class _Spectrum:
    def __init__(self,bg,table,interpolation='columns'):
        if interpolation not in ("columns","measure"):
            raise ValueError("expected columns or measure interpolation")
        self.interpolation = interpolation
        a = _real(table,"two-pole response")
        if (a.ndim!=2 or a.shape[1]!=5 or not 2<=len(a)<=8192 or
                np.any(a[:,1:]<0) or np.any(a[:,3]>a[:,4])):
            raise ValueError("expected [h,D1,D2,b1,b2], nonnegative and b1<=b2")
        self.gap = _response(bg,np.column_stack((a[:,0],a[:,1]+a[:,2])))
        self.knots = a[:,0]
        self.table = a
        self.meta = dict(model="two_poles",profile=a.tolist(),profile_sha256=digest(a.tolist()))

        if interpolation == "measure":
            self.meta["interpolation"] = "linear_positive_measure"

    def stages(self,data):
        if self.interpolation == "measure":
            from .measure import interpolate_measure
            return interpolate_measure(data["h"],self.table)
        return tuple(np.column_stack([np.interp(data["h"],self.knots,col)
                                      for col in block.T])
                     for block in (self.table[:,1:3],self.table[:,3:5]))


class _Lift:
    """Independent normalized matrix embedding of the scalar constitutive law.

    Only the combination z1=Y1+Y2 is driven. z2=Y2 has unit stiffness
    and no relaxation. Congruence to Y makes the Hessian nondiagonal.
    """
    def __init__(self,bg,gap,rate):
        self.gap = _response(bg,gap)
        self.rate = _response(bg,rate)
        self.knots = np.asarray(self.rate)[:,0] if isinstance(self.rate,list) else []
        self.meta = dict(model="constrained_scalar_embedding",rate_s_inv=self.rate,
                         rate_sha256=digest(self.rate))

    def stages(self,data):
        ce,D = data["chi"],data["gap"]
        rate = (np.interp(data["h"],*np.asarray(self.rate).T)
                if isinstance(self.rate,list) else np.full_like(ce,self.rate))
        # Normalized coordinates on the original scalar interpolant. Keep
        # the original ordering of interpolation, inversion and redshift.
        u = ce*np.sqrt(D/(1-ce*D))
        L = np.zeros((len(ce),2,2))
        L[:,0,0] = rate
        H = np.broadcast_to([[1.,1.],[1.,2.]],L.shape)
        d = np.column_stack((u,np.zeros_like(u)))
        return inverse_poles(ce,np.ones_like(ce),H,d,L)


def continue_matrix(background, window_hz, *, profile, ell=2, m=0, interpolation="columns",
                    step_hz=2., base_intervals=2048, steps=2):
    """Follow positive-frequency modes using the two-pole inverse response."""
    from .reactive import _continue
    response = _Spectrum(background,profile,interpolation)
    return _continue(background,window_hz,response.gap,None,ell,m,step_hz,
                     base_intervals,steps,response)


def recover_scalar(background, window_hz, *, inverse_gap, rate_s_inv, ell=2,
                   m=0, step_hz=2., base_intervals=2048, steps=2):
    """Pass an npe model through the full two-variable eigendecomposition."""
    from .reactive import _continue
    response = _Lift(background,inverse_gap,rate_s_inv)
    return _continue(background,window_hz,response.gap,None,ell,m,step_hz,
                     base_intervals,steps,response)
