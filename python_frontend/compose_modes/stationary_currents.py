"""Stationary polar current graph in the Regge-Wheeler gauge, ell >= 2.

G=c=1, x=r/R. W and V follow Lockitch, Andersson & Friedman (2001),
Sec. III, in a generator normalization with r measured in km.
"""
import math

import numpy as np
from numpy.polynomial import Chebyshev


def current_graph(star, ell, x, order=6):
    if star.crossings or star.eos.kind != "kr_energy_polytrope" or star.eos.index != 1:
        raise ValueError("smooth n=1 KR free surface required")
    if type(ell) is not int or ell < 2 or type(order) is not int or not 1 <= order <= 32:
        raise ValueError("stationary polar multipole or polynomial order outside scope")
    points = np.asarray(x, dtype=float)
    if points.ndim != 1 or not len(points) or np.any(np.diff(points)<=0) or not np.all((0 < points) & (points < 1)):
        raise ValueError("ordered interior field samples required")
    R = star.radius_km
    L = ell*(ell+1)
    W, V, H1 = (np.empty((len(points),order)) for _ in range(3))
    for i,xi in enumerate(points):
        q = star.state_at_radius(float(R*xi))
        H = q.epsilon+q.pressure
        dlog = R*((q.de_dr+q.dP_dr)/H+q.dPhi_dr+q.dLambda_dr)
        f = xi**ell*(1-xi*xi)
        df = xi**(ell-1)*(ell-(ell+2)*xi*xi)
        for j in range(order):
            poly = Chebyshev.basis(j)
            t = 2*xi*xi-1
            w = f*poly(t)
            wx = df*poly(t)+4*xi*f*poly.deriv()(t)
            W[i,j] = w
            V[i,j] = ((1+xi*dlog)*w+xi*wx)/L
            H1[i,j] = -16*math.pi*H*math.exp(2*q.Lambda)*R*xi*w/L
    return dict(kind="GLOBAL_POLAR_STATIONARY_CURRENT_GRAPH",ell=ell,
                closure="equilibrated",omega=0.,radiative_flux=0.,
                physical_scope="current sector with Eulerian delta p=delta epsilon=0",
                dimension="INFINITE_FUNCTION_SPACE", free_function="W(x)=x^ell(1-x^2)g(x^2)",
                generator="g(t)=T_j(2t-1); j=0..order-1",
                samples=points.tolist(),W=W.tolist(),V=V.tolist(),H1=H1.tolist(),
                exterior="zero current and H1; isolated vacuum",order=order)
