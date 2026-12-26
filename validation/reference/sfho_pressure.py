"""Independent l=2 frozen Cowling pressure-variable shooting at fixed radius.

Shared equilibrium geometry, directly evaluated material derivative, log-radius
DOP853. The solver returns a normalized determinant at r/R=0.44.
"""
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator


def pressure_mismatch(bg,hz):
    # Direct material derivatives on a log-density grid. Same equilibrium,
    # different radial coordinate, dependent variables and integrator.
    eos = bg.eos
    tail = eos.state_at_enthalpy(bg.surface_h)["n"]
    top = eos.state_at_enthalpy(bg.h_start)["n"]
    n = np.geomspace(top,tail,32769)
    e,q,qd,_,yd,_,_,H,_ = eos.base.props(n)
    h = np.log((e+q)/eos.base.evac)
    h[0],h[-1] = bg.h_start,bg.surface_h
    r,phi,lam,g,_ = bg.coefficients_on_s(np.sqrt(bg.h_start-h)).T
    ce=(q+qd)/(e+q)
    cf=ce+H*yd**2/(e+q)
    data=PchipInterpolator(np.log(r),np.column_stack((np.exp(lam),np.exp(2*phi),g,1/cf,1/ce-1/cf)))
    k2=(math.tau*hz/299792.458)**2
    def rhs(t,z):
        E,U,g,a,D=data(t)
        x,y=z
        r=math.exp(t)
        return [(r*g*a-3)*x + E*(6*U-r*r*a*k2)*y,
                (E/U-D*g*g/(E*k2))*x+(r*g*D-2)*y]
    def shot(i,y):
        sol=solve_ivp(rhs,(math.log(r[i]),math.log(.44*bg.radius_km)),(1.,y),
                      method="DOP853",rtol=1e-9,atol=1e-12)
        if not sol.success:
            raise ArithmeticError(sol.message)
        z=sol.y[:,-1]
        return z/np.linalg.norm(z)
    inner=shot(0,.5*math.exp(-2*phi[0]))
    outer=shot(-1,g[-1]*math.exp(-lam[-1])/(r[-1]*k2))
    return float(np.linalg.det([inner,outer]))
