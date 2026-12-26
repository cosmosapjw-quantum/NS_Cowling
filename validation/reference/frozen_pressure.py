"""Independent l=2 check in Eulerian pressure and log areal radius.

Run the analytic TOV and seven predeclared brackets without importing the
production code. Dimensionless radii are measured in the reference EOS length.
"""
import json
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

if __package__:
    from . import independent_cowling as ref
else:
    import independent_cowling as ref


def frequency(bg, gap, bracket):
    r0 = bg.r0
    surface_phi = .5*math.log1p(-2*bg.M/bg.R)
    match = .44*bg.R

    def metric(r):
        mass,h = bg.solution(r)
        h = max(h,bg.hcut)
        eps = math.expm1(.5*h)
        em2 = 1-2*mass/r
        g = (mass+4*math.pi*r**3*eps**2)/(r*r*em2)
        return g, 1/math.sqrt(em2), math.exp(2*(surface_phi+bg.hcut-h)), .5/eps-gap

    def mismatch(f):
        ksq = (2*math.pi*bg.eos.length_km*f/ref.C_KM_S)**2

        def rhs(t,z):
            r = math.exp(t)
            g,e,u,a = metric(r)
            # X = exp(Lambda) xi^r/r, Y = delta p / [(e+p) (k*r)^2]
            x,y = z
            return [(r*g*a-3)*x+(6*e*u-e*r*r*a*ksq)*y,
                    (e/u-gap*g*g/(e*ksq))*x+(gap*r*g-2)*y]

        def shot(r,y):
            sol = solve_ivp(rhs, (math.log(r),math.log(match)), (1.,y),
                            method="DOP853", rtol=2e-10, atol=2e-13)
            if not sol.success:
                raise ArithmeticError(sol.message)
            z = sol.y[:,-1]
            return z/np.linalg.norm(z)

        inner = shot(r0,.5/metric(r0)[2])
        g,e,_,_ = metric(bg.R)
        outer = shot(bg.R,g/(e*bg.R*ksq))
        return float(np.linalg.det([inner,outer]))

    f = brentq(mismatch,*bracket,xtol=1e-9)
    if abs(mismatch(f)) > 1e-7:
        raise ArithmeticError("pressure match")
    return f


def benchmark():
    hc = .1273485333381812
    bg = ref.radial_background(ref.energy_eos(),hc,hcut=3e-8,rtol=2e-12,atol=2e-14)
    edges = [40,44,51,60,73,95,128,200]
    rows = [{"bracket_hz":[a,b], "frequency_hz":frequency(bg,2.,(a,b))}
            for a,b in zip(edges,edges[1:])]
    return dict(ell=2,inverse_gap=2.,hc=hc,surface_h=bg.hcut,r0=bg.r0,
                radius_km=bg.R*bg.eos.length_km, modes=rows)


if __name__ == "__main__":
    print(json.dumps(benchmark(),indent=2,allow_nan=False))
