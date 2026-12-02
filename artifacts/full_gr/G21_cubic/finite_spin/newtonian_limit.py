"""Weak-field cubic control on the analytic O(Omega^2) Lane-Emden equilibrium."""
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
from scipy.special import spherical_jn

from inertial_ritz import calc

HERE = Path(__file__).resolve().parent


def lmo_cowling(order=96):
    x, w = leggauss(order)
    x, w = (x + 1) / 2, w / 2
    pi = np.pi
    drho = pi * spherical_jn(0, pi*x, derivative=True)
    rho22 = -1.25 * spherical_jn(2, pi*x)
    denominator = w @ (x**7 * drho)
    shape = (12/9) * (w @ (x**6 * rho22)) / denominator
    # LMO Eq. (4.11) with delta-Phi=0 and delta-U=x^3 Y_3^2.
    pressure = (8*pi*(3/pi**2)*2/81) * (w @ (x**8 * (pi/4))) / denominator
    return dict(shape=4*shape/3, compression=4*pressure/3, b=4*(shape+pressure)/3)


def equilibrium(eta, order):
    # Coordinates in R_0=G=rho_c=1.  M_0=4/pi, K=2/pi.
    pi = np.pi
    om2 = eta * 4/pi
    q, w = leggauss(order)
    theta = (q+1)*pi/4

    def enthalpy(r, mu, radius_derivative=False):
        p2 = (3*mu**2 - 1)/2
        j0 = spherical_jn(0, pi*r, derivative=radius_derivative)
        j2 = spherical_jn(2, pi*r, derivative=radius_derivative)
        if radius_derivative:
            return (4-2*om2/pi)*j0 - (5*pi/3)*om2*j2*p2
        return 4/pi*j0 + 2*om2/pi**2*(1-j0) - (5/3)*om2*j2*p2

    surface = np.array([brentq(enthalpy, .9, 1.12, args=(mu,)) for mu in np.cos(theta)])
    radius = (q[:,None]+1)/2 * surface[None,:]
    R = (radius*np.sin(theta)).ravel()
    z = (radius*np.cos(theta)).ravel()
    volume = (np.outer(w,w)*pi/8*surface*radius).ravel()
    r = radius.ravel()
    mu = z/r
    H = enthalpy(r, mu)
    hr = enthalpy(r, mu, True)
    hmu = -5*om2*spherical_jn(2,pi*r)*mu
    gradH = (hr*R/r-hmu*R*mu/r**2, hr*mu+hmu*R**2/r**3)
    return dict(R=R, z=z, re=brentq(enthalpy,.9,1.12,args=(0.,)), H=H, cs2=H, g=np.ones_like(r),
                t=np.zeros_like(r), B=R**2, weightD=volume*R*(pi/4)*H, C=1/H,
                Om=np.sqrt(om2), gradH=gradH, gradV=(1/R,0*r), gradell=(2*np.sqrt(om2)*R,0*r))


def main():
    analytic = lmo_cowling()
    runs = []
    fits = []
    for degree, order, flux in [(2,32,False), (4,38,False), (6,44,False), (4,38,True)]:
        spins = np.array([.0005, .001, .002, .004, .008])
        frequencies = []
        for eta in spins:
            data = calc(equilibrium(eta, order), degree, flux)
            best = data["candidates"][0]
            frequencies.append(best["kappa"])
            runs.append(dict(eta=eta, degree=degree, order=order, flux=flux, **best))
        for n in (3,5):
            co = np.polynomial.polynomial.polyfit(spins[:n],frequencies[:n],2)
            fits.append(dict(degree=degree, order=order, flux=flux, count=n, kappa0=co[0],
                             b=co[1], absolute_b_error=abs(co[1]-analytic["b"])))
    result = dict(analytic=analytic, runs=runs, fits=fits)
    (HERE/"newtonian_limit.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(analytic, fits, flush=True)


if __name__ == "__main__":
    main()
