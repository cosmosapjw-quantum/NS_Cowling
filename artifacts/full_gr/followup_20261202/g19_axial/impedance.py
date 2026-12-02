"""Independent KR3 axial unit-jump surface Green function. Run with Python/SciPy."""
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

K = 100.0  # km^2, p = K epsilon^2, energy density in km^-2
EPS_C = 3e18 * 6.67430e-11 * 1e6 / 299792458.0**2
H_C = 2 * math.log1p(K * EPS_C)
FREQUENCIES = (0.15 + 0j, 0.2 + 0.03j)


def integrate(fun, interval, initial, tol, **options):
    result = solve_ivp(fun, interval, initial, method="DOP853", rtol=tol,
                       atol=tol * 1e-3, **options)
    if not result.success:
        raise RuntimeError(result.message)
    return result


def background(cut, tol):
    def rhs(r, y):
        mass, h = y
        energy = math.expm1(h / 2) / K
        pressure = K * energy**2
        return (4 * math.pi * r**2 * energy,
                -(mass + 4 * math.pi * r**3 * pressure) / (r * (r - 2 * mass)))

    def surface(r, y):
        return y[1]

    surface.terminal = True
    surface.direction = -1
    initial = (4 * math.pi / 3 * EPS_C * cut**3,
               H_C - 2 * math.pi * (EPS_C / 3 + K * EPS_C**2) * cut**2)
    result = integrate(rhs, (cut, 20.), initial, tol, events=surface,
                       max_step=0.12, dense_output=True)
    radius, = result.t_events[0]
    mass, _ = result.y_events[0][0]
    return radius, mass, result.sol


def admittances(k, star, cut, theta, far, tol):
    radius, mass, solution = star
    redshift = math.sqrt(1 - 2 * mass / radius)
    # U = r (dZ/dr*) / Z, regular l=2 branch U(0)=3 exp(Phi_c).
    def inside(r, state):
        local_mass, h = solution(r)
        energy = math.expm1(h / 2) / K
        lapse = redshift * math.exp(-h)
        speed = lapse * math.sqrt(1 - 2 * local_mass / r)
        potential = lapse**2 * (6 / r**2 - 6 * local_mass / r**3
                                 + 4 * math.pi * (energy - K * energy**2))
        u, = state
        return [u / r + r / speed * (potential - (k / mass)**2 - (u / r)**2)]

    start = complex(3 * redshift * math.exp(-H_C))
    interior = integrate(inside, (cut, radius), [start], tol).y[0, -1]
    direction = np.exp(1j * theta)
    if (k * direction).imag <= 0:
        raise ValueError("outgoing wave must decay along the exterior ray")

    # x=r/M; L = d log Z/d(r*/M); incoming contamination decays in backward solve.
    def outside(distance, state):
        x = radius / mass + distance * direction
        f = 1 - 2 / x
        potential = f * (6 / x**2 - 6 / x**3)
        return [direction / f * (potential - k**2 - state[0]**2)]

    exterior = integrate(outside, (far, 0.), [1j * k], tol).y[0, -1] * radius / mass
    return interior, exterior


def run():
    rows = []
    controls = [(1e-3, .8, 120., 2e-8), (3e-4, 1.05, 220., 2e-10),
                (1e-4, .9, 360., 2e-12)]
    for cut, theta, far, tol in controls:
        star = background(cut, tol)
        for k in FREQUENCIES:
            inside, outside = admittances(k, star, cut, theta, far, tol)
            master = 1 / (outside - inside)
            rows.append(dict(k=[k.real, k.imag], cut_km=cut, theta=theta, far_M=far,
                             rtol=tol, R_km=star[0], M_km=star[1],
                             interior=[inside.real, inside.imag],
                             exterior=[outside.real, outside.imag],
                             master=[master.real, master.imag]))
    return rows


if __name__ == "__main__":
    Path(sys.argv[1]).write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n")
