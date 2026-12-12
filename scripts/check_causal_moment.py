#!/usr/bin/env python3
"""Independent cold-bridge checks on archived inputs and a conformal control.

Test the native public API. The oracle integrates truncated powers in Decimal
instead of propagating the Fortran piece integrals. Errors from *sampling* are
separate from errors in the integrated EOS. No stellar calculation is involved.
"""
from __future__ import annotations

import argparse
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python_frontend"))
from compose_eos import EOSData, match_crust_core, read_compose

GRIDS = (8, 20, 40, 80, 160)
DATA = ROOT / "eos_generator/eos_data_normalized"
K = 6e-11  # fm^-3 MeV^-3 in the manufactured n=K mu^3 example
TOL = 2e-10


def require(test, message):
    if not test:
        raise ValueError(message)


def profile(f, l, r):
    """Evaluate the two prescribed shapes with Fraction or Decimal arithmetic."""
    one = type(f)(1)
    a, b = (54*f - 18 - 5*l + 2*r)/6, (36 - 54*f + 2*l - 5*r)/6
    if min(a, b) > 0:
        return [0*one, one/3, 2*one/3, one], [l, a, b, r]
    m = min(f, 1-f)
    floor, h = m, m/(4*(1+l+r))
    left, right = h*(l-floor)/2, h*(r-floor)/2
    mass = 1 - floor - left - right
    # Compute the centroid directly from the FIRST moment of g.
    center = (1-f - floor/2 - left*h/3 - right*(1-h/3))/mass
    if center <= one/3:
        width = center-h
        return ([0*one, h, center, center+width, 1-h, one],
                [l, floor, floor+mass/width, floor, floor, r])
    if center >= 2*one/3:
        width = 1-center-h
        return ([0*one, h, center-width, center, 1-h, one],
                [l, floor, floor, floor+mass/width, floor, r])
    width = 9*(min(center, 1-center) - h)/10
    return ([0*one, h, center-width, center, center+width, 1-h, one],
            [l, floor, floor, floor+mass/width, floor, floor, r])


def primitive(x, g, u):
    """Closed-form integrals of g = g(0) + sum delta_slope * (u-x_j)_+."""
    y, Y, slope = g[0]*u, g[0]*u*u/2, 0
    for j in range(len(x)-1):
        if x[j] >= u:
            break
        old, slope = slope, (g[j+1]-g[j])/(x[j+1]-x[j])
        d = u - x[j]
        y += (slope-old)*d**2/2
        Y += (slope-old)*d**3/6
    return y, Y


def exact_grid():
    tiny = Fraction(1, 10**8)
    means = [tiny, Fraction(1, 20), Fraction(1, 3), Fraction(1, 2),
             Fraction(4, 5), 1-tiny]
    slopes = [Fraction(1, 10**5), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(10**4)]
    counts = Counter()
    for f, l, r in product(means, slopes, slopes):
        x, g = profile(f, l, r)
        require(x == sorted(set(x)) and x[0] == 0 and x[-1] == 1, "breakpoint order")
        require(min(g) > 0 and (g[0], g[-1]) == (l, r), "rational rates")
        require(primitive(x, g, Fraction(1)) == (1, f), "rational moments")
        counts["thirds" if len(x) == 4 else "adaptive"] += 1
    return dict(means=list(map(str, means)), slopes=list(map(str, slopes)), exact_cases=counts)


def conformal(start, stop):
    """P=K mu^4/4, epsilon=3P. The endpoint log derivatives are exact."""
    mu = np.linspace(start, stop, 21)
    q6 = .75*mu/939. - 1
    fields = {k: np.zeros_like(mu) for k in
              ("Q2", "Q4", "Q5", "q_extra", "Yn", "Yp", "Ye", "Ymu", "Aav", "Zav", "Yh")}
    return EOSData(nb=K*mu**3, mn=939., mp=939., Q1=mu/4, Q3=mu/939.-1,
                   Q6=q6.copy(), Q7=q6.copy(), Iphase=np.zeros(len(mu), dtype=int),
                   beta_equilibrated=True, **fields)


def endpoint_speed(data, j, side):
    # A PCHIP endpoint uses only three consecutive rows on its retained side.
    window = slice(j-2, j+1) if side == "left" else slice(j, j+3)
    require(len(set(data.Iphase[window])) == 1, "endpoint crossed a source phase")
    x = np.log(data.nb[window])
    at = x[-1] if side == "left" else x[0]

    def slope(values):
        return PchipInterpolator(x, np.log(values[window]))(at, 1)

    return float(data.p[j]/data.eps[j] * slope(data.p)/slope(data.eps))


def dec(v):
    return Decimal.from_float(float(v))


def check_export(crust, core, out, info, count, analytic):
    raw = info["native_report"]
    cert = raw["moment_profile"]
    i, j = info["i1"], info["i2"]
    interior = slice(i, i+count+2)
    require(out.n == i+1+count+core.n-j and not info["is_exact_maxwell"], "layout")
    audit = info["cell_audit"]
    require(audit["bridge"]["total"] == count+1 and
            audit["bridge"]["violations"] == audit["bridge"]["unresolved"] == 0,
            "native bridge cell audit")
    require(sum(v["total"] for v in audit.values()) == out.n-1, "audit coverage")
    params = []
    for src, k, side in [(crust, i, "left"), (core, j, "right")]:
        n, p = dec(src.nb[k]), dec(src.p[k])
        mu = dec(src.F[k]+src.Q1[k])
        speed = dec(endpoint_speed(src, k, side))
        require(abs(float(speed)-raw["cs2_source_"+side]) < TOL, "source sound speed")
        params.append((n/mu, p, mu, speed))
    (q0, p0, mu0, s0), (q1, p1, mu1, s1) = params
    scale, dq = (mu1**2-mu0**2)/2, q1-q0
    f = ((p1-p0)/scale-q0)/dq
    require(0 < f < 1 and dq > 0 and scale > 0, "strict area")
    x, g = profile(f, *(scale*q*(1-s)/(dq*mu**2*s) for q, _, mu, s in params))
    xn, gn = [list(map(dec, cert[key])) for key in ("u", "g")]
    require(xn == sorted(set(xn)) and xn[0] == 0 and xn[-1] == 1 and min(gn) > 0,
            "native shape")
    np.testing.assert_allclose(list(map(float, xn)), list(map(float, x)), rtol=TOL, atol=TOL)
    np.testing.assert_allclose(list(map(float, gn)), list(map(float, g)), rtol=TOL, atol=TOL)
    mass, moment = primitive(xn, gn, Decimal(1))
    require(abs(mass-1) < TOL and abs(moment-f) < TOL, "native moments")

    def state(u):
        y, Y = primitive(x, g, u)
        mu = (mu0*mu0 + 2*scale*u).sqrt()
        return mu*(q0+dq*y), p0+scale*(q0*u+dq*Y)

    def coord(mu):
        return (mu**2-mu0**2)/(2*scale)

    low, high = cert["cs2_lower"], cert["cs2_upper"]
    require(0 < low <= high < 1, "strict speed enclosure")
    speed_error = 0.
    speeds = []
    for t, rate in zip(xn, gn, strict=True):
        q = q0+dq*primitive(xn, gn, t)[0]
        speed = float(q/(q+(mu0**2+2*scale*t)*dq*rate/scale))
        speeds.append(speed)
        require(low-TOL <= speed <= high+TOL, "speed outside enclosure")
        if t in (0, 1):
            target = float(s0 if t == 0 else s1)
            result = raw["cs2_left" if t == 0 else "cs2_right"]
            speed_error = max(speed_error, abs(target-speed), abs(target-result))
    require(speed_error < TOL, "endpoint derivative mismatch")
    effective = out.mub if out.Il == 1 else out.mub + out.charge_fraction_grid*out.muq
    mu, n, p, eps = [list(map(dec, a[interior])) for a in (effective, out.nb, out.p, out.eps)]
    require(all(b > a for arr in (mu, n, p, eps) for a, b in zip(arr, arr[1:])), "ordering")
    u = [coord(m) for m in mu]
    pin_error = max(min(abs(t-v) for v in u) for t in xn)
    require(pin_error < TOL, "missing structural knot")
    n_error = p_error = euler = Decimal(0)
    for m, t, density, pressure, energy in zip(mu, u, n, p, eps, strict=True):
        nr, pr = state(t)
        n_error = max(n_error, abs(nr/density-1))
        p_error = max(p_error, abs(pr/pressure-1))
        euler = max(euler, abs((m*density-pressure)/energy-1))
        if analytic:
            require(max(abs(dec(K)*m**3/density-1), abs(3*pressure/energy-1)) < TOL,
                    "conformal analytic limit")
    require(max(n_error, p_error, euler) < TOL, "export or first-law mismatch")
    # Two separate downstream approximations at fixed knots. Integrated
    # absolute local error avoids cancellation between over/undershoots.
    trap = mid = Decimal(0)
    for k in range(count+1):
        dm = mu[k+1]-mu[k]
        dp = p[k+1]-p[k]
        avg = 2*dp/(dm*(mu[k+1]+mu[k]))
        require(n[k]/mu[k] < avg < n[k+1]/mu[k+1], "exported bridge area")
        trap += abs(dm*(n[k+1]+n[k])/2 - dp)
        _, pm = state(coord(mu[k]+dm/2))
        mid = max(mid, abs((p[k+1]+p[k])/2-pm))
    return dict(n_bridge=count, cs2_at_cuts=speeds,
                peak_at_cuts_over_endpoint=max(speeds)/max(speeds[0], speeds[-1]),
                diagnostic_only=info["diagnostic_only"],
                n_rel=float(n_error), pressure_rel=float(p_error), euler_rel=float(euler),
                endpoint_speed_abs=speed_error, breakpoint_abs=float(pin_error),
                moment_abs=float(max(abs(mass-1), abs(moment-f))),
                trapezoid_l1_over_dp=float(trap/(p1-p0)),
                linear_midpoint_max_over_dp=float(mid/(p1-p0)))


def sweep(crust, core, analytic=False):
    rows, identity = [], None
    for count in GRIDS:
        out, info = match_crust_core(crust, core, method="causal_moment",
                                     n_bridge=count, drop_composition=True)
        key = (info["i1"], info["i2"], info["native_report"]["moment_profile"])
        if identity is None:
            identity = key
        require(key == identity, "endpoint or bridge profile depends on output sampling")
        rows.append(check_export(crust, core, out, info, count, analytic))
    for field in ("trapezoid_l1_over_dp", "linear_midpoint_max_over_dp"):
        require(rows[-1][field] < rows[0][field]/10, f"failed refinement of {field}")
    return dict(source_indices=list(identity[:2]), profile=identity[2], resolutions=rows,
                retained_cells={k: info["cell_audit"][k] for k in ("crust", "core")})


def run():
    inputs = ("GPPVA_FSU2", "GM_GM1", "BBB_BHF2")
    sources = {s: read_compose(DATA/s) for s in inputs}
    digests = {s: {f.name: sha256(f.read_bytes()).hexdigest() for f in sorted((DATA/s).glob("eos.*"))
                   if f.suffix in {".thermo", ".nb", ".t", ".yq", ".compo"}} for s in inputs}
    with localcontext() as ctx:
        ctx.prec = 70
        cases = {"GPPVA_FSU2__"+s: sweep(sources["GPPVA_FSU2"], sources[s]) for s in inputs[1:]}
        cases["conformal"] = sweep(conformal(890., 960.), conformal(1060., 1120.), True)
    return dict(scope="bridge only", decimal_digits=70, tolerance=TOL,
                rational=exact_grid(), source_sha256=digests, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    report = run()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False)+"\n",
                           encoding="utf-8")
