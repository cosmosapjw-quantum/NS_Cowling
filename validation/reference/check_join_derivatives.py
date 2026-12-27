"""Independent finite differences of the joined fixed-entropy energy tangent."""
import argparse
import math
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from compose_cowling._run_io import digest, write_json
from compose_eos.artifact import digest as digest_value
from compose_eos.rkte_lagrangian_star import EOS
from compose_eos.rkte_multilepton import BaryonFit
from compose_modes.cowling_cli import _runtime
from compose_modes.muon_star import _inputs


ENTROPY = .08
END = .115
TARGETS = (.086, .097, .103, .107, .112, .117, .1192, .125, .141, .162, .193, .223, .37, .53)


def derivative(f, step):
    """Fourth-order centred difference. Inputs may be vectors."""
    return (8*(f(step)-f(-step)) - (f(2*step)-f(-2*step)))/(12*step)


def at_entropy(fit, n, y, temp):
    def residual(t):
        return fit.matter(n, t, *y)["s"] - ENTROPY

    t = brentq(residual, temp-.1, temp+.1, xtol=1e-12)
    return fit.matter(n, t, *y)


def physical_hessian(fit, eq):
    """Perturb each composition while independently restoring entropy."""
    y = np.array([eq["Ye"], eq["Ymu"]])

    def gradient(offset):
        q = at_entropy(fit, eq["n"], y + offset, eq["T"])
        return np.array([q["mu_e"], q["mu_mu"]])

    first = derivative(lambda v: gradient([v, 0.]), 5e-5)
    # A relative step keeps the dilute fraction positive. Compute the
    # mixed term from column one to avoid subtracting almost equal electron
    # potentials across the exponentially small muon-density increments.
    last = derivative(lambda v: gradient([0., y[1]*v])[1], .002)/y[1]
    return np.array([[first[0], first[1]], [first[1], last]])


class Tangent:
    def __init__(self, beta, raw):
        self.fit = BaryonFit(beta, raw)
        self.base = EOS(beta, raw)

    @lru_cache(maxsize=32)
    def state(self, n):
        _, _, _, ye, _, _, _, he, _ = self.base.props(n)
        outer = np.array([ye, 0.]), np.diag([he, 0.])
        if n <= .10:
            return outer
        eq = self.fit.isentrope(n, ENTROPY)
        inner = np.array([eq["Ye"], eq["Ymu"]]), physical_hessian(self.fit, eq)
        if n >= END:
            return inner
        u = math.log(n/.10)/math.log(END/.10)
        # Integral of the normalized beta(3,3) density.
        w = u**3*(10 - 15*u + 6*u*u)
        return tuple((1-w)*a + w*b for a,b in zip(outer, inner, strict=True))

    def check(self, n, step):
        y, _ = self.state(n)

        def values(dx):
            y1, h1 = self.state(n*math.exp(dx))
            delta = y - y1
            return .5*delta@h1@delta, h1@delta, y1

        # The equilibrium energy cancels before differentiation. This
        # computes [dP_fixed/dn - dP_beta/dn] without subtracting rest masses.
        a,b = values(-step),values(step)
        c,d = values(-2*step),values(2*step)
        pressure = (16*(a[0]+b[0])-(c[0]+d[0]))/(12*step**2)
        force_x = (8*(b[1]-a[1])-(d[1]-c[1]))/(12*step)
        slope = (8*(b[2]-a[2])-(d[2]-c[2]))/(12*step)
        return float(pressure), float(-slope@force_x)

    def direct(self, n, step):
        # Away from the join compare directly with the parent pressure laws.
        if n < .10:
            y = self.base.scalar(n, ENTROPY)[4]

            def residual(dx):
                d = n*math.exp(dx)
                return self.base.scalar(d, ENTROPY, y)[1]-self.base.scalar(d, ENTROPY)[1]
        elif n > END:
            row = self.fit.isentrope(n, ENTROPY)
            y = [row["Ye"], row["Ymu"]]

            def residual(dx):
                d = n*math.exp(dx)
                p = at_entropy(self.fit, d, y, row["T"])["p"]
                return p-self.fit.isentrope(d, ENTROPY)["p"]
        else:
            return None
        return float(derivative(residual, step)/n)


def run():
    from compose_modes.joined import prepare_joined

    runtime = _runtime()
    source = digest(__file__)
    beta,raw,_,pins = _inputs(129)
    test = Tangent(beta,raw)
    bg,profile,meta = prepare_joined(.55, response_points=513, join_end=END)
    grid = np.asarray(meta["density_grid_fm3"])
    table = np.asarray(profile)
    if table.shape != (len(grid)+1,5) or not np.all(np.diff(grid)>0):
        raise ValueError("unexpected joined profile")
    # Select rows by density. Material changes across the bridge are fast
    # enough that interpolating the final gaps back to TARGETS biases a test.
    result = []
    for target in TARGETS:
        j = int(np.argmin(abs(grid-target)))
        n = float(grid[j])
        h, d1, d2, _, _ = table[j+1]
        if (abs(h-bg.eos.enthalpy_at_density(n))>2e-14 or
                abs(n-target)>.003 or min(abs(n-.1),abs(n-END))<1.e-4):
            raise ValueError("unexpected sampling or density map")
        ce = float(bg.eos.sound_speed2_grid([h])[0])
        mu = float(bg.eos.base.evac*math.exp(h))
        d = float(d1+d2)
        # Solve D = 1/chi_e - 1/chi_f for the pressure-derivative difference.
        if not (d>0 and 0<ce<=1 and ce*d<1):
            raise ArithmeticError("nonphysical inverse derivative")
        production = mu*ce*ce*d/(1-ce*d)
        coarse, _ = test.check(n,2e-4)
        fine, mixed = test.check(n,1e-4)
        direct = test.direct(n,1e-4)
        values = [coarse, fine, mixed] + ([] if direct is None else [direct])
        if not np.all(np.isfinite(values)) or min(values)<=0:
            raise ArithmeticError("failed energy or pressure difference")
        error = max(abs(v/production-1) for v in values)
        row = dict(n_fm3=n, profile_mev=production, energy_mev=fine, mixed_mev=mixed,
                   pressure_mev=direct, energy_step_change=abs(coarse/fine-1),
                   max_relative=error)
        print(row,flush=True)
        result.append(row)

    if runtime != _runtime() or source != digest(__file__) or _inputs(129)[3]!=pins:
        raise RuntimeError("inputs changed during independent replay")
    limit = 2e-6
    worst = max(r["max_relative"] for r in result)
    return dict(schema="ns_cowling.join_derivatives.v1", script_sha256=source,
                sources_sha256=runtime["sources_sha256"], python=runtime["python"],
                input_sha256=pins, profile_sha256=digest_value(profile), seed=None,
                density_fm3=.55, response_points=513, join_end_fm3=END, entropy_kB=ENTROPY,
                rows=result, max_relative=worst, tolerance=limit, passed=worst<limit)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    if args.output.is_symlink() or args.output.exists():
        parser.error("choose a new output path")
    report=run()
    write_json(args.output,report)
    raise SystemExit(int(not report["passed"]))
