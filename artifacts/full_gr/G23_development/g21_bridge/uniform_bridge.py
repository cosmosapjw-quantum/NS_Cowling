"""Independent n=0 background control for the G21 axial-led hybrid benchmark.

Run from repository root with one BLAS thread and PYTHONPATH=python_frontend.
The homogeneous Schwarzschild interior is a formal incompressible reference.
"""
import json
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

from compose_modes.rotating_modes import Pencil


@dataclass
class UniformInterior:
    compactness: float
    radius_km: float = 1.0

    def state_at_radius(self, x):
        c = self.compactness
        s = np.sqrt(1 - 2 * c * x**2)
        a = np.sqrt(1 - 2 * c)
        lapse = (3 * a - s) / 2
        density = 3 * c / (4 * np.pi)
        p = density * (s - a) / (2 * lapse)
        dphi = c * x / (s * lapse)
        return SimpleNamespace(epsilon=density, pressure=p, Phi=np.log(lapse),
                               Lambda=-np.log(s), dPhi_dr=dphi,
                               dLambda_dr=2 * c * x / s**2, de_dr=0.,
                               dP_dr=-(density + p) * dphi)

    def state_at_enthalpy(self, h):
        if h != 0:
            raise ValueError("only the free-surface state is needed")
        return self.state_at_radius(1.)


class FrameDragging:
    def __init__(self, c):
        self.tov = UniformInterior(c)
        a = np.sqrt(1 - 2 * c)
        # Hartle w=Omega-omega before normalization; w=1+b*x² near x=0.
        self.b = (2 / 5) * (2 * c + 2 * c / (3 * a - 1))
        self.x0 = 1.e-6

        def equation(x, y):
            state = self.tov.state_at_radius(x)
            g = state.dPhi_dr + state.dLambda_dr
            return y[1], (g-4/x)*y[1] + 4*g*y[0]/x

        sol = solve_ivp(equation, (self.x0, 1.),
                        [1+self.b*self.x0**2, 2*self.b*self.x0],
                        method="DOP853", dense_output=True, rtol=2e-12,
                        atol=1.e-14, max_step=.02)
        if not sol.success:
            raise RuntimeError(sol.message)
        self.sol = sol.sol
        w, dw = self.raw(1.)
        self.normalizer = w + dw / 3

    def raw(self, x):
        if x < self.x0:
            return np.array([1+self.b*x*x, 2*self.b*x])
        return self.sol(x)


class DropPressureDerivative(Pencil):
    """The specific published n=1 ablation, measured here on n=0."""

    def assemble(self):
        self.samples["Hprime"] += self.samples["H"] * self.samples["g"]
        return super().assemble()


def grid(n, offset):
    return .5 * (1 - np.cos(np.pi * (np.arange(n)+offset) / n))


def solve_pair(c, lmax, n, model, seeds, width):
    bg = FrameDragging(c)
    p = model(bg, 2, lmax, n, grid(3*n, .5))
    validate = model(bg, 2, lmax, n, grid(2*n+9, .37), project=False)
    xp = np.linspace(0, 1, 101)
    result = []
    for seed in seeds:
        bounds = (seed-width, seed+width)
        opt = minimize_scalar(lambda k: p.fit(k)[0], bounds=bounds,
                              method="bounded", options={"xatol": 3.e-12})
        if not opt.success or min(abs(opt.x-e) for e in bounds) < 1.e-4*width:
            raise ValueError(f"branch escaped {bounds} at {c}")
        rms, vec, rank = p.fit(opt.x)
        err = validate.validate(opt.x, vec)
        prof = p.profile(vec, xp)
        # Common low harmonics retain the U2(surface)=1 phase convention.
        signature = np.concatenate([prof[k] for k in
                                    (("U",2),("U",4),("V",3),("W",3))])
        result.append((dict(kappa=opt.x, fit_rms=rms, rank=rank,
                            max_offgrid=max(err.values())), signature))
    return result


def main():
    cs = [.0001, .03, .06, .09, .12, .15, .165]
    labels = ("secondary", "sectoral")
    literature = {.15: [.3879, .5991], .165: [.3786, .5903]}
    # Lindblom-Ipser (6.4) for degree 5, m=2; z=kappa/2.
    z = brentq(lambda z: 15*z**3-9*z**2-3*z+1, .2, .3)
    newtonian = np.array([2*z, 2./3])
    rows = []
    for model in (Pencil, DropPressureDerivative):
        coarse = []
        prev_signatures = None
        for i, c in enumerate(cs):
            if i == 0:
                seeds = newtonian
            elif i == 1:
                seeds = coarse[-1] - .5*(c-cs[i-1])
            else:
                slope = (coarse[-1]-coarse[-2])/(cs[i-1]-cs[i-2])
                seeds = coarse[-1]+slope*(c-cs[i-1])
            cases = solve_pair(c, 8, 9, model, seeds, .01)
            vals = np.array([case["kappa"] for case, _ in cases])
            sigs = [s for _, s in cases]
            for j, (q, sig) in enumerate(cases):
                prev = None if prev_signatures is None else prev_signatures[j]
                overlap = None if prev is None else float(prev@sig/(np.linalg.norm(prev)*np.linalg.norm(sig)))
                rows.append(dict(model=model.__name__, c=c, branch=labels[j],
                                 lmax=8, n=9, overlap_previous=overlap, **q))
            prev_signatures = sigs
            coarse.append(vals)
        for c in literature:
            idx = cs.index(c)
            for lmax,n in ((12,13), (16,16)):
                for j, (q, _) in enumerate(solve_pair(c,lmax,n,model,coarse[idx],.003)):
                    ref = literature[c][j]
                    rows.append(dict(model=model.__name__, c=c, branch=labels[j],
                                     lmax=lmax,n=n, reference=ref,
                                     relative_difference=(q["kappa"]-ref)/ref, **q))
            print(model.__name__, c, [r["kappa"] for r in rows if r["c"]==c and r["model"]==model.__name__ and r["lmax"]==16], flush=True)
    weak = []
    for c in (1.e-4, 2.e-4):
        weak.append([q["kappa"] for q, _ in solve_pair(c, 10, 12, Pencil, newtonian, .003)])
    zero = 2*np.array(weak[0])-np.array(weak[1])
    out = dict(exact_newtonian=newtonian.tolist(), small_C_inputs=[.0001,.0002],
               weak_solutions=weak, linear_C_zero=zero.tolist(),
               linear_C_zero_error=(zero-newtonian).tolist(), background="exact homogeneous Schwarzschild interior, R=1, G=c=1",
               source="gr-qc/0210102v1, uniform n=0, text of Figs 3/6 and Table IV model 4",
               raw=rows)
    Path(__file__).with_name("uniform_bridge.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
