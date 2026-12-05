"""Two-branch checks of EOS definition and a shared compactness shift.

Fixed LFA n=1 is the scientific anchor. The alternative energy polytrope
of equal compactness is an explicitly different background. Scan offsets
were fixed symmetrically, independently of any two-branch fit.
"""
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq, minimize_scalar

from compose_modes.background import solve_background
from compose_modes.radial import KRPolytrope
from compose_modes.rotating_modes import Pencil, RestMassPolytrope, SlowRotationBackground

from uniform_bridge import grid


def solve(eos, c):
    h = brentq(lambda h: solve_background(eos, central_h=h, rtol=1e-10,
                                          max_step_h=.006).compactness-c, .15, .39, xtol=1e-12)
    star = solve_background(eos, central_h=h, rtol=1e-11, max_step_h=.002)
    bg = SlowRotationBackground.solve(star, rtol=2e-11, step=.02)
    p = Pencil(bg,2,12,15,grid(40,.5))
    verify = Pencil(bg,2,12,15,grid(37,.37),project=False)
    result = dict(requested_C=c, actual_C=star.compactness,
                  eos=eos.kind, central_h=h, surface_radius_km=star.radius_km)
    for label, bracket in (("secondary",(.39,.455)), ("sectoral",(.554,.612))):
        k = minimize_scalar(lambda k:p.fit(k)[0],bounds=bracket, method="bounded",
                            options={"xatol":2e-12}).x
        if min(k-bracket[0], bracket[1]-k) < 2e-5:
            raise RuntimeError(f"{label} search outside bracket")
        err,vec,rank = p.fit(k)
        result[label] = dict(kappa=k, fit_rms=err, rank=rank,
                             offgrid=max(verify.validate(k,vec).values()))
    return result


def main():
    k = 160.7001460058232
    eos = RestMassPolytrope(k)
    alternate = KRPolytrope(k,1)
    rows = []
    intervals = []
    for c0, refs in ((.15,(.4313,.5907)),(.165,(.4206,.5796))):
        ds = np.array([-.005,-.003,-.001,0,.001,.003,.005])
        cc = c0 + ds
        scan = [solve(eos,c) for c in cc]
        for q in scan:
            q["nominal_C"] = c0
        rows.extend(scan)
        for branch, target in zip(("secondary","sectoral"), refs):
            vals = [p[branch]["kappa"] for p in scan]
            if not all(np.diff(vals) < 0):
                raise RuntimeError(f"{branch} scan is not monotone")
            p = PchipInterpolator(cc, vals)
            bounds = [brentq(lambda c:p(c)-target*factor, cc[0],cc[-1])
                      for factor in (1.001,.999)]
            intervals.append(dict(nominal_C=c0,branch=branch,
                                  reference=target,C_for_reference=brentq(lambda c:p(c)-target,cc[0],cc[-1]),
                                  C_acceptance_interval=bounds,derivative_at_nominal=float(p.derivative()(c0))))
        q = solve(alternate,c0)
        q["nominal_C"] = c0
        rows.append(q)
        print(c0,intervals[-2:],q,flush=True)
    out = dict(source="gr-qc/0210102v1 Eq.5, Figs 3/7 and Table II/IV model 9",
               interpolation="PCHIP of independently recomputed equilibrium+pencil samples",
               acceptance_relative=.001, rows=rows, intervals=intervals)
    Path(__file__).with_name("density_conventions.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
