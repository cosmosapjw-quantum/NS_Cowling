"""Digitize the vector markers and solve the leading-order Idrisy et al. n=1 sequence."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET

import numpy as np
from scipy.optimize import brentq, minimize_scalar

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "artifacts/full_gr/G23_development/g21_bridge"))
from uniform_bridge import DropPressureDerivative, grid
from compose_modes.background import solve_background
from compose_modes.rotating_modes import Pencil, RestMassPolytrope, SlowRotationBackground

FIG_SHA = "1c9e95a7dfae1f5abd77f6e669ea5f4da8005ba9ab915228e8ec42e77be74a55"


def extract(figure):
    if hashlib.sha256(figure.read_bytes()).hexdigest() != FIG_SHA:
        raise ValueError("Require Rplotn=1data.pdf from arXiv:1410.7360v1")
    trace = subprocess.check_output(["mutool", "draw", "-F", "trace", "-o", "-", str(figure), "1"])
    ticks_x, ticks_y, boxes = [], [], []
    for path in ET.fromstring(trace).iter("stroke_path"):
        if path.get("color") != "0 0 0" or path.get("transform") != "1 0 0 1 0 0":
            continue
        points = [(float(e.get("x")), float(e.get("y"))) for e in path if e.tag in ("moveto", "lineto")]
        if len(points) == 4 and path[-1].tag == "closepath":
            size = np.ptp(points, axis=0)
            if np.allclose(size, 5.4, atol=.001):
                boxes.append(np.mean(points, axis=0))
        elif len(points) == 2:
            (x0, y0), (x1, y1) = points
            if x0 == x1 and abs(y0-y1-7.2) < .001:
                ticks_x.append(x0)
            if y0 == y1 and abs(x1-x0-5.56093) < .001:
                ticks_y.append(y0)
    if (len(ticks_x), len(ticks_y), len(boxes)) != (7, 5, 12):
        raise ValueError("Vector geometry changed")
    # Tick labels read from the PDF text, left to right and bottom to top.
    xmap = np.polyfit(sorted(ticks_x), np.arange(7)*.02+.12, 1)
    ymap = np.polyfit(sorted(ticks_y, reverse=True), np.arange(5)*.02+.52, 1)
    data = [(round(float(np.polyval(xmap,x)), 5), round(float(np.polyval(ymap,y)), 5))
            for x,y in sorted(boxes, key=lambda p:p[0])]
    return data


def run(figure):
    eos = RestMassPolytrope(160.7001460058232)
    rows = []
    branch = {kind: [] for kind in (Pencil, DropPressureDerivative)}
    shape_points = np.linspace(0., 1., 101)
    for compactness, printed in extract(figure):
        def compactness_residual(h):
            return solve_background(eos, central_h=h, rtol=5e-11, max_step_h=.005).compactness-compactness
        h = brentq(compactness_residual, .005, .78, xtol=1e-13)
        star = solve_background(eos, central_h=h, rtol=1e-11, max_step_h=.002)
        bg = SlowRotationBackground.solve(star, rtol=2e-11, step=.02)
        for kind, history in branch.items():
            if len(history) >= 2:
                center = 2*history[-1]-history[-2]
            elif history:
                center = history[-1]-.006
            else:
                center = .610
            lower_shape = None
            for lmax, n, width in ((10, 12, .004), (16, 18, .0014)):
                p = kind(bg, 2, lmax, n, grid(3*n, .5))
                off = kind(bg, 2, lmax, n, grid(2*n+7, .37), project=False)
                bounds = (center-width, center+width)
                result = minimize_scalar(lambda k:p.fit(k)[0], bounds=bounds, method="bounded",
                                         options={"xatol":1e-12})
                if not result.success or min(result.x-bounds[0],bounds[1]-result.x)<1e-5:
                    raise ValueError(f"Lost sectoral branch at C={compactness}, {kind.__name__}")
                resid, vec, rank = p.fit(result.x)
                fields = p.profile(vec, shape_points)
                shape = np.concatenate([fields[k] for k in (("U",2),("W",3),("V",3),("U",4))])
                shape /= np.linalg.norm(shape)
                overlap = None if lower_shape is None else float(shape @ lower_shape)
                if overlap is not None and overlap < .99:
                    raise ValueError("Refined eigenfunction changed branch")
                lower_shape, center = shape, result.x
                rows.append(dict(C=compactness, lmax=lmax, nbasis=n, C_actual=float(star.compactness),
                                 central_h=float(h), figure_kappa=printed, model=kind.__name__,
                                 kappa=float(result.x), difference=float(result.x-printed),
                                 overlap_with_coarse=overlap,
                                 off_grid_max=max(off.validate(result.x,vec).values()), residual=resid))
            history.append(center)
    return dict(figure_sha256=FIG_SHA, source="arXiv:1410.7360v1 source Rplotn=1data.pdf, Fig. 2",
                rmode="m=2 sectoral, n=1, leading order; independent group",
                figure_rounding="Coordinates reconstructed from vector symbol centers, rounded to 0.00001; visible values in increments of 0.0001",
                model="fixed dimensionless compactness, lower-central-enthalpy root; no radial-stability selection",
                rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--figure", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.figure), indent=2, allow_nan=False)+"\n")
