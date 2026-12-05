"""Spherical BU0 fluid mode anchors for the rapidly rotating BU sequence.

From the repository root run with PYTHONPATH=.:python_frontend. This is a
targeted complex determinant solve in two separated frequency neighborhoods.
"""
import argparse
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from scipy.optimize import newton

from compose_modes.background import solve_background
from compose_modes.exterior import ExteriorProblem
from compose_modes.operators import C_KM
from compose_modes.polar import PolarOperator
from compose_modes.rotating_modes import RestMassPolytrope
from reference.fullgr.oracles import Counter, polar_matrix


def run():
    spec = json.loads(Path("specs/full_gr/axisymmetric_equilibrium_matrix.json").read_text())["model"]
    length = spec["length_unit_km"]
    eos = RestMassPolytrope(spec["K_mass_units"] * length**2)
    star = solve_background(eos, central_h=spec["h_c"], max_step_h=.002)
    # Each repeated Gauss collocation point needs one inverse TOV lookup.
    star.state_at_radius = lru_cache(maxsize=8192)(star.state_at_radius)
    polar = PolarOperator(star, "equilibrated", 2)
    ext = ExteriorProblem.from_background(star, 2, "polar")
    scale = 2*np.pi*star.mass_geom_km/C_KM  # k=M omega/c for f measured in Hz
    result = dict(mass_solar=star.mass_geom_km/length, radius_km=star.radius_km,
                  EOS_K_km2=eos.K, central_h=star.central_h, modes={})
    for mode, start_hz, paper_fd_hz, paper_ivp_hz in [
            ("f", 1560, 1578.0, 1578.2), ("p1", 3670, 3706.8, 3714.2)]:
        rows = []
        winding = {}
        seed = start_hz - 1j
        for cells, points, inner, outer, angle in [(24,48,.003,4e-4,1.0),
                                                   (48,72,.0015,1e-4,1.2),
                                                   (96,96,.00075,2.5e-5,1.4)]:
            count = Counter()
            def radiation(k):
                wave = ext.collocation(k*C_KM/star.mass_geom_km, star.radius_km,
                                       theta=angle, points=points, scale=10.)["state"].copy()
                wave[1] *= star.radius_km/star.mass_geom_km
                return wave
            def matrix(freq):
                return polar_matrix(polar, freq*scale, cells, count, radiation,
                                    center=inner, surface=outer)
            freq = newton(lambda z: np.linalg.det(matrix(z)), seed, x1=seed+4.,
                          maxiter=20, tol=2e-7)
            mat = matrix(freq)
            s = np.linalg.svd(mat/np.linalg.norm(mat,axis=0),compute_uv=False)
            rows.append(dict(cells=cells, exterior_points=points, center_r_fraction=inner,
                             surface_enthalpy_fraction=outer, ecs_rad=angle,
                             f_real_Hz=freq.real, f_imag_Hz=freq.imag,
                             scaled_singular_ratio=s[-1]/s[0], interior_ops=count.n))
            # One nested 16/32-sample argument-principle check at intermediate
            # discretization. Use the analytic raw determinant, unscaled.
            if cells == 48:
                ring_hz = 20.
                circle = freq + ring_hz*np.exp(2j*np.pi*np.arange(32)/32)
                trace = np.array([np.linalg.det(matrix(z)) for z in circle])
                for stride in (2,1):
                    sub = trace[::stride]
                    increments = np.angle(np.roll(sub,-1)/sub)
                    winding[str(len(sub))] = dict(
                        turns=float(increments.sum()/(2*np.pi)),
                        max_phase_step_rad=float(max(abs(increments))),
                        min_over_max_abs=float(min(abs(sub))/max(abs(sub))))
                winding["radius_Hz"] = ring_hz
                winding["center_Hz"] = [freq.real, freq.imag]
                winding["scope"] = "sampled raw determinant count, no stellar branch completeness"
            seed = freq
        result["modes"][mode] = dict(refinements=rows, disk=winding,
            KK20_spherical_eigenvalue_Hz=paper_fd_hz,
            KK20_finite_IVP_3120x50_7e_minus7_Hz=paper_ivp_hz,
            delta_eigenvalue_Hz=seed.real-paper_fd_hz, delta_IVP_Hz=seed.real-paper_ivp_hz)
    return result

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), indent=2, allow_nan=False)+"\n")
