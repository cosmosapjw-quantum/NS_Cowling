"""Scoped adapters for specialized stellar oscillation operators.

Each sector requires its own physical input. Frequencies use exp(-i omega t)
and inertial time. The output never promotes a root to a family or damping
measurement from its frequency alone.
"""
from __future__ import annotations

from dataclasses import asdict
from hashlib import sha256
from inspect import signature
import json
import math
from numbers import Complex, Real

import numpy as np

from .elastic import ElasticAxialProblem, ElasticMaterial, polar_cowling, torsional_cowling
from .operators import C_KM
from .rotating_modes import RotatingModeProblem
from .superfluid_coupled import CoupledCore
from .superfluid_radial import CounterflowProfile, counterflow_fem


class MaterialSpectrumError(ValueError):
    """Invalid sector, physical input or controls, or incomplete numerical evidence."""


def _require(ok, msg):
    if not ok:
        raise MaterialSpectrumError(msg)


def _integer(x, lo, hi, key):
    _require(type(x) is int and lo <= x <= hi, f"{key} must be an integer in [{lo}, {hi}]")


def _real(x):
    return isinstance(x, Real) and not isinstance(x, bool) and math.isfinite(x)


def _seed(z, name):
    _require(isinstance(z, Complex) and not isinstance(z, bool) and
             _real(z.real) and _real(z.imag) and z.real > 0, f"invalid complex {name}")
    return complex(z)


def _values(omega):
    _require(_real(omega), "nonfinite frequency")
    return dict(omega_rad_s=float(omega), frequency_hz=float(omega)/math.tau,
                imag_omega_rad_s=None, damping_time_s=None, family=None, overtone=None)


def _local(status, omega, diagnostics, **details):
    # Leave a rejected trial available for audit without reporting a frequency.
    admitted = status in {"LOCAL_COMPLEX_CANDIDATE", "LOCAL_REAL_PROJECTION",
                          "LOCAL_NEAR_ZONE_CANDIDATE"}
    candidates = [dict(_values(omega), status=status)] if admitted else []
    return dict(candidates=candidates, status=status, diagnostics=diagnostics, **details)


def _rotation(p, *, bracket_kappa, degree=8, scan=13):
    _integer(degree, 3, 18, "degree")
    _integer(scan, 5, 41, "scan")
    _require(isinstance(bracket_kappa, (tuple, list)) and len(bracket_kappa) == 2
             and all(_real(x) for x in bracket_kappa), "signed kappa bounds required")
    lo, hi = bracket_kappa
    _require(-2 < lo < hi < 2 and (lo > 0 if p.m > 0 else hi < 0), "signed kappa bracket")
    mode = p.solve_local_branch(degree=degree, bracket=(lo, hi), scan=scan)
    d = mode.evidence
    status = mode.character["root_status"]
    if len(d["local_candidates"]) != 1:
        status = "AMBIGUOUS_LOCAL_MINIMA"
    return _local(status, mode.frequency().real,
                  dict(trial_kappa=mode.kappa, fit_residual=mode.residual,
                       offgrid_residual=d["max_offgrid_residual"],
                       omitted_angular_residual=d["omitted_angular_residual"],
                       surface_matching=d["surface_matching"],
                       harmonic_weights=mode.weights, local_minima=d["local_candidates"],
                       trial_corotating_rad_s=mode.frequency("corotating").real),
                  scope="axial-led first-order barotropic near-zone pencil",
                  background_id=p.background_id, spin_rad_s=p.background.omega_rad_s,
                  rotation_order=p.rotation_order, parity=p.parity_family,
                  m=p.m, ell_max=p.l_truncation, bracket_kappa=list(bracket_kappa),
                  degree=degree, scan=scan)


def _torsional(material, *, ell, mesh=64, count=3):
    _integer(ell, 1, 20, "ell")
    _integer(mesh, 8, 256, "mesh")
    _integer(count, 1, min(mesh, 64), "count")
    _require(material.ratio > 0, "a solid with nonzero shear modulus is required")
    def solve(n):
        result = torsional_cowling(material, ell, n, count)
        return result["w"], result["residuals"]
    rows = _real_pairs(solve, mesh, material.background.radius_km, ell == 1)
    return dict(scope="torsional Cowling, free traction at both shell faces",
                status="FINITE_ELEMENT_APPROXIMATION", candidates=rows, ell=ell,
                material_id=material.identity, radius_km=material.background.radius_km,
                meshes=[mesh, 2*mesh])


def _counterflow(profile, *, ell, radius_km, mesh=64, count=3):
    _integer(ell, 0, 20, "ell")
    _integer(mesh, 8, 512, "mesh")
    _integer(count, 1, min(mesh-1, 64), "count")
    _require(_real(radius_km) and radius_km > 0, "full stellar radius in km required")
    def solve(n):
        return counterflow_fem(profile, ell, cells=n, modes=count)["k"], [None]*count
    rows = _real_pairs(solve, mesh, radius_km, ell == 0)
    digest = sha256()
    for arr in (profile.x, profile.h, profile.B, profile.Phi, profile.Lambda):
        digest.update(arr.astype("<f8", copy=False).tobytes())
    return dict(scope="decoupled relative motion, regular center or thermal contact",
                status="FINITE_ELEMENT_APPROXIMATION", candidates=rows, ell=ell,
                profile_sha256=digest.hexdigest(), inner=profile.inner, outer=profile.outer,
                radius_km=radius_km, meshes=[mesh, 2*mesh])


def _real_pairs(solve, mesh, radius, has_zero):
    coarse, _ = solve(mesh)
    fine, residuals = solve(2*mesh)
    _require(len(coarse) == len(fine) == len(residuals) > 0, "incomplete eigensystem")
    result = []
    for i, (v, w, err) in enumerate(zip(coarse, fine, residuals)):
        zero = i == 0 and has_zero
        _require((v == w == 0 if zero else v > 0 and w > 0)
                 and (i == 0 or (coarse[i-1] < v and fine[i-1] < w)), "invalid ordered roots")
        result.append(dict(_values(w*C_KM/radius), omega_R_over_c=w, discrete_index=i,
                           status="STATIC_NULL" if zero else "REAL_RITZ_VALUE",
                           mesh_shift_hz=abs(w-v)*C_KM/(radius*math.tau),
                           algebraic_residual=err))
    return result


def _polar(material, *, ell, mesh=64, count=3, compression_projection=True,
           solid_projection=False, split_shell_mesh=False):
    _integer(ell, 2, 8, "ell")
    _integer(mesh, 20, 256, "mesh")
    _integer(count, 1, 64, "count")
    _require(type(compression_projection) is bool, "boolean compression projection required")
    _require(material.ratio > 0 and material.top < 1, "positive shear and finite ocean required")
    _require(type(solid_projection) is bool and type(split_shell_mesh) is bool,
             "boolean shell controls")
    p = polar_cowling(material, ell, mesh, compression_projection=compression_projection,
                      solid_projection=solid_projection, split_shell_mesh=split_shell_mesh)
    lam = p["lambda_values"]
    # Keep the underlying weak form's numerical null band. Small positive
    # eigenvalues can be polluted by the fluid displacement nullspace.
    _require(p["mass_min"] > 0 and np.isfinite(lam).all() and min(lam) > -1e-7,
             "indefinite polar pencil")
    indices = np.flatnonzero(lam >= 1e-7)
    _require(len(indices) >= count, "not enough positive polar Ritz values")
    rows = []
    for j in indices[:count]:
        w = math.sqrt(lam[j])
        rows.append(dict(_values(w*C_KM/material.background.radius_km), omega_R_over_c=w,
                         status="DISCRETE_POLAR_DIAGNOSTIC", discrete_index=int(j),
                         shear_fraction=p["shear_fraction"][j], algebraic_residual=p["residuals"][j]))
    return dict(scope="polar Cowling shear and compression, possible nullspace pollution",
                status="DISCRETE_POLAR_DIAGNOSTIC", candidates=rows, ell=ell, mesh=mesh,
                material_id=material.identity, radius_km=material.background.radius_km,
                compression_projection=compression_projection, solid_projection=solid_projection,
                split_shell_mesh=split_shell_mesh, zone_cells=[len(a)-1 for a in p["pieces"]],
                null_band_lambda=1e-7, discarded_near_zero=p["nullity"])


def _axial(problem, *, seed_omega_R_over_c, real_only=False, max_calls=32):
    seed = _seed(seed_omega_R_over_c, "omega R/c")
    _integer(max_calls, 8, 64, "max_calls")
    _require(type(real_only) is bool and (not real_only or seed.imag == 0),
             "real projection needs a real seed")
    _require(problem.s > 0, "zero shear requires the fluid operator")
    z = problem.locate(seed, real_only=real_only, max_calls=max_calls)
    diagnostics = dict(trial_omega_R_over_c=[z["w"].real, z["w"].imag],
                       svd_relative=z["svd_relative"], offgrid=max(z["offgrid_relative"]),
                       traction=z["surface_traction_relative"],
                       metric_gap=max(z["joins"]["core_metric"], z["joins"]["outer_metric"]),
                       evaluations=len(z["trace"]))
    status = z["root_status"]
    if abs(z["w"]-seed) > .08*abs(seed)*(1.+1e-10):
        status = "NUMERICALLY_UNRESOLVED"
    return _local(status, z["w"].real*C_KM/problem.R, diagnostics,
                  scope=z["scope"], material_id=problem.m.identity, ell=problem.ell,
                  radius_km=problem.R, radial_points=problem.N, mesh=problem.mesh,
                  exterior_points=problem.exterior_points, exterior_method=problem.exterior_method,
                  ray=problem.ray, rtol=problem.rtol,
                  seed_omega_R_over_c=[seed.real,seed.imag], real_only=real_only, max_calls=max_calls)


def _coupled(problem, *, seed_GM_omega_over_c3):
    seed = _seed(seed_GM_omega_over_c3, "GM omega/c^3")
    _require(not problem.locked, "locked reference does not evolve relative motion")
    _require(len(problem.grids[0]) <= 1025, "coupled shooting budget exceeded")
    z = problem.mode(seed)
    ok = (z["root_success"] and z["matrix_residual"] < 1e-8 and z["relative_flux_defect"] < 1e-7
          and z["k"][0] > 0 and abs(complex(*z["k"])-seed) <= .025)
    star = problem.star
    return _local("LOCAL_COMPLEX_CANDIDATE" if ok else "NUMERICALLY_UNRESOLVED",
                  z["k"][0]*C_KM/(star.radius_km*star.compactness), z,
                  scope="outgoing quadrupolar KR n=1, impermeable core edge",
                  ell=2, background_id=star.identity, material=asdict(problem.material),
                  radius_km=star.radius_km, compactness=star.compactness,
                  seed_GM_omega_over_c3=[seed.real, seed.imag], steps=len(problem.grids[0])-1)


_ROUTES = {
    "r_branch": (RotatingModeProblem, _rotation),
    "inertial": (RotatingModeProblem, _rotation),
    "torsional": (ElasticMaterial, _torsional),
    "elastic_polar": (ElasticMaterial, _polar),
    "elastic_axial": (ElasticAxialProblem, _axial),
    "counterflow": (CounterflowProfile, _counterflow),
    "superfluid_polar": (CoupledCore, _coupled),
}


def solve_material_spectrum(problem, *, sector, **controls):
    """Run one bounded material-specific solver and return JSON-safe diagnostics.

    Sector names choose operators, not mode labels. The r-branch request uses
    the same local inertial pencil and requires independent branch tracking.
    See docs/production/MATERIAL_SPECTRUM.md for units and controls.
    """
    _require(type(sector) is str and sector in _ROUTES, "unsupported material sector")
    expected, solve = _ROUTES[sector]
    _require(isinstance(problem, expected), f"{sector} requires {expected.__name__}")
    try:
        signature(solve).bind(problem, **controls)
    except TypeError as exc:
        raise MaterialSpectrumError(str(exc)) from exc
    data = dict(schema="ns_cowling.material_spectrum.v1", sector=sector,
                global_completeness=False, identity_certified=False,
                damping_certified=False, **solve(problem, **controls))
    def scalar(value):
        if isinstance(value, np.generic):
            return value.item()
        raise TypeError("unsupported result type")
    try:
        return json.loads(json.dumps(data, allow_nan=False, default=scalar))
    except (ValueError, TypeError) as exc:
        raise MaterialSpectrumError("nonfinite or invalid numerical output") from exc
