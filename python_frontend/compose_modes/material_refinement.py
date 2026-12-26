"""Three-resolution sensitivity checks for the seven material spectrum routes.

Only the signed real part of omega is compared. A sampled drift is neither a
continuum bound nor a branch or damping identification.
"""
from __future__ import annotations

import math

from .elastic import ElasticAxialProblem
from .material_spectrum import (MaterialSpectrumError, _ROUTES, _integer, _real,
                                _require, solve_material_spectrum)
from .rotating_modes import RotatingModeProblem
from .superfluid_coupled import CoupledCore


_ROTATING = {"inertial", "r_branch"}
_RITZ = {"torsional", "counterflow", "elastic_polar"}
_LIMITS = {"inertial": (3, 18), "r_branch": (3, 18), "torsional": (8, 256),
           "elastic_polar": (20, 256), "elastic_axial": (16, 128),
           "counterflow": (8, 512), "superfluid_polar": (48, 1024)}


def _level(problem, sector, n, i, controls):
    if sector in _ROTATING:
        p = RotatingModeProblem(problem.background, problem.m, problem.parity_family,
                                problem.l_truncation + 2*i, problem.rotation_order)
        return solve_material_spectrum(p, sector=sector, degree=n, **controls)
    if sector == "elastic_axial":
        p = ElasticAxialProblem(problem.m, problem.ell, radial_points=n, mesh=n,
                                background_points=4*n+1, exterior_points=2*n, rtol=problem.rtol,
                                exterior_method=problem.exterior_method, ray=problem.ray,
                                native=problem.native, exterior_native=problem.ext.native,
                                budget=problem.budget)
        return solve_material_spectrum(p, sector=sector, **controls)
    if sector == "superfluid_polar":
        p = CoupledCore(problem.star, problem.material, steps=n)
        return solve_material_spectrum(p, sector=sector, **controls)
    return solve_material_spectrum(problem, sector=sector, mesh=n, **controls)


def _character(sector, trial, row):
    if sector == "elastic_polar":
        return row["shear_fraction"]
    if sector == "superfluid_polar":
        return trial["diagnostics"]["relative_energy"]
    if sector in _ROTATING:
        return trial["diagnostics"]["harmonic_weights"]["A"+str(abs(trial["m"]))]
    return None


def _consistent(sector, trials):
    """Require the same physical problem, controls and trial type across levels."""
    # Exclude only numerical resolution and numerical outputs.
    varying = {"candidates", "diagnostics", "zone_cells", "discarded_near_zero", "mesh", "meshes",
               "steps", "ell_max", "degree", "radial_points", "exterior_points"}
    fixed = [{k: v for k, v in t.items() if k not in varying} for t in trials]
    if any(t["sector"] != sector for t in trials) or fixed[0] != fixed[1] or fixed[1] != fixed[2]:
        return False
    for t in trials:
        # With projected fluid compression each fluid cell contributes
        # one scalar constraint, leaving one null direction per fluid cell.
        if sector == "elastic_polar" and t["compression_projection"]:
            core, shell, ocean = t["zone_cells"]
            if t["discarded_near_zero"] != core + ocean:
                return False
        prev = -math.inf
        for row in t["candidates"]:
            f = row["frequency_hz"]
            if not (_real(f) and _real(row["omega_rad_s"]) and
                    math.isclose(f*math.tau, row["omega_rad_s"], rel_tol=1e-12) and f > prev):
                return False
            if (row["status"] == "STATIC_NULL") != (f == 0):
                return False
            if sector not in _ROTATING and f < 0:
                return False
            if sector in _ROTATING:
                kappa = t["diagnostics"]["trial_kappa"]
                if not math.isclose(row["omega_rad_s"], (t["m"]-kappa)*t["spin_rad_s"],
                                    rel_tol=1e-11):
                    return False
            err = row.get("algebraic_residual")
            if err is not None and not (_real(err) and 0 <= err <= 1e-8):
                return False
            prev = f
    return True


def _compare(sector, trials, index, rtol, atol_hz):
    rows = [trial["candidates"][index] for trial in trials]
    frequencies = [r["frequency_hz"] for r in rows]
    shifts = [b-a for a, b in zip(frequencies, frequencies[1:])]
    tolerance = atol_hz + rtol*abs(frequencies[2])
    reasons = []
    # A unique reciprocal nearest neighbour is necessary. The upper guard
    # prevents a disappearing high-order mode from being matched by rank.
    for a, b in ((0, 1), (1, 0), (1, 2), (2, 1)):
        distance = abs(frequencies[b]-frequencies[a])
        if any(abs(candidate["frequency_hz"]-frequencies[a]) <= distance
               for j, candidate in enumerate(trials[b]["candidates"]) if j != index):
            reasons.append("AMBIGUOUS_NEIGHBOUR")
            break
    if len(set(r["status"] for r in rows)) != 1 or min(frequencies) < 0 <= max(frequencies):
        reasons.append("SIGN_OR_TYPE_CHANGED")
    if abs(shifts[1]) > tolerance:
        reasons.append("DRIFT_ABOVE_TARGET")
    if abs(shifts[1]) > max(abs(shifts[0]), 64*math.ulp(abs(frequencies[2]))):
        reasons.append("DRIFT_INCREASED")
    character = [_character(sector, t, r) for t, r in zip(trials, rows)]
    if character[0] is not None:
        if (not all(_real(v) and -1e-10 <= v <= 1+1e-10 for v in character) or
                max(character)-min(character) > .1):
            reasons.append("CHARACTER_CHANGED")
    if sector in _ROTATING:
        tails = [max(map(abs, t["diagnostics"]["omitted_angular_residual"].values()))
                 for t in trials]
        if not all(_real(x) and x <= .002 for x in tails) or tails[2] > max(tails[0],1e-12):
            reasons.append("ANGULAR_TAIL")
    return dict(index=index, signed_frequency_hz=frequencies, signed_shifts_hz=shifts,
                target_hz=tolerance, character=character, reasons=reasons)


def refine_material_spectrum(problem, *, sector, levels, rtol, atol_hz=0., **controls):
    """Compare three increasing discretizations at a caller-declared frequency target.

    The controls are those of solve_material_spectrum except mesh and degree,
    which levels replace. See docs/production/MATERIAL_REFINEMENT.md.
    """
    _require(type(sector) is str and sector in _LIMITS, "unsupported material sector")
    _require(isinstance(problem, _ROUTES[sector][0]), "wrong sector input")
    _require(isinstance(levels, (list,tuple)) and len(levels) == 3, "three levels required")
    for n in levels:
        _integer(n, *_LIMITS[sector], "level")
    _require(levels[0] < levels[1] < levels[2], "strictly increasing levels required")
    _require(_real(rtol) and 0 <= rtol < 1 and _real(atol_hz) and atol_hz >= 0
             and (rtol > 0 or atol_hz > 0), "positive finite frequency target required")
    _require(not {"degree", "mesh"} & controls.keys(), "levels specify mesh and degree")
    if sector in _ROTATING:
        _require(problem.l_truncation <= 6, "two further harmonic shells required")
    if sector == "superfluid_polar":
        _require(not problem.locked, "locked core has no evolving relative displacement")
    count = 1
    if sector in _RITZ:
        count = controls.get("count", 3)
        ceiling = min(64, levels[0] - (sector == "counterflow")) if sector != "elastic_polar" else 64
        _integer(count, 1, ceiling-1, "count with guard")
        controls["count"] = count + 1
    trials = []
    out = dict(schema="ns_cowling.material_refinement.v1", sector=sector,
               levels=list(levels), requested_count=count, rtol=float(rtol),
               atol_hz=float(atol_hz), status="UNRESOLVED", reason=None, trials=trials,
               checks=[], candidates=[], identity_certified=False, damping_certified=False,
               global_completeness=False, continuum_bound_hz=None)
    for i, n in enumerate(levels):
        try:
            trial = _level(problem, sector, n, i, controls)
        except MaterialSpectrumError:
            raise
        except (ArithmeticError, RuntimeError, ValueError) as exc:
            out.update(reason=f"{type(exc).__name__}: {exc}", failed_level=n)
            return out
        trials.append(trial)
        if len(trial["candidates"]) != count + (sector in _RITZ):
            out.update(reason="INCOMPLETE_LOCAL_SPECTRUM", failed_level=n)
            return out
    if not _consistent(sector, trials):
        out.update(reason="INCONSISTENT_LEVELS")
        return out
    out["checks"] = [_compare(sector, trials, j, rtol, atol_hz) for j in range(count)]
    if any(check["reasons"] for check in out["checks"]):
        out.update(reason="SENSITIVITY_CHECK_FAILED")
        return out
    out.update(status="SAMPLED_DRIFT_WITHIN_TARGET",
               candidates=trials[-1]["candidates"][:count])
    return out
