"""Finite-window nonradial Cowling survey on an existing spherical background.

No frequency seeds or predetermined output slots. Angular frequency is
2*pi*f and all scan inputs and reported frequencies are cyclic Hz.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from compose_cowling._run_worker import physical_profile, plain
from compose_eos.artifact import build_key, digest, sha256
from compose_eos.mode_identity import kinetic_pair, phase_signature
from compose_eos.native_source_state import NativeSourceEOS
from compose_eos.root_conditioning import search_sharp_window, search_smooth_window
from compose_eos.stellar_cowling import CowlingSettings
from compose_eos.stellar_cowling_native import NativeCowlingDVODE, _native_library
from compose_eos.stellar_sharp_native import NativeSharpCowlingDVODE


def _require(valid, reason):
    if not valid:
        raise ValueError(reason)


def _norm_check(p, ell):
    # Independent trapezoid on each side. Never integrate across the jump.
    norm = kinetic_pair(p, ell=ell)["K_a_geom_km3"]
    g = p.weight * ((p.W/p.r)**2 + ell*(ell+1)*p.V**2)
    active = p.phase[1:] == p.phase[:-1]
    expected = math.fsum((np.diff(p.r)*(g[:-1]+g[1:])*.5)[active])
    _require(norm > 0 and math.isfinite(norm) and
             math.isclose(norm, expected, rel_tol=2e-12, abs_tol=0.), "kinetic product")
    return norm


def _reconstruct(solver, bgid, ell, law, root, points, keep):
    sharp = law is not None
    kwargs = (dict(conversion=law, root_backend="fortran_source_exact") if sharp
              else dict(root_backend="fortran"))
    mode = solver.solve_mode(root["bracket_hz"], profile_points=points, **kwargs)
    _require(abs(mode["frequency_hz"]-root["frequency_hz"]) <= .005, "profile root mismatch")
    residuals = [abs(mode["matching_residual"]), mode["relative_join_mismatch"],
                 mode["surface_BC_relative"]]
    _require(all(0 <= x <= 1e-5 for x in residuals), "boundary or matching residual")
    if sharp:
        jumps = mode["interface_junctions"]
        _require(mode["source_callback_rhs_calls"] == 0 and len(jumps) == 1, "interface backend")
        _require(all(0 <= jumps[0][k] <= 1e-9 for k in
                     ("traction_relative_residual","kinematic_relative_residual")), "junction")
    bg = solver.background
    p = physical_profile(bg, mode["profile"], bgid, not isinstance(bg.eos, NativeSourceEOS))
    sig = phase_signature(p)
    key = "_nodes_per_phase" if sharp else "_nodes"
    _require(all(sig[c+"_total"] == mode[c+key] for c in ("W","V")), "node counters disagree")
    out = dict(points=points, signature=sig, kinetic_geom_km3=_norm_check(p, ell),
               matching=residuals[0], join=residuals[1], surface=residuals[2],
               junctions=mode.get("interface_junctions", []))
    if keep:
        out["profile"] = mode["profile"]
    return out


def _level(bg, ell, law, window, step, level, budget):
    # The two solves use the same physical background; TOV error is separate.
    n, tol = ((4097, 1e-10), (8193, 1e-11))[level]
    settings = CowlingSettings(ell=ell, surface_h=bg.surface_h, rtol=tol, atol=tol*.001,
                               max_step_h=.001, root_xtol_hz=1e-8)
    scan = dict(frequency_unit="Hz", initial_step_hz=step, refinement_levels=level,
                max_points=budget)
    if law is None:
        solver = NativeCowlingDVODE(bg, settings, samples=n)
        coverage = search_smooth_window(solver, window, **scan)
    else:
        solver = NativeSharpCowlingDVODE(bg, settings, samples=n,
                    coefficient_backend="native_source_cs2", source_restart_relative_jump=.01)
        coverage = search_sharp_window(solver, window, conversion=law, **scan)
    report = {k:coverage[k] for k in ("window_hz","levels","budget_exhausted","unique_scan_points",
              "determinant_shots","same_sign_valleys","exact_zero_candidates","root_assessment_status",
              "unresolved_candidate_count","completeness")}
    report.update(geometry_samples=n, rtol=tol, atol=tol*.001, root_xtol_hz=1e-8,
                  samples_sha256=digest(plain(coverage["samples"])),
                  failed_samples=[x for x in coverage["samples"] if x["status"] != 0],
                  trials=[{k:q.get(k) for k in ("bracket_hz","status","trial_frequency_hz","reason",
                          "frequency_hz","uncertainty_hz")} for q in coverage["candidates"]])
    return solver, report


def _match_levels(scans):
    # Count drift, a failed neighborhood or two coarse roots near one fine
    # root make branch matching ambiguous. Sorting alone cannot certify a pair.
    if any(q["root_assessment_status"] != "FINITE_CANDIDATES_ASSESSED" for q in scans):
        return "unresolved sample, root, budget or determinant valley"
    coarse, fine = [v["trials"] for v in scans]
    if len(coarse) != len(fine):
        return "root count changed under grid refinement"
    used = set()
    for candidate in fine:
        f = candidate["frequency_hz"]
        near = [i for i, old in enumerate(coarse)
                if abs(old["frequency_hz"]-f) <= max(.1, 1e-4*f)]
        if len(near) != 1 or near[0] in used:
            return "frequency refinement mismatch or competing candidate"
        used.add(near[0])
    return None


def _identify(rows, sharp, reason):
    # Only a regular one-fluid barotrope gets local acoustic labels.
    # For sharp stars retain node signatures for a separate continuation.
    if reason or any("error" in r for r in rows):
        return reason or "unresolved profile"
    if sharp:
        return None
    orders = [r["signature"]["W_total"] for r in rows]
    if any(n != r["signature"]["V_total"] for n, r in zip(orders, rows)):
        return "unequal W/V order"
    if any(b != a+1 for a,b in zip(orders, orders[1:])):
        return "duplicate or missing acoustic order"
    for order, r in zip(orders, rows):
        r.update(label="f" if order == 0 else f"p{order}", order=order,
                 identity="LOCAL_BAROTROPIC_NODE_SIGNATURE")
    return None


def survey_cowling(background, window_hz, *, ell=2, m=0, step_hz=100., conversion=None,
                   max_points=2048, profile_points=180, keep_profiles=False):
    """Survey a positive frequency interval of an equilibrated spherical star.

    Use a native TOV background. A crossed Maxwell jump requires an explicit
    conversion law. Each candidate carries diagnostics. A failed or ambiguous
    search withholds all labels. Scan completeness is never certified.
    """
    _require(type(ell) is int and 2 <= ell <= 20, "integer ell in 2..20 required")
    _require(type(m) is int and abs(m) <= ell, "integer |m| <= ell required")
    _require(type(profile_points) is int and 64 <= profile_points <= 4096, "profile_points")
    _require(type(keep_profiles) is bool, "keep_profiles")
    bg = background
    _require(0 < 2*bg.mass_geom_km < bg.radius_km and 0 < bg.surface_h < bg.h_start, "background")
    jumps = len(getattr(bg, "interfaces", []))
    _require((jumps == 0 and conversion is None) or
             (jumps == 1 and conversion in ("slow","rapid")), "interface count and conversion law")
    meta = dict(surface_h=bg.surface_h, h_start=bg.h_start, radius_km=bg.radius_km,
                mass_geom_km=bg.mass_geom_km, interfaces=jumps)
    bgid = digest(plain(meta))
    scans = []
    for i in (0,1):
        solver, scan = _level(bg, ell, conversion, window_hz, step_hz, i, max_points)
        scans.append(scan)
    reason = _match_levels(scans)
    candidates = []
    for q in scans[-1]["trials"]:
        row = dict(frequency_hz=q["frequency_hz"], bracket_hz=q["bracket_hz"],
                   local_uncertainty_hz=q["uncertainty_hz"], label=None, order=None,
                   identity="UNASSIGNED", checks=[])
        try:
            _require(q["status"] == "LOCAL_ROOT_DIAGNOSTIC_ADMITTED", q["reason"])
            for factor in (1,2,4):
                result = _reconstruct(solver, bgid, ell, conversion, q, factor*profile_points,
                                      keep_profiles and factor == 4)
                row["checks"].append(result)
                _require(row.setdefault("signature", result["signature"]) == result["signature"],
                         "node signature changes with profile resolution")
            if jumps:
                row["identity"] = "REQUIRES_BRANCH_CONTINUATION"
        except (ValueError, RuntimeError, ArithmeticError) as exc:
            row["error"] = str(exc)
            row["frequency_hz"] = None
        candidates.append(row)
    reason = _identify(candidates, jumps, reason)
    lib = Path(_native_library()._name)
    return plain(dict(schema="ns_cowling.finite_window.v1", ell=ell, m=m,
                      azimuthal_degeneracy=2*ell+1, background=meta, conversion=conversion,
                      status="UNRESOLVED" if reason else "FINITE_WINDOW_EVALUATED",
                      reason=reason, completeness="NOT_CERTIFIED", frequency_unit="Hz",
                      initial_step_hz=step_hz, max_points_per_scan=max_points,
                      native=build_key(lib), native_sha256=sha256(lib), seed=None,
                      scans=scans, modes=candidates))
