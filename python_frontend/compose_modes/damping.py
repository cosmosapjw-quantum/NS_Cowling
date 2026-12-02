"""Fresh empirical rate estimates for a single counted smooth polar pole."""
from dataclasses import replace
import math
import time

import numpy as np

from .api import complex_of, matcher, plain, prepare, solve_spectrum
from .contracts import derived
from .contours import SpectralWindow
from .error_budget import simple_root_diagnostic
from .operators import C_KM


def solve_damped_spectrum(background, perturbation, spectral_domain, accuracy, *,
                          relative_target=1e-3, refinement_budget=180000):
    """Count a disk, then re-solve its pole with independent numerical controls.

    Scope: smooth n=1 KR, equilibrated polar LD, compactified outgoing
    baseline, Python reference backend. The ordinary solve uses accuracy's
    budget; refinement_budget separately caps the post-count work. The
    indicator is a finite variation experiment, not a statistical interval.
    """
    if (not math.isfinite(relative_target) or not 0 < relative_target < 1
            or type(refinement_budget) is not int or not 1 <= refinement_budget <= 200000):
        raise ValueError("positive relative target and bounded refinement budget required")
    if not (background.get("kind") == "kr_polytrope" and background.get("index") == 1
            and perturbation.get("sector") == "polar" and perturbation.get("closure") == "equilibrated"
            and spectral_domain.get("kind") == "complex_disk" and accuracy.get("backend") == "python_reference"
            and accuracy.get("chart", "LD") == "LD"
            and accuracy.get("method", "compactified_collocation") == "compactified_collocation"):
        raise ValueError("requires smooth n=1 KR polar LD disk with collocation reference backend")
    result = solve_spectrum(background, perturbation, spectral_domain, accuracy)
    if (len(result.modes) != 1 or result.modes[0]["root_status"] != "COUNT_MATCHED_NUMERICALLY"
            or result.modes[0]["multiplicity"] != 1):
        return result
    mode = result.modes[0]
    window = SpectralWindow(complex_of(spectral_domain["center"], "Momega"),
                            spectral_domain["radius"], perturbation["ell"], "polar", spectral_domain["sheet"])
    omega = complex_of(mode["omega"], "rad/s")
    seed = omega * result.provenance["background"]["mass_geom_km"] / C_KM
    remaining_radius = window.radius - abs(seed - window.center)
    h = min(1e-6, remaining_radius / 16)
    if h <= 64*np.finfo(float).eps*max(1., abs(seed)):
        return result
    used = 0
    rows = {}
    operators = []
    deadline = time.monotonic() + accuracy["timeout_seconds"]

    def left():
        available = refinement_budget-used-sum(op._used() for op in operators)
        if available <= 0 or time.monotonic() >= deadline:
            raise ArithmeticError("refinement work/time limit")
        return available

    def background_at(options):
        nonlocal used
        star = prepare(options, dict(accuracy, operator_budget=left()), None)
        used += star.nfev
        return star

    def evaluate(name, star, patch):
        op = matcher(star, perturbation, dict(accuracy, **patch), window, None, left())
        operators.append(op)
        z = seed
        slope = (op.determinant(z+h)-op.determinant(z-h))/(2*h)
        if slope == 0:
            raise ArithmeticError("vanishing determinant slope")
        for _ in range(4):
            left()
            dz = op.determinant(z)/slope
            if abs(dz) < 1e-12:
                break
            z -= dz
            if abs(z-seed) >= remaining_radius/2:
                raise ArithmeticError("pole left local trust region")
        residual = op.residual(z)
        correction = abs(op.determinant(z)/slope)
        if (not np.isfinite(correction) or correction > 1e-10
                or residual["svd_relative"] >= 1e-7 or residual["outgoing_mismatch"] >= 2e-6):
            raise ArithmeticError("unresolved local pole")
        rows[name] = dict(omega=z*op.scale, correction=correction*op.scale, patch=patch,
                          background=star.identity)
        if name == "base":
            cond = simple_root_diagnostic(op.matching_matrix,z,h,separation_radius=remaining_radius,
                                          column_scale=np.linalg.norm(op.matching_matrix(z),axis=0))
            if cond["status"] != "SIMPLE_LOCAL":
                raise ArithmeticError("unresolved simple-pole sensitivity")
            return cond["roundoff_floor"]*op.scale

    diagnostic = dict(relative_target=relative_target, refinement_budget=refinement_budget,
                      scope="single counted smooth polar disk; component sums in rad/s")
    output = mode
    try:
        star = background_at(background)
        finer = background_at(dict(background, rtol=.2*background.get("rtol",1e-10),
                                    max_step_h=.5*background.get("max_step_h",.003)))
        match = accuracy.get("match", .45)
        factors = dict(background={}, center=dict(center=.5*accuracy.get("center",.0015)),
                       surface=dict(surface=.5*accuracy.get("surface",1e-4)),
                       interior=dict(rtol=.25*accuracy["rtol"], step=.5*accuracy.get("step",.05),
                                     mesh=min(1024,2*accuracy["mesh"])),
                       grid=dict(collocation_points=accuracy.get("collocation_points",64)+32),
                       match=dict(match=match+(.05 if match<.45 else -.05)))
        floor = evaluate("base",star,{})
        for name, patch in factors.items():
            evaluate(name, finer if name=="background" else star, patch)
        evaluate("ray",star,dict(method="complex_contour"))
        evaluate("joint",finer,{k:v for p in factors.values() for k,v in p.items()})
        diffs = {k:r["omega"]-rows["base"]["omega"] for k,r in rows.items()}
        interaction = diffs["joint"]-sum(diffs[k] for k in factors)
        common = max(r["correction"] for r in rows.values()) + floor
        totals = {}
        for component in ("real","imag"):
            shift = lambda key: abs(getattr(diffs[key],component))
            totals[component] = (sum(shift(k) for k in ("background","center","surface","interior","match"))
                + max(shift("ray"),shift("grid")) + abs(getattr(interaction,component)) + common
                + abs(getattr(rows["base"]["omega"]-omega,component)))
        err = totals["imag"]
        diagnostic.update(components=totals,interaction=interaction,roundoff=floor,
                          scope_exclusions=["EOS discretization (analytic EOS)", "interfaces (smooth star)"])
        if omega.imag < -5*err and 0 < err <= relative_target*abs(omega.imag):
            rate = "DAMPING_RESOLVED_EMPIRICAL"
            output = dict(mode,rate_status=rate,imag_error_rad_s=err,
                          observables=derived(mode["omega"],rate,err),
                          accuracy_status="RESOLVED_EMPIRICALLY" if totals["real"]<=relative_target*abs(omega.real)
                                          else "TARGET_MISSED")
            diagnostic["amplitude_time_interval_s"] = [1/(abs(omega.imag)+5*err),1/(abs(omega.imag)-5*err)]
        else:
            diagnostic["reason"] = "imaginary budget or sign screen missed"
    except (ArithmeticError, ValueError, np.linalg.LinAlgError) as exc:
        diagnostic["reason"] = str(exc)
    work = used+sum(op._used() for op in operators)
    diagnostic.update(variants=rows,evaluations=work)
    return replace(result,modes=[plain(output)],provenance=dict(result.provenance,rate_refinement=plain(diagnostic)),
                   execution=dict(result.execution,evaluations=result.execution["evaluations"]+work))
