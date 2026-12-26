"""A finite-disk, two-exterior check for a single radiating spherical pole."""
from __future__ import annotations

from copy import deepcopy
import math
import time

import numpy as np

from .api import complex_of, matcher, prepare, solve_spectrum
from .contours import SpectralWindow, nodes, root_count
from .error_budget import simple_root_diagnostic
from .operators import C_KM


def _require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def _moment(matrix, window, count):
    """Recover k from the rank-one residue of the scaled inverse pencil."""
    z = nodes(window, count)
    frames = np.asarray([matrix(q) for q in z])
    # One constant frame on the whole contour preserves the pole structure.
    scales = np.max(np.linalg.norm(frames, axis=1), axis=0)
    _require(np.all(scales > 0) and np.isfinite(scales).all(), "invalid matching frame")
    inverse = np.linalg.inv(frames/scales)
    weights = ((z-window.center)/window.radius)[:,None,None]
    residue = np.mean(inverse*weights, axis=0)
    moment = np.mean(inverse*weights**2, axis=0)
    u,s,vh = np.linalg.svd(residue)
    floor = np.max(np.linalg.norm(inverse,axis=(1,2)))*np.finfo(float).eps
    _require(s[0] > 1000*floor and s[1] <= 1e-4*s[0], "unresolved residue rank")
    alpha = np.vdot(u[:,0],moment@vh[0].conj())/s[0]
    defect = np.linalg.norm(moment-alpha*residue)/s[0]
    _require(defect <= 1e-4 and abs(alpha)<1, "unresolved first contour moment")
    return complex(window.center+alpha*window.radius), float(s[1]/s[0]), float(defect)


def _independent(b,p,a,window):
    deadline = time.monotonic()+a["timeout_seconds"]
    star = prepare(b,a,None)
    cap = a["operator_budget"]-star.nfev
    _require(cap>0, "background budget exhausted")
    op = matcher(star,p,a,window,None,cap)
    n = a.get("count_n",4)

    def guard():
        _require(time.monotonic()<deadline, "time limit")
        _require(op._used()<=cap, "operator budget")
        _require(op.frequency_calls<=a["frequency_budget"], "frequency budget")

    def matrix(k):
        guard()
        _require(k in op.cache or op.frequency_calls < a["frequency_budget"], "frequency budget")
        return op.matching_matrix(k)

    report = root_count(lambda k: np.linalg.det(matrix(k)),window,n=n,budget=a["frequency_budget"])
    _require(report["status"]=="COUNT_STABLE_NUMERICALLY" and report["zero_count"]==1,
             report.get("reason") or "independent contour count differs")
    raw = [_moment(matrix,window,i*n) for i in (2,4)]
    k = raw[-1][0]
    margin = window.radius-abs(k-window.center)
    spread = abs(k-raw[0][0])
    _require(margin>0 and spread<min(.01*margin,1e-4*window.radius), "unstable pole moments")
    step = min(1e-6,margin/16)
    _require(step>64*np.finfo(float).eps*max(1.,abs(k)), "no derivative stencil")
    diag = simple_root_diagnostic(matrix,k,step,separation_radius=margin,
                                  column_scale=np.linalg.norm(matrix(k),axis=0))
    _require(diag["status"]=="SIMPLE_LOCAL", "projected derivative unresolved")
    shift = abs(diag["correction"])
    residual = op.residual(k)
    _require(shift<min(1e-9,margin/100) and residual["svd_relative"]<1e-7 and
             residual["outgoing_mismatch"]<2e-6, "inverse-moment residual unresolved")
    guard()
    return dict(method=op.method, k_real=k.real,k_imag=k.imag,
                scale_rad_s=op.scale, margin=margin, shift=shift, spread=spread,
                floor=float(diag["roundoff_floor"]), count=report["zero_count"],
                moment_sizes=[2*n,4*n], residue_rank_ratio=[row[1] for row in raw],
                moment_defect=[row[2] for row in raw], slope_disagreement=float(
                    diag["derivative_relative_disagreement"]),
                svd_relative=float(residual["svd_relative"]),
                outgoing_mismatch=float(residual["outgoing_mismatch"]),
                frequencies=op.frequency_calls, operators=op._used()+star.nfev,
                background=star.identity, background_options=b, accuracy=a)


def _assess(base,scale,window,rows,target):
    _require([q["method"] for q in rows]==["complex_contour","compactified_collocation"]
             and all(q["count"]==1 for q in rows),"two exterior counts required")
    margin = window.radius-abs(base/scale-window.center)
    _require(margin>0, "baseline outside disk")
    error = np.zeros(2)
    for row in rows:
        _require(row["scale_rad_s"]>0 and all(row[q]>=0 for q in ("spread","floor","shift")),
                 "invalid sensitivity data")
        k = complex(row["k_real"],row["k_imag"])
        _require(abs(k-base/scale)<.1*margin,"pole moved outside local trust region")
        diff = k*row["scale_rad_s"]-base
        noise = sum(row[q] for q in ("spread","shift","floor"))*row["scale_rad_s"]
        error += np.abs([diff.real,diff.imag])+noise
    _require(np.all(np.isfinite(error)) and np.all(error>0),"nonfinite or zero sensitivity")
    real,imag = map(float,error)
    _require(5*imag < -base.imag and imag <= target*abs(base.imag) and
             real <= target*abs(base.real),"rate sign or relative target unresolved")
    return dict(frequency_hz=base.real/math.tau,omega_real_rad_s=base.real,
                omega_imag_rad_s=base.imag,sensitivity_rad_s=dict(real=real,imag=imag),
                amplitude_time_s=-1/base.imag,
                amplitude_time_range_s=[1/(-base.imag+5*imag),1/(-base.imag-5*imag)])


def check_radiative_pole(background, perturbation, spectral_domain, accuracy, *,
                         relative_target=1e-3):
    """Cross-check one counted pole without assigning a family or overtone.

    Three independent calls each use the supplied numerical budgets. The
    last two recover the pole from inverse contour moments without seeds.
    The reported spread is a finite sensitivity indicator only.
    """
    if (type(relative_target) not in (int,float) or not 0<relative_target<1
            or background.get("kind")!="kr_polytrope" or background.get("index")!=1
            or perturbation.get("sector") not in ("axial","polar")
            or perturbation.get("closure")!="equilibrated"
            or spectral_domain.get("kind")!="complex_disk"
            or accuracy.get("backend")!="python_reference"
            or accuracy.get("method","compactified_collocation")!="compactified_collocation"
            or accuracy.get("chart","LD")!="LD"):
        raise ValueError("require a smooth n=1 KR axial or polar LD disk, collocation and positive target")
    request = deepcopy(dict(background=background,perturbation=perturbation,
                            spectral_domain=spectral_domain,accuracy=accuracy))
    background,perturbation,spectral_domain,accuracy = request.values()
    start = time.monotonic()
    result = solve_spectrum(**request)
    rows = []
    output = dict(schema="ns_cowling.radiative_check.v1",status="UNRESOLVED",estimate=None,
                  relative_target=relative_target,reason=None,checks=rows,
                  baseline_execution=result.execution,request_sha256=result.provenance["request_sha256"],
                  request=request,random_seed=None,global_completeness=False,family=None,overtone=None)
    output["environment"] = result.provenance.get("environment",{})
    try:
        _require(time.monotonic()-start < accuracy["timeout_seconds"], "baseline time limit")
        _require(result.execution["status"]=="COMPLETED" and len(result.regions)==1
                 and result.regions[0]["count"]==1 and len(result.modes)==1
                 and result.modes[0]["root_status"]=="COUNT_MATCHED_NUMERICALLY"
                 and result.modes[0]["multiplicity"]==1, "baseline requires one counted simple pole")
        base = complex_of(result.modes[0]["omega"],"rad/s")
        scale = C_KM/result.provenance["background"]["mass_geom_km"]
        w = SpectralWindow(complex_of(spectral_domain["center"],"Momega"),
                           spectral_domain["radius"],perturbation["ell"],
                           perturbation["sector"],spectral_domain["sheet"])
        fine = dict(background,rtol=.2*background.get("rtol",1e-10),
                    max_step_h=.5*background.get("max_step_h",.003))
        a = accuracy
        fine_a = dict(a,rtol=.25*a["rtol"],mesh=2*a["mesh"],step=.5*a.get("step",.05),
                      center=.5*a.get("center",.0015),surface=.5*a.get("surface",1e-4),
                      match=.4 if a.get("match",.45)>=.45 else .5,
                      collocation_points=a.get("collocation_points",64)+32)
        _require(fine["rtol"]>=5e-14 and fine["max_step_h"]>=1e-5 and
                 fine_a["mesh"]<=512 and fine_a["collocation_points"]<=256 and
                 fine_a["rtol"]>=1e-12 and fine_a["center"]>=1e-5 and
                 fine_a["surface"]>=1e-7 and fine_a["step"]>=.001,
                 "refinement exceeds supported controls")
        rows.append(_independent(background,perturbation,dict(a,method="complex_contour"),w))
        rows.append(_independent(fine,perturbation,fine_a,w))
        output["estimate"] = _assess(base,scale,w,rows,relative_target)
        output["status"] = "LOCAL_SENSITIVITY_PASSED"
    except (ValueError,ArithmeticError,RuntimeError,np.linalg.LinAlgError) as exc:
        output["reason"] = str(exc)
    return output
