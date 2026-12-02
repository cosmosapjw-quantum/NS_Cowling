"""Replay this fixed G19 dipole matrix with the installed package.

python probe.py /absolute/path/to/writable-run-directory
"""
from dataclasses import asdict
from pathlib import Path
import copy
import hashlib
import json
import math
import sys

import numpy as np
import compose_modes.api as api
from compose_modes.contracts import REQUEST_SCHEMA
from compose_modes.dipole import DipoleProblem, NativeDipoleKernel
from compose_modes.error_budget import ErrorBudget, ErrorComponent, PhysicalDomain, evaluate_budget
from compose_modes.operators import C_KM
from compose_modes.provenance import ensure_build
from compose_modes.run import inspect_run, run_request

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
OUT = Path(sys.argv[1]).resolve()
OUT.mkdir(parents=True, exist_ok=True)
matrix = json.loads((ROOT / "specs/full_gr/spherical_release_matrix.json").read_text())
fixture = next(item for item in matrix["diagnostics"] if item["id"] == "dipole_COM")
ref = fixture["reference"]
source = ROOT / ref["source"]["path"]
assert hashlib.sha256(source.read_bytes()).hexdigest() == ref["source"]["sha256"]
previous = json.loads((ROOT/"artifacts/full_gr/G19/finite_audit.json").read_text())
old_model = next(d for d in previous["diagnostics"] if d["id"]=="dipole_COM")["data"]["background"]["model"]
assert old_model["identity"] == ref["background"]["eos_identity"]
req = fixture["request"]
lo, hi = req["bracket_khz"]
base = dict(case_id="g19_com", operation="spectrum", background=req["background"], perturbation=req["perturbation"],
            spectral_domain=dict(kind="dipole_bracket", lower=lo, upper=hi, unit="kHz"),
            accuracy=dict(backend="fortran_native", precision_digits=16, operator_budget=15000,
                          frequency_budget=24, timeout_seconds=120, rtol=1e-8, mesh=24, center=.002, surface=1e-5))
# The admission target and reference are taken unchanged from the locked G19 case.
variants = {
    "base": ({}, {}),
    "background": (dict(rtol=2e-11, max_step_h=.005), {}),
    "center": ({}, dict(center=.001)),
    "surface": ({}, dict(surface=.5e-5)),
    "interior": ({}, dict(rtol=3e-9)),
    "joint": (dict(rtol=2e-11, max_step_h=.005), dict(center=.001, surface=.5e-5, rtol=3e-9)),
    "match": ({}, dict(match=.6)),
    "python": ({}, dict(backend="python_reference")),
}
build = ensure_build(OUT / "native")
rows = {}
for name, (b, a) in variants.items():
    c = copy.deepcopy(base)
    c["background"].update(b)
    c["accuracy"].update(a)
    native = None if name == "python" else build
    result = api.execute_case(c, native)
    assert result.execution["status"] == "COMPLETED", (name, result.execution)
    mode, = result.modes
    omega = mode["omega"]["real"]
    assert mode["rate_status"] == "ABSENT_BY_MODEL" and mode["evidence"]["match_residual"] < 1e-6
    star = api.prepare(c["background"], c["accuracy"], native)
    # BackgroundEOS.identity includes sha(background.py), changed by the preceding
    # endpoint-rounding fix. Compare every physical input field including material
    # bytes and completion. Preserve the two distinct implementation identifiers.
    model = api.plain(star.eos.manifest())
    assert {k:v for k,v in model.items() if k!="identity"} == {k:v for k,v in old_model.items() if k!="identity"}
    assert star.central_h == ref["background"]["central_h"]
    geom = max(abs(star.radius_km/ref["background"]["radius_km"]-1),
               abs(star.mass_geom_km/ref["background"]["mass_geom_km"]-1))
    assert geom < 1e-6
    problem = DipoleProblem(star, "equilibrated", native=NativeDipoleKernel(build["path"]) if native else None)
    controls = dict(center_fraction=c["accuracy"]["center"],surface_fraction=c["accuracy"]["surface"],
                    rtol=c["accuracy"]["rtol"], match_fraction=c["accuracy"].get("match",.45))
    h = .01  # rad/s, strictly inside the public bracket at the measured root
    assert 2*math.pi*1000*lo < omega-h < omega+h < 2*math.pi*1000*hi
    vals = [problem.determinant((omega+d)/C_KM, **controls, max_evaluations=20000) for d in (-h, -h/2, 0, h/2, h)]
    slope = (vals[-1]-vals[0])/(2*h)
    half = (vals[3]-vals[1])/h
    rel = abs(half/slope-1)
    correction = abs(vals[2]/slope)
    assert vals[0]*vals[-1] < 0 and vals[1]*vals[3] < 0 and rel < .02 and correction < h/100
    rows[name] = dict(request=c, execution=result.execution, omega=omega, reference_error=abs(omega-ref["real"]),
                      geom_relative=geom, current_model=model, determinant_stencil=vals, stencil_h_rad_s=h,
                      derivative_per_rad_s=slope, half_derivative_disagreement=rel,
                      correction_rad_s=correction, roundoff_screen_rad_s=64*np.finfo(float).eps/abs(slope),
                      diagnostic_rhs=problem.evaluations, diagnostic_background_rhs=star.nfev,
                      public_root_residual=mode["evidence"]["match_residual"],
                      public_frequency_evaluations=mode["evidence"]["frequency_evaluations"])
    print(name,omega,rows[name]["reference_error"],flush=True)

om = rows["base"]["omega"]
shifts = {k: v["omega"]-om for k,v in rows.items()}
factors = ("background","center","surface","interior")
def measured(name, value, method, state="MEASURED"):
    return ErrorComponent(name, float(abs(value)), 0., state, method, "results.json / rows")
def na(name, why):
    return ErrorComponent(name, None, None, "NOT_APPLICABLE", why, "fixed analytic smooth isolated COM model")
components = {name: measured(name, shifts[name], "paired single control recomputation") for name in factors}
components.update({
    "eos_representation": na("eos_representation", "closed analytic EOS evaluated pointwise"),
    "exterior": na("exterior", "isolated COM fixes vacuum dipole to zero; no outgoing integration"),
    "interface": na("interface", "no material discontinuity"),
    "interaction": measured("interaction",shifts["joint"]-sum(shifts[k] for k in factors),
                             "joint shift minus signed first-order effects"),
    "search": measured("search",max(abs(shifts["match"]), max(v["correction_rad_s"] for v in rows.values())),
                       "max of match-plane displacement and residual over local slope", "ESTIMATED"),
    "roundoff": measured("roundoff",max(abs(shifts["python"]),max(v["roundoff_screen_rad_s"] for v in rows.values())),
                         "binary64 backend difference and 64 epsilon over normalized determinant slope heuristic","ESTIMATED"),
})
domain = PhysicalDomain(ref["model"],"equilibrated","dipole",1,"COM_fixed","real","rad/s",-1,
                        "G19_internal_1.7451_1.7454_kHz","normalized nonzero gauge quotient")
budget = ErrorBudget(om,0.,components,dict(status="SIMPLE_LOCAL",scope="two real stencils; uncounted"),
                     domain, model_scope=dict(radiation="ABSENT_BY_MODEL"))
# evaluate_budget requires positive targets on both coordinates. Only its real-frequency
# decision applies; the exact zero radiation statement is checked separately from G06.
decision = evaluate_budget(budget,target_real=ref["real_target"],target_imag=np.finfo(float).tiny)
assert decision.frequency_status == "RESOLVED_EMPIRICALLY" and not decision.unknown_real
assert rows["base"]["reference_error"] <= ref["real_target"]
assert ref["imag_target"] == 0.
batch = run_request(dict(schema=REQUEST_SCHEMA, cases=[base]), OUT/"public_run")
assert batch["exit_code"] == 0 and inspect_run(OUT/"public_run") == batch
observed = batch["results"][0]["result"]
assert observed["execution"]["status"] == "COMPLETED" and observed["modes"][0]["omega"]["real"] == om
summary = dict(schema="ns_cowling.full_gr.g19.dipole_followup.v1", reference=ref,
               source=observed["provenance"]["source"]["code_sha256"], environment=api.environment_identity(),
               kernel_sha256=build["sha256"], rows=rows, request=base, components={k:asdict(v) for k,v in components.items()},
               empirical_real_sum_rad_s=decision.total_real, five_indicator_interval_rad_s=decision.real_interval,
               real_decision=decision.frequency_status, public_rate=observed["modes"][0]["rate_status"],
               public_run=observed["execution"], public_mode=observed["modes"][0],
               limitations="same analytic model and local real bracket; binary64 heuristic; independent GL6 shares equations")
(OUT/"results.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("real_indicator", decision.total_real, "target", ref["real_target"], "installed",api.__file__)
