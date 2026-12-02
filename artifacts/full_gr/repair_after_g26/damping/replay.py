"""Run from outside the checkout with the research wheel installed."""
import json
import sys
from pathlib import Path

from compose_modes import solve_damped_spectrum
from compose_modes.operators import C_KM

src, out = map(Path,sys.argv[1:])
anchor = json.loads(src.read_text())
# Same physical request and disk. Use an economical primary mesh, and
# cap the refinement separately to keep the combined reservation at 200000.
request = anchor["input"]
request["accuracy"].update(mesh=24, rtol=8e-8, step=.10, collocation_points=40, operator_budget=110000)
result = solve_damped_spectrum(**request, refinement_budget=90000).as_dict()
r = result["modes"][0]
ref = complex(*anchor["reference"]["k"]) * C_KM / result["provenance"]["background"]["mass_geom_km"]
obs = complex(r["omega"]["real"], r["omega"]["imag"])
delta = obs-ref
out.write_text(json.dumps(dict(request=request,result=result,GL6_difference_rad_s=[delta.real,delta.imag]),indent=2)+"\n")
print(r["observables"],result["execution"],result["provenance"]["rate_refinement"].get("reason"),flush=True)
assert r["rate_status"]=="DAMPING_RESOLVED_EMPIRICAL" and abs(delta.imag) < r["imag_error_rad_s"]
