"""Replay the signed public radial interval on the G19 KR3 smooth fixture."""
import argparse
import json
import math
from pathlib import Path

from compose_modes import solve_spectrum
from compose_modes.provenance import ensure_build

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--cache", required=True, type=Path)
    args = parser.parse_args()
    case = dict(case_id="direct", operation="spectrum",
                background=dict(kind="kr_polytrope", K_km2=100., index=1., rho_c_1e15=3.),
                perturbation=dict(sector="radial", ell=0, m=0, closure="equilibrated", boundary="free_surface"),
                spectral_domain=dict(kind="radial_interval", lower=-1e9, upper=4e10, unit="rad2/s2", n_max=8),
                accuracy=dict(backend="fortran_native", precision_digits=16, operator_budget=200000,
                              frequency_budget=512, timeout_seconds=1200, rtol=2e-8, mesh=512))
    build = ensure_build(args.cache)
    result = solve_spectrum(case["background"], case["perturbation"], case["spectral_domain"],
                            case["accuracy"], build=build).as_dict()
    args.output.write_text(json.dumps(dict(case=case, result=result), indent=2, allow_nan=False) + "\n")
    print(result["execution"], flush=True)
    for row in result["modes"]:
        print(row["overtone"], row["omega"]["real"]/(2*math.pi))
if __name__ == "__main__":
    main()
