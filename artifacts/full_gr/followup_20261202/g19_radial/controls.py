"""Fixed KR3 H8 frequency audit, numerical variations in Hz, G16 factor five."""
import json
import math
import sys
from pathlib import Path
from functools import lru_cache

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq

from compose_modes.background import solve_background
from compose_modes.radial import C_KM, KRPolytrope, RadialProblem, NativeRadialKernel
from compose_modes.radial_hp import assemble_p2, p2_spectrum
from compose_modes.provenance import ensure_build

HERE = Path(__file__).parent
BASE = dict(bg_step=.003, bg_tol=1e-10, center=.001, surface=1e-5,
            rtol=2e-8, root_tol=1e-8, native=True)
SHIFTS = dict(background=dict(bg_step=.0015, bg_tol=2e-12),
              center=dict(center=.0004), surface=dict(surface=2.5e-6),
              integration=dict(rtol=4e-10), search=dict(root_tol=1e-10),
              arithmetic=dict(native=False))


@lru_cache(maxsize=8)
def background(step, tol):
    eos = KRPolytrope(100., 1.)
    return solve_background(eos, central_h=eos.central_h_from_density(3.),
                            max_step_h=step, rtol=tol)


def local_root(controls, kernel, start):
    b = background(controls["bg_step"], controls["bg_tol"])
    p = RadialProblem(b, "equilibrated", native_kernel=kernel if controls["native"] else None)
    def residual(lam):
        return p.phase(lam, center_fraction=controls["center"], surface_fraction=controls["surface"],
                       rtol=controls["rtol"], budget=150000) - 8 * math.pi
    bracket = (.98 * start, 1.02 * start)
    lam = brentq(residual, *bracket, xtol=controls["root_tol"], rtol=1e-12)
    freq = math.sqrt(lam) * C_KM / (2 * math.pi * b.radius_km)
    return dict(controls=controls, lambda8=lam, frequency_hz=freq, bracket=list(bracket),
                phase_mismatch=residual(lam), evaluations=p.evaluations,
                R_km=b.radius_km, M_km=b.mass_geom_km)


def main(cache):
    result = json.loads((HERE / "public.json").read_text())["result"]
    highest = result["modes"][-1]
    assert highest["overtone"] == 8 and highest["evidence"]["residuals"]["matrix_basis"] == "P2"
    f_public = highest["observables"]["frequency_hz"]
    start = highest["evidence"]["residuals"]["matrix_lambda"]
    kernel = NativeRadialKernel(ensure_build(cache)["path"])
    base = local_root(BASE, kernel, start)
    rows = {name: local_root(BASE | change, kernel, start) for name, change in SHIFTS.items()}
    joint = local_root(BASE | {key: value for v in SHIFTS.values() for key, value in v.items()},
                       kernel, start)
    delta = {name: row["frequency_hz"] - base["frequency_hz"] for name, row in rows.items()}
    p = RadialProblem(background(BASE["bg_step"], BASE["bg_tol"]), "equilibrated")
    hz = lambda lam: math.sqrt(lam) * C_KM / (2 * math.pi * p.R)
    f_coarse = hz(start)
    fine = p2_spectrum(p, 512, 8)
    f_fine = hz(fine["lambda_values"][-1])
    K, M = assemble_p2(p, 256, 8, quadrature=12)
    diag = 1/np.sqrt(M.diagonal())
    ka, ma = K * diag[:, None] * diag, M * diag[:, None] * diag
    f_quad = hz(eigh(ka, ma, subset_by_index=[8, 8], driver="gvx", eigvals_only=True)[0])
    f_gvd = hz(eigh(ka, ma, driver="gvd", eigvals_only=True)[8])
    old = json.loads(Path("artifacts/full_gr/G16/finite_audit.json").read_text())["radial"]["high_n"]
    terms = {name: abs(value) for name, value in delta.items()}
    terms.update(public_replay=abs(base["frequency_hz"] - f_public),
                 p2_method=abs(f_coarse - f_public), p2_mesh=abs(f_fine - f_coarse),
                 p2_quadrature=abs(f_coarse - f_quad), eigen_driver=abs(f_gvd - f_quad),
                 reference_discrepancy=abs(f_public - old["reference_frequency_hz"]),
                 interaction=abs(joint["frequency_hz"] - base["frequency_hz"] - sum(delta.values())))
    inflated = 5 * sum(terms.values())
    audit = dict(scope="empirical fixed KR3 H8 frequency, finite controls; full arbitrary precision and uniform bound untested",
                 base=base, variations=rows, joint=joint, delta_hz=delta,
                 p2=dict(coarse_hz=f_coarse, fine_hz=f_fine, quadrature12_hz=f_quad,
                         alternate_driver_hz=f_gvd, fine_nodes=fine["nodes"], fine_residual=fine["residuals"][-1]),
                 public_hz=f_public, reference_hz=old["reference_frequency_hz"],
                 target_hz=old["target_hz"], terms_hz=terms, safety=5, halfwidth_hz=inflated,
                 interval_hz=[f_public-inflated, f_public+inflated],
                 target_met=inflated <= old["target_hz"] and abs(f_public-old["reference_frequency_hz"]) <= inflated,
                 arithmetic_scope="binary64 native/Python phase and LAPACK driver sensitivity; not high precision verification")
    (HERE/"controls.json").write_text(json.dumps(audit, indent=2, allow_nan=False) + "\n")
    print(f_public, inflated, audit["target_met"], terms)
if __name__ == "__main__":
    main(sys.argv[1])
