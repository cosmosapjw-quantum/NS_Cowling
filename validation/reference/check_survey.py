"""Check native Cowling scans against a frozen independent P2 experiment.

Run extended_multipoles.py first. Only the equilibrium central state and cutoff
are shared. The reference frequencies never seed a search or determine a label.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile

from compose_eos.artifact import python_identity, sha256, source_hashes
from compose_eos.stellar_background import MEV_FM3_TO_PA
from compose_eos.stellar_cowling_tov_native import solve_background_native
from compose_modes import survey_cowling


ROOT = Path(__file__).resolve().parents[2]
DEGREES = (2, 3, 4, 6, 8, 12, 20)
TOV = dict(r0_km=.0003, surface_h=3e-8, native_samples=8193, rtol=2e-11,
           atol=2e-13, max_step_h=.001, source_backend="python_reference")
SCAN = dict(window_hz=(200., 9800.), step_hz=125., m=0, profile_points=180, max_points=2048)


class EnergyPolytrope:
    """p = epsilon^2 / (10^35 J m^-3). Use h directly as the central coordinate."""

    def enthalpy_at_density(self, h):
        return float(h)

    def state_at_enthalpy(self, h):
        energy = 1e35 * math.expm1(h / 2)
        return dict(p=energy**2 / 1e35 / MEV_FM3_TO_PA, epsilon=energy / MEV_FM3_TO_PA,
                    cs2_over_c2=2 * energy / 1e35)


def require(condition, context):
    if not condition:
        raise ArithmeticError(context)


def compare(result, levels):
    ell = result["ell"]
    require(result["status"] == "FINITE_WINDOW_EVALUATED", (ell, result["reason"]))
    require([level["cells"] for level in levels] == [512, 1024, 2048], "reference meshes")
    rows = result["modes"]
    require(len(rows) >= 9 and all(len(q["modes"]) == 9 and q["ell"] == ell for q in levels),
            (ell, "missing modes or wrong multipole"))
    coarse, fine = result["scans"]
    require(len(coarse["trials"]) == len(fine["trials"]) == len(rows), "native count mismatch")
    report = []
    for order, mode in enumerate(rows):
        tag = (ell, order)
        label = f"p{order}" if order else "f"
        f = mode["frequency_hz"]
        require(mode["order"] == order and mode["label"] == label and
                200 <= f <= 9800 and (not order or f > rows[order-1]["frequency_hz"]), tag)
        checks = mode["checks"]
        require([q["points"] for q in checks] == [180, 360, 720], tag)
        for check in checks:
            require(check["signature"]["W_total"] == check["signature"]["V_total"] == order, tag)
            require(all(0 <= check[k] <= 1e-5 for k in ("matching", "join", "surface")), tag)
        drift = abs(f - coarse["trials"][order]["frequency_hz"])
        require(drift <= max(.1, 1e-4*f), tag)
        row = dict(ell=ell, order=order, label=label, frequency_hz=f, W_nodes=order, V_nodes=order,
                   native_shift_hz=drift, local_uncertainty_hz=mode["local_uncertainty_hz"],
                   residual_max={k: max(q[k] for q in checks) for k in ("matching", "join", "surface")})
        if order > 8:
            row.update(status="UNBENCHMARKED")
        else:
            seq = [level["modes"][order] for level in levels]
            for ref in seq:
                require(ref["W_nodes"] == ref["V_nodes"] == ref["order"] == order and
                        ref["label"] == label and 0 <= ref["scaled_matrix_residual"] <= 1e-6, tag)
            f0, f1, f2 = [ref["frequency_hz"] for ref in seq]
            change = abs(f2-f1)
            require(change <= min(max(.1, 1e-4*f2), abs(f1-f0)+1e-6), tag)
            error = abs(f-f2)
            # Sampled sensitivity, following compare_native.py. Not a continuum bound.
            total = error + change + drift
            limit = max(.3, 3e-4*f2)
            require(total <= limit, (tag, total, limit))
            row.update(status="PASS_SAMPLED", reference_hz=f2, abs_difference_hz=error,
                       relative_difference=error/f2, reference_shift_hz=change,
                       comparison_sum_hz=total, target_hz=limit)
        report.append(row)
    return report


def run(reference):
    raw = reference.read_bytes()
    ref = json.loads(raw)
    require(ref["schema"] == "smooth_cowling_p2.v1" and ref["eos_scale_J_m3"] == 1e35,
            "wrong reference")
    require(ref["source_sha256"] == {name: sha256(Path(__file__).with_name(name)) for name in
                                     ("extended_multipoles.py", "independent_cowling.py")},
            "reference source changed")
    bg = ref["background"]
    require(bg["eos"] == "energy_n1" and bg["surface_h"] == TOV["surface_h"]
            and abs(bg["C"]-.1) < 1e-10, "wrong star")
    sources = ["validation/reference/check_survey.py", "python_frontend/compose_modes/cowling_spectrum.py",
               "python_frontend/compose_cowling/_run_worker.py", "python_frontend/compose_eos"]
    hashes = source_hashes(ROOT, sources)
    star = solve_background_native(EnergyPolytrope(), bg["hc"], **TOV)
    require(math.isclose(star.mass_geom_km, bg["M_geom_km"], rel_tol=1e-8)
            and math.isclose(star.radius_km, bg["R_km"], rel_tol=1e-8), "equilibrium mismatch")
    rows, scans = [], []
    for ell in DEGREES:
        result = survey_cowling(star, ell=ell, **SCAN)
        rows.extend(compare(result, ref["multipoles"][str(ell)]))
        scans.append(dict(ell=ell, levels=[{k: scan[k] for k in
                          ("geometry_samples", "rtol", "atol", "root_xtol_hz", "samples_sha256",
                           "unique_scan_points", "determinant_shots")} for scan in result["scans"]]))
    require(source_hashes(ROOT, sources) == hashes, "sources changed during survey")
    matched = [r for r in rows if r["status"] == "PASS_SAMPLED"]
    require(len(matched) == 63, "incomplete benchmark")
    summary = dict(matched=len(matched), unbenchmarked=len(rows)-len(matched),
                   max_abs_difference_hz=max(r["abs_difference_hz"] for r in matched),
                   max_relative_difference=max(r["relative_difference"] for r in matched),
                   max_comparison_fraction=max(r["comparison_sum_hz"]/r["target_hz"] for r in matched),
                   residual_max_all={k: max(r["residual_max"][k] for r in rows)
                                     for k in ("matching", "join", "surface")})
    return dict(schema="ns_cowling.check_survey.v1", seed=None, summary=summary,
                scope="One spherical energy n=1 polytrope at finite cutoff. Fixed TOV grid. "
                      "Local node identities only. Spectral completeness and continuum errors uncertified.",
                reference_sha256=hashlib.sha256(raw).hexdigest(), source_sha256=hashes,
                python=python_identity(), native=result["native"], native_sha256=result["native_sha256"],
                background=result["background"], hc=bg["hc"], tov=TOV, survey=SCAN, scans=scans, modes=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("choose a fresh output path")
    report = run(args.reference)
    payload = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
    with tempfile.NamedTemporaryFile("w+", dir=args.output.parent) as temp:
        temp.write(payload)
        temp.flush()
        os.fsync(temp.fileno())
        temp.seek(0)
        require(temp.read() == payload, "output verification")
        os.link(temp.name, args.output)
    print(report["summary"])


if __name__ == "__main__":
    main()
