"""Prepare an explicit source and native background for a finite-window survey."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

from compose_cowling._run_io import digest, digest_obj, strict_json, write_json


def add_arguments(parser):
    parser.add_argument("--source", type=Path, help="WholeCrustBarotrope JSON contract")
    parser.add_argument("--source-sha256", help="Optional expected SHA-256 of the source file")
    center = parser.add_mutually_exclusive_group(required=True)
    center.add_argument("--density-fm3", type=float, help="Central baryon density for --source")
    center.add_argument("--energy-polytrope-hc", type=float, help="Analytic energy polytrope central enthalpy")
    parser.add_argument("--surface-h", type=float, default=3e-8)
    parser.add_argument("--ell", type=int, default=2)
    parser.add_argument("--m", type=int, default=0)
    parser.add_argument("--window-hz", type=float, nargs=2, required=True, metavar=("LOW", "HIGH"))
    parser.add_argument("--step-hz", type=float, help="Initial step in Hz, default 100 or 5 with --inverse-gap")
    parser.add_argument("--conversion", choices=["rapid", "slow"], help="Required for a crossed Maxwell jump")
    parser.add_argument("--inverse-gap", type=float, help="Nonnegative inverse sound-speed gap for a smooth background")
    parser.add_argument("--output", type=Path, required=True)


def _settings(a):
    analytic = a.energy_polytrope_hc is not None
    if analytic != (a.source is None) or (analytic and a.source_sha256 is not None):
        raise ValueError("Use --source with --density-fm3 or --energy-polytrope-hc alone")
    if a.output.is_symlink() or (a.source and a.output.exists() and a.output.samefile(a.source)):
        raise ValueError("Output cannot alias the input or be a symlink")
    if not 2 <= a.ell <= 20 or abs(a.m) > a.ell:
        raise ValueError("Require 2 <= ell <= 20 and |m| <= ell")
    lo, hi = a.window_hz
    if not 0 < lo < hi < math.inf or not 0 < a.surface_h < math.inf:
        raise ValueError("Require increasing positive finite frequencies and positive finite surface h")
    if analytic:
        if not a.surface_h < a.energy_polytrope_hc <= 2*math.log1p(.5) or a.conversion:
            raise ValueError("Require a causal smooth polytrope with 0 < surface h < central h")
    elif not 0 < a.density_fm3 < math.inf:
        raise ValueError("Require positive finite central density")
    if a.inverse_gap is not None and (not 0 <= a.inverse_gap < math.inf or a.conversion):
        raise ValueError("Require nonnegative finite inverse gap and no interface conversion")
    step = a.step_hz if a.step_hz is not None else (5. if a.inverse_gap is not None else 100.)
    if not 0 < step < math.inf:
        raise ValueError("Require positive finite step in Hz")
    return dict(ell=a.ell, m=a.m, step_hz=step)


def _background(a, tov):
    from compose_eos.stellar_cowling_tov_native import solve_background_native, solve_tov_contract
    if a.source is None:
        from compose_cowling._run_worker import AnalyticFixture
        source = dict(kind="analytic_energy_polytrope", law="p=epsilon**2/K", K_pa=1e35,
                      fixture="B03_cut", backend="python_reference")
        bg = solve_background_native(AnalyticFixture(source["fixture"]), a.energy_polytrope_hc,
                                     source_backend=source["backend"], **tov)
        return bg, source, digest_obj(source)
    raw = a.source.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    if a.source_sha256 is not None and a.source_sha256.lower() != sha:
        raise ValueError("Source SHA-256 mismatch")
    from compose_eos.whole_crust import WholeCrustBarotrope
    from compose_eos.native_source_state import NativeSourceEOS
    from compose_eos.stellar_background import ContractEnthalpyEOS
    from compose_eos.stellar_sharp import SharpContractEnthalpyEOS
    try:
        barotrope = WholeCrustBarotrope.from_contract(strict_json(raw))
        wrapper = SharpContractEnthalpyEOS if barotrope.sharp_interfaces else ContractEnthalpyEOS
        eos = NativeSourceEOS(wrapper(barotrope))
    except (AttributeError, TypeError, KeyError, IndexError) as exc:
        raise ValueError(f"Invalid WholeCrustBarotrope source: {exc}") from exc
    bg = solve_tov_contract(eos, a.density_fm3, **tov)
    return bg, dict(kind="WholeCrustBarotrope", path=str(a.source.resolve())), sha


def _runtime():
    from compose_eos.artifact import python_identity, source_hashes
    root = Path(__file__).resolve().parents[2]
    files = source_hashes(root, ["python_frontend/compose_modes", "python_frontend/compose_eos",
                                 "python_frontend/compose_cowling", "fortran_eos/src",
                                 "requirements/production-reference.lock"])
    return dict(sources_sha256=digest_obj(files), files=files, python=python_identity())


def run(a):
    settings = _settings(a)
    before = _runtime()
    tov = dict(r0_km=.001, surface_h=a.surface_h, native_samples=4097,
               rtol=1e-10, atol=1e-12, max_step_h=.001, method="adams")
    bg, source, sha = _background(a, tov)
    if a.inverse_gap is None:
        from .cowling_spectrum import survey_cowling
        result = survey_cowling(bg, tuple(a.window_hz), conversion=a.conversion, **settings)
    else:
        if getattr(bg, "interfaces", []):
            raise ValueError("Stratified survey requires a smooth background")
        from .stratified import survey_stratified
        result = survey_stratified(bg, tuple(a.window_hz), inverse_gap=a.inverse_gap, **settings)
    request = dict(**settings, window_hz=a.window_hz, surface_h=a.surface_h, tov=tov,
                   density_fm3=a.density_fm3, energy_polytrope_hc=a.energy_polytrope_hc,
                   conversion=a.conversion, inverse_gap=a.inverse_gap)
    if before != _runtime():
        raise RuntimeError("Source or runtime changed during numerical integration")
    result.update(source=source, source_sha256=sha, request=request, runtime=before)
    if a.source and (digest(a.source) != sha or (a.output.exists() and a.output.samefile(a.source))):
        raise ValueError("Input changed or output aliases input")
    payload = json.dumps(result, allow_nan=False)
    write_json(a.output, result)
    print(payload)
    return 0 if result["status"] == "FINITE_WINDOW_EVALUATED" else 1
