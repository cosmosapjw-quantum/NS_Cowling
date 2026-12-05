"""Validated adapter for the pinned independent log-pressure Fortran kernel.

This is a separate RK4, log-linear-table reference representation. Its finite
positive first-row pressure is a cutoff, and its Love numbers are cutoff
diagnostics. Positive-frequency propagation is slow-conversion only; an outward
W node count is not a production mode identity certificate.
"""
from __future__ import annotations
import ctypes as ct
from hashlib import sha256
from pathlib import Path
from .native import project_root as _package_source_root
import subprocess
import numpy as np

SOURCE_COMMIT = "b21a9cb6a9d93283badbde4bc66c52b2b97a1d81"
SOURCE_SHA256 = "6025a471a3e753f7def47a9b691a9855b90dbab2c6660927b1703a3fdb954279"


class IndependentReference:
    def __init__(self, build_directory, source_directory=None):
        source_directory = (Path(source_directory) if source_directory else
                            _package_source_root() / "verification/independent_logpressure")
        source = source_directory / "stellar.f90"
        if sha256(source.read_bytes()).hexdigest() != SOURCE_SHA256:
            raise ValueError("independent source byte identity mismatch")
        directory = Path(build_directory).resolve()
        directory.mkdir(parents=True, exist_ok=True)
        self.library_path = directory / ("libdefense_" + SOURCE_SHA256[:16] + ".so")
        self.compile_command = ["gfortran", "-O2", "-fPIC", "-shared", "-ffree-line-length-none",
                                str(source.resolve()), "-o", str(self.library_path)]
        if not self.library_path.exists():
            subprocess.run(self.compile_command, cwd=directory, check=True,
                           capture_output=True, text=True, timeout=120)
        self.library = ct.CDLL(str(self.library_path))
        array = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")
        self.library.star.argtypes = [ct.c_int, array, array, *([ct.c_double] * 4), array]
        self.library.star.restype = None

    def solve(self, pressure, epsilon, central_pressure, *, frequency_hz=0.,
              lapse_offset=0., step_limit=.01):
        p = np.ascontiguousarray(pressure, dtype=float)
        e = np.ascontiguousarray(epsilon, dtype=float)
        if (p.ndim != 1 or e.shape != p.shape or len(p) < 3 or
            not np.all(np.isfinite(p)) or not np.all(np.isfinite(e)) or
            np.any(p <= 0) or np.any(e <= 0) or np.any(np.diff(p) < 0) or np.any(np.diff(e) <= 0)):
            raise ValueError("positive monotone pressure/energy table with ordered phase jumps required")
        jumps = np.flatnonzero(np.diff(p) == 0)
        if len(jumps) and (np.any(np.diff(jumps) == 1) or jumps[0] == 0 or jumps[-1] == len(p) - 2):
            raise ValueError("each phase jump must separate two resolved smooth intervals")
        controls = np.asarray([central_pressure, frequency_hz, lapse_offset, step_limit])
        if (not np.all(np.isfinite(controls)) or not p[0] < central_pressure < p[-1] or
            frequency_hz < 0 or not 0 < step_limit <= .1):
            raise ValueError("invalid independent integration controls")
        if len(jumps) and np.any(p[jumps] == central_pressure):
            raise ValueError("central pressure cannot be exactly at coexistence")
        result = np.empty(7)
        self.library.star(len(p), p, e, float(central_pressure), float(frequency_hz),
                          float(lapse_offset), float(step_limit), result)
        mass, radius, k2, tidal, offset, residual, nodes = result
        compactness = mass * 1.4766250385 / radius
        if (not np.all(np.isfinite(result)) or mass <= 0 or radius <= 0 or
            not 0 < compactness < .5 or not 0 < k2 < .75 or tidal <= 0):
            raise ArithmeticError("independent reference returned a nonphysical/unresolved state")
        return dict(mass_msun=float(mass), radius_km=float(radius), k2_cutoff=float(k2),
                    Lambda_cutoff=float(tidal), lapse_offset=float(offset),
                    cowling_surface_residual=float(residual), W_nodes_outward=int(nodes),
                    compactness=float(compactness), surface_pressure_MeV_fm3=float(p[0]),
                    table_rows=len(p), sharp_interfaces=len(jumps), step_limit=float(step_limit),
                    frequency_hz=float(frequency_hz), source_commit=SOURCE_COMMIT,
                    source_sha256=SOURCE_SHA256, conversion="slow",
                    surface_model="finite positive-pressure cutoff; not a vacuum continuation",
                    mode_identity="not certified by this outward W-only check")


def phase_table(eos, central_h, surface_h, samples_per_phase=1025):
    """Sample the exact native cold source without interpolating across jumps."""
    if type(samples_per_phase) is not int or samples_per_phase < 33:
        raise ValueError("at least 33 samples per phase required")
    top = min(eos.h_max, central_h * 1.01)
    if not 0 < surface_h < central_h < top:
        raise ValueError("resolved positive cutoff and room above center required")
    boundaries = [surface_h, *sorted(t['h'] for t in eos.transitions if surface_h < t['h'] < top), top]
    pressures, energies, enthalpies, phase_indices = [], [], [], []
    for phase, (lo, hi) in enumerate(zip(boundaries[:-1], boundaries[1:])):
        knots = np.asarray(eos.break_h)
        h = np.unique(np.r_[np.geomspace(lo, hi, samples_per_phase), knots[(knots > lo) & (knots < hi)]])
        side = 'low' if eos.transitions and (lo + hi) / 2 < eos.transitions[0]['h'] else 'high'
        states, _ = eos.evaluate_many(h, side=side)
        pressures.extend(states[1]); energies.extend(states[2]); enthalpies.extend(h)
        phase_indices.extend([phase] * len(h))
    p, e = np.asarray(pressures), np.asarray(energies)
    # Native one-sided values share the exact coexistence pressure. Preserve
    # duplicated endpoint rows; do not smooth a density discontinuity.
    phases = np.asarray(phase_indices)
    for j in np.flatnonzero(np.diff(phases)):
        if not np.isclose(p[j], p[j + 1], rtol=2e-12, atol=0):
            raise ValueError("source phase boundary pressures disagree")
        p[j + 1] = p[j]
    return p, e, dict(h=enthalpies, phase=phase_indices,
                      samples_per_phase=samples_per_phase,
                      interpolation="independent log P/log epsilon within each phase")
