"""Opt-in Fortran DVODE backend for smooth relativistic Cowling modes.

Python owns EOS/TOV source provenance and frontend marshaling. Shooting ODE,
frequency bracketing/root polishing and profiles use native Fortran DVODE.
The original SciPy brentq reference remains explicitly selectable.
A sharp Maxwell interface is *not* supported by this smooth backend.
DVODE's global COMMON workspace is serialized by one process-wide lock.
"""
from __future__ import annotations

import ctypes as ct
from dataclasses import asdict
from pathlib import Path
import threading
import os
from .native import project_root,ensure_native,NativeExecutionError,build_support

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from .stellar_cowling import C_KM_S, CowlingSettings

_ROOT = project_root()
_FORTRAN = _ROOT / "fortran_eos"
_SOURCES = [
    _FORTRAN / "src/compose_eos_cowling_dvode.f90",
    _FORTRAN / "src/compose_eos_cowling_pchip.f90",
    _FORTRAN / "src/compose_eos_cowling_tov_geometry.f90",
    _FORTRAN / "src/compose_eos_cowling_source_exact.f90",
    _FORTRAN / "src/compose_eos_source_state.f90",
    _FORTRAN / "src/compose_eos_source_sampling.f90",
    _FORTRAN / "src/compose_eos_cowling_sharp_root.f90",
    _FORTRAN / "src/compose_eos_cowling_sharp_source_root.f90",
    _FORTRAN / "src/compose_eos_cowling_source_scan.f90",
    _FORTRAN / "src/compose_eos_cowling_mode_nodes.f90",
    _FORTRAN / "src/compose_eos_cowling_mode_overlap.f90",
    _FORTRAN / "src/compose_eos_cowling_extended_branch.f90",
    _FORTRAN / "src/compose_eos_cowling_error_budget.f90",
    _FORTRAN / "src/compose_eos_cowling_tov_dvode.f90",
    _FORTRAN / "src/compose_eos_cowling_tov_two_phase_sweep.f90",
    _FORTRAN / "vendor/odepack/vode.f",
    _FORTRAN / "vendor/odepack/dgefa.f",
    _FORTRAN / "vendor/odepack/dgesl.f",
    _FORTRAN / "vendor/odepack/dgbfa.f",
    _FORTRAN / "vendor/odepack/dgbsl.f",
]
_LOCK = threading.RLock()
_DLL = None
_ACTIVE = None
_OWNER_PID = os.getpid()
_FORKED_WITH_NATIVE = False

def _after_fork():
    global _LOCK, _OWNER_PID, _FORKED_WITH_NATIVE
    _LOCK = threading.RLock()
    _FORKED_WITH_NATIVE = _DLL is not None
    _OWNER_PID = os.getpid()

if hasattr(os,"register_at_fork"):
    os.register_at_fork(after_in_child=_after_fork)

_DOUBLE_ARRAY = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
_INT_ARRAY = np.ctypeslib.ndpointer(dtype=np.int32,flags="C_CONTIGUOUS")
_FORTRAN_ARRAY = np.ctypeslib.ndpointer(dtype=np.float64, flags="F_CONTIGUOUS")


def _native_library():
    """Pin one verified native image for this interpreter lifetime.

    New build requests run in fresh OS processes; do not replace live
    DVODE COMMON state. A child forked after loading must use spawn/exec.
    """
    with _LOCK:
        return _load_native_library()

def _load_native_library():
    global _DLL
    if _FORKED_WITH_NATIVE or _OWNER_PID != os.getpid():
        raise NativeExecutionError("Inherited DVODE COMMON state: use spawn or exec",
                                   category="UNSAFE_CONCURRENCY",operation="native_build")
    if _DLL is not None:
        return _DLL
    target=ensure_native("cowling")/"libcowling.so"
    try:
        dll = ct.CDLL(str(target))
        helper=build_support()
        try:helper.check_loaded(target)
        except helper.BuildError as exc:
            raise NativeExecutionError(str(exc),category=exc.category,operation="native_build") from exc
    except OSError as exc:
        raise NativeExecutionError("native ABI load failed: "+str(exc),
                                   category="ABI_MISMATCH",operation="native_build") from exc
    dll.cowling_native_pchip_slopes.argtypes = [
        ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,_FORTRAN_ARRAY,
        ct.POINTER(ct.c_int)]
    dll.cowling_native_pchip_slopes.restype = None
    dll.cowling_native_pchip_values.argtypes = [
        ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,_FORTRAN_ARRAY,
        ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,ct.POINTER(ct.c_int)]
    dll.cowling_native_pchip_values.restype = None
    dll.cowling_native_pchip_slopes_fields.argtypes = [
        ct.c_int,ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,_FORTRAN_ARRAY,
        ct.POINTER(ct.c_int)]
    dll.cowling_native_pchip_slopes_fields.restype = None
    dll.cowling_native_pchip_values_fields.argtypes = [
        ct.c_int,ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,_FORTRAN_ARRAY,
        ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,ct.POINTER(ct.c_int)]
    dll.cowling_native_pchip_values_fields.restype = None
    dll.tov_native_pchip_slopes.argtypes = [
        ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,_FORTRAN_ARRAY,ct.c_int,
        ct.POINTER(ct.c_int)]
    dll.tov_native_pchip_slopes.restype = None
    dll.tov_native_phase_values.argtypes = [
        ct.c_int,ct.c_double,_DOUBLE_ARRAY,_FORTRAN_ARRAY,_FORTRAN_ARRAY,
        ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,ct.POINTER(ct.c_int)]
    dll.tov_native_phase_values.restype = None
    dll.tov_native_geometry.argtypes = [
        ct.c_int,_DOUBLE_ARRAY,ct.c_double,ct.c_double,ct.c_double,
        _FORTRAN_ARRAY,_DOUBLE_ARRAY,_DOUBLE_ARRAY,_FORTRAN_ARRAY,
        ct.POINTER(ct.c_int)]
    dll.tov_native_geometry.restype = None
    dll.cowling_native_rhs_point.argtypes = [
        ct.c_double,ct.c_int,_DOUBLE_ARRAY,_DOUBLE_ARRAY,_DOUBLE_ARRAY,ct.POINTER(ct.c_int)]
    dll.cowling_native_rhs_point.restype = None
    dll.cowling_native_setup.argtypes = [
        ct.c_int, _DOUBLE_ARRAY, _FORTRAN_ARRAY, _FORTRAN_ARRAY,
        ct.POINTER(ct.c_int)]
    dll.cowling_native_setup.restype = None
    dll.cowling_native_shot.argtypes = [
        ct.c_double, ct.c_int, ct.c_double, ct.c_double, ct.c_double,
        ct.c_int, ct.c_int, _DOUBLE_ARRAY, ct.c_int, _DOUBLE_ARRAY,
        _FORTRAN_ARRAY, _FORTRAN_ARRAY,
        ct.POINTER(ct.c_double), ct.POINTER(ct.c_int), ct.POINTER(ct.c_int)]
    dll.cowling_native_shot.restype = None
    dll.cowling_native_scan.argtypes = [
        ct.c_int, _DOUBLE_ARRAY, ct.c_int, ct.c_double, ct.c_double,
        ct.c_double, ct.c_int, ct.c_double, ct.c_double, _DOUBLE_ARRAY,
        _INT_ARRAY, ct.POINTER(ct.c_int), ct.POINTER(ct.c_int)]
    dll.cowling_native_scan.restype = None
    dll.cowling_native_root.argtypes = [
        ct.c_double, ct.c_double, ct.c_int, ct.c_double, ct.c_double,
        ct.c_double, ct.c_int, ct.c_double, ct.c_double, ct.c_double,
        ct.POINTER(ct.c_double), ct.POINTER(ct.c_double),
        ct.POINTER(ct.c_int), ct.POINTER(ct.c_int), ct.POINTER(ct.c_int)]
    dll.cowling_native_root.restype = None
    dll.cowling_native_root_diagnostic.argtypes = (
        dll.cowling_native_root.argtypes+[
            _DOUBLE_ARRAY,_DOUBLE_ARRAY,ct.POINTER(ct.c_int),ct.POINTER(ct.c_int)])
    dll.cowling_native_root_diagnostic.restype = None
    dll.cowling_native_sharp_onejump_brent.argtypes = [
        ct.c_double,ct.c_double,ct.c_int,ct.c_double,ct.c_double,
        ct.c_double,ct.c_int,
        ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,_FORTRAN_ARRAY,
        ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,_FORTRAN_ARRAY,
        ct.c_double,_DOUBLE_ARRAY,ct.c_int,ct.c_double,
        ct.POINTER(ct.c_double),ct.POINTER(ct.c_double),
        ct.POINTER(ct.c_int),ct.POINTER(ct.c_int),ct.POINTER(ct.c_int)]
    dll.cowling_native_sharp_onejump_brent.restype = None
    dll.cowling_native_sharp_source_brent.argtypes = [
        ct.c_double,ct.c_double,ct.c_int,ct.c_double,ct.c_double,
        ct.c_double,ct.c_int,
        ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,_FORTRAN_ARRAY,
        ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,_FORTRAN_ARRAY,
        ct.c_double,ct.c_double,_DOUBLE_ARRAY,ct.c_int,
        ct.c_double,ct.c_double,
        ct.POINTER(ct.c_double),ct.POINTER(ct.c_double),
        ct.POINTER(ct.c_int),ct.POINTER(ct.c_int),
        ct.POINTER(ct.c_int),ct.POINTER(ct.c_int)]
    dll.cowling_native_sharp_source_brent.restype = None
    dll.cowling_native_sharp_source_brent_diagnostic.argtypes = (
        dll.cowling_native_sharp_source_brent.argtypes+[
            _DOUBLE_ARRAY,_DOUBLE_ARRAY,ct.POINTER(ct.c_int),ct.POINTER(ct.c_int)])
    dll.cowling_native_sharp_source_brent_diagnostic.restype = None
    dll.cowling_native_sharp_source_scan.argtypes = [
        ct.c_int,_DOUBLE_ARRAY,ct.c_int,ct.c_double,ct.c_double,
        ct.c_double,ct.c_int,
        ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,_FORTRAN_ARRAY,
        ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,_FORTRAN_ARRAY,
        ct.c_double,ct.c_double,_DOUBLE_ARRAY,ct.c_int,ct.c_double,
        _DOUBLE_ARRAY,_INT_ARRAY,_INT_ARRAY,
        ct.POINTER(ct.c_int),ct.POINTER(ct.c_int)]
    dll.cowling_native_sharp_source_scan.restype = None
    dll.cowling_native_phase_nodes.argtypes = [
        ct.c_int,_INT_ARRAY,_DOUBLE_ARRAY,_DOUBLE_ARRAY,ct.c_double,
        ct.POINTER(ct.c_int),ct.POINTER(ct.c_int),ct.POINTER(ct.c_int)]
    dll.cowling_native_phase_nodes.restype = None
    dll.cowling_native_phase_signature.argtypes = [
        ct.c_int,_INT_ARRAY,_DOUBLE_ARRAY,_DOUBLE_ARRAY,_DOUBLE_ARRAY,
        ct.c_int,ct.c_double,_INT_ARRAY,_INT_ARRAY,ct.POINTER(ct.c_int)]
    dll.cowling_native_phase_signature.restype = None
    dll.cowling_native_kinetic_pair.argtypes = [
        ct.c_int,_INT_ARRAY,_DOUBLE_ARRAY,_DOUBLE_ARRAY,_DOUBLE_ARRAY,_DOUBLE_ARRAY,
        ct.c_int,_INT_ARRAY,_DOUBLE_ARRAY,_DOUBLE_ARRAY,_DOUBLE_ARRAY,_DOUBLE_ARRAY,
        ct.c_int,ct.c_int,ct.c_int,_DOUBLE_ARRAY,ct.POINTER(ct.c_int)]
    dll.cowling_native_kinetic_pair.restype = None

    dll.cowling_native_select_mode_branch.argtypes = [
        ct.c_int,_DOUBLE_ARRAY,_INT_ARRAY,_INT_ARRAY,_INT_ARRAY,
        ct.c_int,ct.c_double,ct.c_double,
        ct.POINTER(ct.c_int),ct.POINTER(ct.c_int)]
    dll.cowling_native_select_mode_branch.restype = None
    dll.cowling_native_mode_shape_overlap.argtypes = [
        ct.c_int,_INT_ARRAY,_DOUBLE_ARRAY,_DOUBLE_ARRAY,
        ct.c_int,_INT_ARRAY,_DOUBLE_ARRAY,_DOUBLE_ARRAY,
        ct.POINTER(ct.c_double),ct.POINTER(ct.c_double),
        ct.POINTER(ct.c_double),ct.POINTER(ct.c_int)]
    dll.cowling_native_mode_shape_overlap.restype = None
    dll.cowling_native_select_mode_branch_overlap.argtypes = [
        ct.c_int,_DOUBLE_ARRAY,_INT_ARRAY,_INT_ARRAY,_INT_ARRAY,
        _DOUBLE_ARRAY,_DOUBLE_ARRAY,ct.c_int,
        ct.c_double,ct.c_double,ct.c_double,
        ct.POINTER(ct.c_int),ct.POINTER(ct.c_int)]
    dll.cowling_native_select_mode_branch_overlap.restype = None
    dll.cowling_native_maxwell_onset_threshold.argtypes = [
        ct.c_double,ct.c_double,ct.c_double,
        ct.POINTER(ct.c_double),ct.POINTER(ct.c_double),
        ct.POINTER(ct.c_double),ct.POINTER(ct.c_int),ct.POINTER(ct.c_int)]
    dll.cowling_native_maxwell_onset_threshold.restype = None
    dll.cowling_native_sharp_source_sweep.argtypes = [
        ct.c_int,ct.c_double,ct.c_double,ct.c_int,
        ct.c_double,ct.c_double,ct.c_double,_DOUBLE_ARRAY,
        ct.c_int,ct.c_double,ct.c_double,
        ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,_FORTRAN_ARRAY,
        ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,_FORTRAN_ARRAY,
        _DOUBLE_ARRAY,_DOUBLE_ARRAY,_INT_ARRAY,
        _DOUBLE_ARRAY,_DOUBLE_ARRAY,_INT_ARRAY,_INT_ARRAY,_INT_ARRAY,_INT_ARRAY]
    dll.cowling_native_sharp_source_sweep.restype = None
    source_wire = [ct.c_int,_FORTRAN_ARRAY,ct.c_int,_FORTRAN_ARRAY,
                   _DOUBLE_ARRAY,_DOUBLE_ARRAY,ct.c_int,ct.c_int]
    dll.source_validate.argtypes = source_wire+[ct.POINTER(ct.c_int)]
    dll.source_validate.restype = None
    dll.source_state_batch.argtypes = source_wire+[ct.c_double,ct.c_int,_DOUBLE_ARRAY,
        _INT_ARRAY,_FORTRAN_ARRAY,_INT_ARRAY,ct.POINTER(ct.c_int)]
    dll.source_state_batch.restype = None
    dll.source_density_h.argtypes = source_wire+[ct.c_double,ct.c_double,
        ct.POINTER(ct.c_double),ct.POINTER(ct.c_int)]
    dll.source_density_h.restype = None
    dll.source_phase_grid.argtypes = [ct.c_double]*4+[ct.c_int,_DOUBLE_ARRAY,
        ct.c_int,ct.c_int,ct.c_int,_DOUBLE_ARRAY,_DOUBLE_ARRAY,
        ct.POINTER(ct.c_int),ct.POINTER(ct.c_int)]
    dll.source_phase_grid.restype = None
    dll.cowling_native_source_eos_setup.argtypes = [
        ct.c_int,_FORTRAN_ARRAY,ct.c_int,_FORTRAN_ARRAY,
        _DOUBLE_ARRAY,_DOUBLE_ARRAY,ct.c_int,ct.POINTER(ct.c_int)]
    dll.cowling_native_source_eos_setup.restype = None
    dll.cowling_native_source_cs2_eval.argtypes = [
        ct.c_double,ct.c_int,ct.POINTER(ct.c_double),
        ct.POINTER(ct.c_int),ct.POINTER(ct.c_int)]
    dll.cowling_native_source_cs2_eval.restype = None
    dll.cowling_native_source_select_restarts.argtypes = [
        ct.c_int,ct.c_double,ct.c_double,ct.c_double,ct.c_double,
        ct.c_int,_DOUBLE_ARRAY,ct.POINTER(ct.c_int),ct.POINTER(ct.c_int)]
    dll.cowling_native_source_select_restarts.restype = None
    dll.cowling_native_source_phase_setup.argtypes = [
        ct.c_int,_DOUBLE_ARRAY,_FORTRAN_ARRAY,_FORTRAN_ARRAY,
        ct.c_double,ct.c_int,ct.POINTER(ct.c_int)]
    dll.cowling_native_source_phase_setup.restype = None
    dll.cowling_native_source_register.argtypes = [ct.POINTER(ct.c_int)]
    dll.cowling_native_source_register.restype = None
    dll.cowling_native_source_unregister.argtypes = [ct.POINTER(ct.c_int)]
    dll.cowling_native_source_unregister.restype = None
    dll.cowling_native_segment.argtypes = [
        ct.c_double,ct.c_int,ct.c_double,ct.c_double,ct.c_double,
        ct.c_int,ct.c_int,_DOUBLE_ARRAY,_DOUBLE_ARRAY,_FORTRAN_ARRAY,
        ct.POINTER(ct.c_int),ct.POINTER(ct.c_int)]
    dll.cowling_native_segment.restype = None
    dll.cowling_native_segment_restarts.argtypes = [
        ct.c_double,ct.c_int,ct.c_double,ct.c_double,ct.c_double,
        ct.c_int,ct.c_int,_DOUBLE_ARRAY,ct.c_int,_INT_ARRAY,
        _DOUBLE_ARRAY,_FORTRAN_ARRAY,ct.POINTER(ct.c_int),ct.POINTER(ct.c_int)]
    dll.cowling_native_segment_restarts.restype = None
    dll.cowling_native_set_source_callback.argtypes = [
        ct.c_void_p,ct.POINTER(ct.c_int)]
    dll.cowling_native_set_source_callback.restype = None
    dll.cowling_native_interface_transfer.argtypes = [
        ct.c_double,ct.c_double,ct.c_double,ct.c_double,ct.c_double,
        ct.c_double,ct.c_double,ct.c_double,ct.c_int,_DOUBLE_ARRAY,
        _DOUBLE_ARRAY,ct.POINTER(ct.c_double),ct.POINTER(ct.c_double),
        ct.POINTER(ct.c_int)]
    dll.cowling_native_interface_transfer.restype = None
    dll.tov_native_profile.argtypes = [
        ct.c_int, _DOUBLE_ARRAY, _DOUBLE_ARRAY, _DOUBLE_ARRAY,
        _DOUBLE_ARRAY, _DOUBLE_ARRAY,
        ct.c_double, ct.c_double, ct.c_double, ct.c_double,
        ct.c_double, ct.c_double, ct.c_int, _FORTRAN_ARRAY,
        ct.POINTER(ct.c_int), ct.POINTER(ct.c_int)]
    dll.tov_native_profile.restype = None
    dll.tov_native_two_phase_sweep.argtypes = [
        ct.c_int,
        ct.c_int,_DOUBLE_ARRAY,_DOUBLE_ARRAY,_DOUBLE_ARRAY,
        ct.c_int,_DOUBLE_ARRAY,_DOUBLE_ARRAY,_DOUBLE_ARRAY,
        ct.c_double,ct.c_double,
        _DOUBLE_ARRAY,_DOUBLE_ARRAY,_DOUBLE_ARRAY,_INT_ARRAY,
        _FORTRAN_ARRAY,_FORTRAN_ARRAY,
        _INT_ARRAY,_INT_ARRAY,_INT_ARRAY]
    dll.tov_native_two_phase_sweep.restype = None
    _DLL = dll
    return dll


def _nodes(a):
    a = np.asarray(a)
    threshold = 1e-9*np.max(abs(a))
    a = a[abs(a)>threshold]
    return int(np.count_nonzero(a[:-1]*a[1:]<0))


class NativeCowlingDVODE:
    """A fixed smooth background, with native eigenfunction shots.

    Coefficient rows are (r_km, Phi, lambda_metric, dPhi_dr_km,
    cs2_over_c2) and are PCHIP-interpolated in s=sqrt(h_start-h).
    The tabulation is an approximation to the Python exact-contract
    background; test sample resolution before promoting results.
    """

    def __init__(self, background, settings=CowlingSettings(), *,
                 samples=8193, method="adams"):
        settings.validate(background)
        jump = bool(getattr(background, "sharp_interfaces", False))
        barotrope = getattr(getattr(background, "eos", None), "barotrope", None)
        jump = jump or bool(getattr(barotrope, "sharp_interfaces", False))
        from .native_source_state import NativeSourceEOS
        native_source=isinstance(getattr(background,"eos",None),NativeSourceEOS)
        if jump and not (native_source and hasattr(background,"interfaces") and not background.interfaces):
            raise ValueError("sharp Maxwell phase interfaces require separate jump matching")
        if samples < 33:
            raise ValueError("samples must be at least 33")
        if method not in ("adams", "bdf"):
            raise ValueError("native DVODE method must be adams or bdf")
        self.background = background
        self.settings = settings
        self.method = method
        self.mf = {"adams": 10, "bdf": 22}[method]
        self.surface_s = float(np.sqrt(background.h_start-settings.surface_h))
        self.match_s = float(np.sqrt(background.h_start
                                     -settings.match_h_fraction*background.h_c))
        if native_source:
            self.s,hvalues,_=background.eos.phase_samples(background.h_start,settings.surface_h,
                background.h_start,settings.surface_h,samples,extras=True)
            cuts=background.eos.break_h
            self.break_s=np.sort(np.sqrt(background.h_start-cuts[(cuts>settings.surface_h)&(cuts<background.h_start)]))
        else:
            base_s = np.linspace(0, self.surface_s, samples)
            # Log-enthalpy clustering resolves the near-surface sound-speed
            # behavior without needing O(h_start/surface_h) uniform s knots.
            if settings.surface_h > 0.:
                hg=np.geomspace(settings.surface_h, background.h_start,
                                 max(1025, samples//2))
                base_s=np.unique(np.r_[base_s,
                                        np.sqrt(np.maximum(background.h_start-hg,0.))])
            self.break_s = np.array([], dtype=float)
            if hasattr(background, "break_h"):
                break_h = np.asarray(background.break_h, dtype=float)
                break_h = break_h[(break_h > settings.surface_h)
                                  & (break_h < background.h_start)]
                self.break_s = np.sort(np.sqrt(background.h_start-break_h))
            # EOS-polytrope boundaries are only C0 in sound speed. One-sided
            # samples avoid smearing O(1) jumps across a global background cell.
            ds = self.surface_s/(samples-1)
            if len(self.break_s):
                widths = np.minimum(0.01*ds,
                                    np.maximum(1e-10, 2e-12/np.maximum(self.break_s,1e-4)))
                neighbors = np.r_[self.break_s-widths,self.break_s,
                                  self.break_s+widths]
                neighbors = neighbors[(neighbors>0)&(neighbors<self.surface_s)]
                self.s = np.unique(np.r_[base_s,neighbors])
            else:
                self.s = base_s
            hvalues = background.h_start-self.s*self.s
            hvalues[0] = background.h_start
            hvalues[-1] = settings.surface_h
        records = []
        if native_source and hasattr(background,"solution") and hasattr(background,"interfaces") and not background.interfaces:
            rm=np.asfortranarray(background.solution.segments[0].sol(hvalues))
            therm,_=background.eos.evaluate_many(hvalues,"high")
            from .stellar_background import MEV_FM3_TO_GEOM_KM2
            values=np.empty((5,len(self.s)),dtype=np.float64,order="F")
            st=ct.c_int(-1)
            with _LOCK:
                _native_library().tov_native_geometry(len(self.s),np.ascontiguousarray(hvalues),
                    background.surface_h,background.mass_geom_km,background.radius_km,rm,
                    np.ascontiguousarray(therm[1]*MEV_FM3_TO_GEOM_KM2),
                    np.ascontiguousarray(therm[4]),values,ct.byref(st))
            if st.value: raise RuntimeError("native one-phase geometry failed")
            vals=values.T
        elif hasattr(background, "coefficients_on_s"):
            vals = np.asarray(background.coefficients_on_s(self.s), dtype=np.float64)
            if vals.shape != (len(self.s), 5):
                raise ValueError("native background coefficient shape mismatch")
        else:
            for h in hvalues:
                st = background.state_at_enthalpy(float(h))
                cs = float(st["cs2_over_c2"])
                if np.isposinf(cs):
                    cs = 1e100
                records.append([st["r_km"], st["Phi"],
                                st["lambda_metric"], st["dPhi_dr_km"], cs])
            vals = np.asarray(records, dtype=np.float64)
        if not np.all(np.isfinite(vals)):
            raise ValueError("nonfinite background coefficients")
        self._pchip = PchipInterpolator(self.s, vals, axis=0, extrapolate=False)
        self._s = np.ascontiguousarray(self.s)
        self._values = np.asfortranarray(vals.T)
        self._slopes = np.asfortranarray(self._pchip(self.s, nu=1).T)
        self._lib = None

    def _setup(self):
        global _ACTIVE
        dll = _native_library()
        if _ACTIVE is not self:
            status = ct.c_int(-1)
            dll.cowling_native_setup(len(self._s), self._s, self._values,
                                     self._slopes, ct.byref(status))
            if status.value != 0:
                raise RuntimeError(f"Fortran Cowling background rejected: {status.value}")
            _ACTIVE = self
        self._lib = dll

    def _shoot(self, frequency_hz, ni=2, no=2):
        if not np.isfinite(frequency_hz) or frequency_hz <= 0:
            raise ValueError("frequency_hz must be finite and positive")
        if ni < 2 or no < 2:
            raise ValueError("each native trajectory requires two or more points")
        si = np.ascontiguousarray(np.linspace(0., self.match_s, ni))
        so = np.ascontiguousarray(np.linspace(self.surface_s, self.match_s, no))
        ui = np.empty((2,ni), dtype=float, order="F")
        uo = np.empty((2,no), dtype=float, order="F")
        residual, nfev, status = ct.c_double(), ct.c_int(), ct.c_int()
        omega_geom = 2*np.pi*float(frequency_hz)/C_KM_S
        # At the outer end |dh/ds|=2s. Cap native s-steps so that
        # the maximum h-step cannot exceed the reference max_step_h.
        max_ds = min(self.surface_s/200,
                     self.settings.max_step_h/(2*self.surface_s))
        with _LOCK:
            self._setup()
            self._lib.cowling_native_shot(
                omega_geom, self.settings.ell,
                self.settings.rtol, self.settings.atol, max_ds,
                self.mf, ni, si, no, so, ui, uo,
                ct.byref(residual), ct.byref(nfev), ct.byref(status))
        if status.value:
            raise RuntimeError("Fortran DVODE Cowling shot rejected: "
                               +str(status.value))
        return si, so, ui, uo, float(residual.value), int(nfev.value)

    def matching_residual(self, frequency_hz):
        return self._shoot(frequency_hz)[4]

    def scan_brackets(self, frequencies_hz):
        """Frontend marshaling only; Fortran evaluates all frequency shots."""
        fs = np.ascontiguousarray(np.asarray(frequencies_hz, dtype=np.float64))
        if (fs.ndim != 1 or len(fs) < 2 or not np.all(np.isfinite(fs))
            or fs[0] <= 0 or np.any(np.diff(fs) <= 0)):
            raise ValueError("scan frequencies must be strictly increasing and positive")
        residuals = np.empty(len(fs), dtype=np.float64)
        crossings = np.empty(len(fs)-1, dtype=np.int32)
        calls, status = ct.c_int(0), ct.c_int(-1)
        max_ds = min(self.surface_s/200,
                     self.settings.max_step_h/(2*self.surface_s))
        with _LOCK:
            self._setup()
            self._lib.cowling_native_scan(
                len(fs), fs, self.settings.ell, self.settings.rtol,
                self.settings.atol, max_ds, self.mf,
                self.match_s, self.surface_s, residuals, crossings,
                ct.byref(calls), ct.byref(status))
        if status.value:
            raise RuntimeError("Fortran DVODE bulk scan rejected: "
                               +str(status.value))
        return ([(float(fs[i]),float(fs[i+1])) for i in range(len(fs)-1)
                 if crossings[i]],
                [dict(frequency_hz=float(f),residual=float(v))
                 for f,v in zip(fs,residuals)])

    def root_sample_diagnostics(self,frequencies_hz):
        """Native shots; keep individual failures as None, never zero."""
        fs=np.asarray(frequencies_hz,dtype=float)
        if fs.ndim!=1 or not 1<=len(fs)<=512 or not np.all(np.isfinite(fs)) or fs[0]<=0 or np.any(np.diff(fs)<=0):
            raise ValueError("strict positive native diagnostic frequencies required")
        rows=[]
        for f in fs:
            si=np.array([0.,self.match_s]);so=np.array([self.surface_s,self.match_s])
            ui=np.zeros((2,2),order="F");uo=np.zeros_like(ui,order="F")
            d=ct.c_double();calls=ct.c_int();st=ct.c_int(-1)
            with _LOCK:
                self._setup()
                self._lib.cowling_native_shot(float(f)*(2*np.pi/C_KM_S),self.settings.ell,
                    self.settings.rtol,self.settings.atol,min(self.surface_s/200,self.settings.max_step_h/(2*self.surface_s)),
                    self.mf,2,si,2,so,ui,uo,ct.byref(d),ct.byref(calls),ct.byref(st))
            ok=st.value==0 and np.isfinite(d.value)
            rows.append(dict(frequency_hz=float(f),determinant=float(d.value) if ok else None,
                status=int(st.value) if st.value else (0 if ok else -2),native_rhs_evaluations=int(calls.value) if ok else None))
        return rows

    def root_polish_diagnostics(self,bracket_hz):
        lo,hi=map(float,bracket_hz)
        if not np.all(np.isfinite([lo,hi])) or not 0<lo<hi:raise ValueError("positive ordered bracket")
        root,det=ct.c_double(),ct.c_double()
        it,calls,st,neval,valid=[ct.c_int() for _ in range(5)]
        last=np.zeros(2);trial=np.zeros(2)
        with _LOCK:
            self._setup()
            self._lib.cowling_native_root_diagnostic(lo,hi,self.settings.ell,self.settings.rtol,self.settings.atol,
               min(self.surface_s/200,self.settings.max_step_h/(2*self.surface_s)),self.mf,
               self.match_s,self.surface_s,self.settings.root_xtol_hz,ct.byref(root),ct.byref(det),ct.byref(it),
               ct.byref(calls),ct.byref(st),last,trial,ct.byref(neval),ct.byref(valid))
        ok=st.value==0
        return dict(status=int(st.value),frequency_hz=float(root.value) if ok else None,
                    native_residual=float(det.value) if ok else None,last_bracket_hz=last.tolist() if neval.value else None,
                    trial_frequency_hz=float(trial[0]) if valid.value else None,trial_residual=float(trial[1]) if valid.value else None,
                    determinant_evaluations=int(neval.value),native_rhs_evaluations=int(calls.value) if ok else None,
                    iterations=int(it.value) if ok else None)

    def solve_mode(self, bracket_hz, profile_points=1200, *,
                   root_backend="fortran"):
        lo,hi = map(float,bracket_hz)
        if not (0 < lo < hi and np.isfinite(lo) and np.isfinite(hi)):
            raise ValueError("positive ordered frequency bracket required")
        if profile_points < 20:
            raise ValueError("profile_points must be at least 20")
        if root_backend not in ("fortran", "python_brentq"):
            raise ValueError("unknown Cowling root_backend")
        if root_backend == "python_brentq":
            root, info = brentq(self.matching_residual,lo,hi,
                               xtol=self.settings.root_xtol_hz,
                               rtol=4*np.finfo(float).eps, full_output=True)
            root_iterations = int(info.iterations)
            root_converged = bool(info.converged)
        else:
            root_out, residual_out = ct.c_double(0), ct.c_double(0)
            iterations = ct.c_int(0)
            calls, status = ct.c_int(0), ct.c_int(-1)
            max_ds = min(self.surface_s/200,
                         self.settings.max_step_h/(2*self.surface_s))
            with _LOCK:
                self._setup()
                self._lib.cowling_native_root(
                    lo,hi,self.settings.ell,self.settings.rtol,
                    self.settings.atol,max_ds,self.mf,self.match_s,
                    self.surface_s,self.settings.root_xtol_hz,
                    ct.byref(root_out),ct.byref(residual_out),
                    ct.byref(iterations),ct.byref(calls),ct.byref(status))
            if status.value == 3:
                raise ValueError("native Cowling root bracket lacks sign change")
            if status.value:
                raise RuntimeError("Fortran DVODE root polishing failed: "
                                   +str(status.value))
            root = float(root_out.value)
            root_iterations = int(iterations.value)
            root_converged = True
        si,so,inner,outer,residual,nfev = self._shoot(
            root, profile_points//2, profile_points//2)
        at_match = inner[:,-1]
        outer_match = outer[:,-1]
        from .cowling_operator_contract import match_diagnostics,profile_scale
        _,scale,join=match_diagnostics(at_match,outer_match)
        if not np.isfinite(residual) or abs(residual)>1e-5 or join>1e-5 or scale==0:
            raise RuntimeError("mode root not physically admitted: matching/join residual")
        s_path = np.r_[si,so[::-1][1:]]
        states = np.column_stack((inner,(outer*scale)[:,::-1][:,1:]))
        radius = self._pchip(s_path)[:,0]
        ell = self.settings.ell
        W = radius**(ell+1)*states[0]
        V = radius**ell*states[1]
        norm=profile_scale(W,V)
        h_path = self.background.h_start-s_path*s_path
        profile = [dict(h=float(h),r_km=float(r),W=float(w/norm),
                        V_km_inverse=float(v/norm))
                   for h,r,w,v in zip(h_path,radius,W,V)]
        # The surface BC is imposed by the native initial condition; retain
        # an independent endpoint residual check of the returned eigenvector.
        r,phi,lam,gp,_ = self._values[:,-1]
        omega = 2*np.pi*root/C_KM_S
        terms = np.array([omega**2*np.exp(lam-2*phi)*r*states[1,-1],
                          gp*states[0,-1]])
        surface_den=sum(abs(terms))
        if not np.all(np.isfinite(terms)) or not np.isfinite(surface_den) or surface_den<=np.finfo(float).tiny:
            raise RuntimeError("unresolved native surface residual")
        return dict(
            frequency_hz=float(root), ell=ell, bracket_hz=[lo,hi],
            root_converged=root_converged,root_iterations=root_iterations,
            root_backend=("fortran_bracketed_brent" if root_backend == "fortran"
                          else "python_brentq"),
            matching_residual=float(residual),
            relative_join_mismatch=join,
            surface_BC_relative=float(abs(sum(terms))/sum(abs(terms))),
            W_nodes=_nodes(W),V_nodes=_nodes(V),
            r_surface_mode_km=float(radius[-1]),
            profile=profile,nfev=nfev,backend="Fortran DVODE "+self.method.capitalize(),
            background_interpolation="PCHIP(sqrt(h_start-h))",
            background_samples=len(self.s))
