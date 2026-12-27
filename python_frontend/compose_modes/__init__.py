"""Full-GR research package; scoped public v1 API."""
from .conventions import (ConventionSpec, ModePhase, SectorRoute, CANONICAL,
    to_dimensionless_omega, from_dimensionless_omega, convert_mode_convention,
    route_sector, observables, mode_to_json, mode_from_json)

__all__ = ["ConventionSpec", "ModePhase", "SectorRoute", "CANONICAL",
    "to_dimensionless_omega", "from_dimensionless_omega", "convert_mode_convention",
    "route_sector", "observables", "mode_to_json", "mode_from_json"]

_PUBLIC_API = {"solve_spectrum", "compute_response", "track_branch"}
_RUN_API = {"run_request", "resume_run", "inspect_run"}
__all__ += sorted(_PUBLIC_API | _RUN_API | {"SpectralResult", "solve_damped_spectrum"})
__all__ += ["solve_material_spectrum","MaterialSpectrumError","survey_cowling","survey_stratified"]
__all__ += ["continue_reactive", "prepare_sfho", "identify_stratified", "track_stratified",
            "refine_material_spectrum", "check_radiative_pole", "refine_sfho", "survey_sfho"]


__all__ += ["continue_matrix", "inverse_poles", "recover_scalar",
            "prepare_reactive_npemu", "npemu_spectrum", "prepare_joined", "joined_spectrum"]


def __getattr__(name):
    if name in {"continue_matrix", "inverse_poles", "recover_scalar"}:
        from . import matrix_response
        return getattr(matrix_response, name)
    if name in {"prepare_joined", "joined_spectrum"}:
        from . import joined
        return getattr(joined, name)
    if name in {"prepare_reactive_npemu", "npemu_spectrum"}:
        from . import npemu
        return getattr(npemu, name)
    if name in {"identify_stratified", "track_stratified"}:
        from . import buoyancy
        return getattr(buoyancy, name)
    if name in {"refine_sfho", "survey_sfho"}:
        from .sfho_spectrum import refine_sfho, sfho_spectrum
        return refine_sfho if name=="refine_sfho" else sfho_spectrum
    if name == "continue_reactive":
        from .reactive import continue_reactive
        return continue_reactive
    if name == "prepare_sfho":
        from .frozen_eos import prepare_sfho
        return prepare_sfho
    if name == "refine_material_spectrum":
        from .material_refinement import refine_material_spectrum
        return refine_material_spectrum
    if name == "check_radiative_pole":
        from .radiative_check import check_radiative_pole
        return check_radiative_pole
    if name in {"solve_material_spectrum","MaterialSpectrumError"}:
        from . import material_spectrum
        return getattr(material_spectrum, name)
    if name == "survey_stratified":
        from .stratified import survey_stratified
        return survey_stratified
    if name == "survey_cowling":
        from .cowling_spectrum import survey_cowling
        return survey_cowling
    if name == "solve_damped_spectrum":
        from .damping import solve_damped_spectrum
        return solve_damped_spectrum
    if name in _PUBLIC_API:
        from . import api
        return getattr(api, name)
    if name in _RUN_API:
        from . import run
        return getattr(run, name)
    if name == "SpectralResult":
        from .contracts import SpectralResult
        return SpectralResult
    raise AttributeError(name)
