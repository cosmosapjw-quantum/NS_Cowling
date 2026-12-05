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
def __getattr__(name):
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
