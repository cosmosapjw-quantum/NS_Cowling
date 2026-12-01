"""Full-GR research package; G01 conventions only, no stellar solver yet."""
from .conventions import (ConventionSpec, ModePhase, SectorRoute, CANONICAL,
    to_dimensionless_omega, from_dimensionless_omega, convert_mode_convention,
    route_sector, observables, mode_to_json, mode_from_json)

__all__ = ["ConventionSpec", "ModePhase", "SectorRoute", "CANONICAL",
    "to_dimensionless_omega", "from_dimensionless_omega", "convert_mode_convention",
    "route_sector", "observables", "mode_to_json", "mode_from_json"]
