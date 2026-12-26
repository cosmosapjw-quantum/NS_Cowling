"""Fortran-backed Python frontend for TOV and relativistic Cowling calculations."""
from pathlib import Path
import sys
# Compatibility import: one implementation, not two divergent runners.
_frontend=Path(__file__).resolve().parents[2]/"python_frontend"
sys.path.insert(0,str(_frontend))
__path__=[str(_frontend/"compose_cowling")]
from .adapter import build_adapter, build_adapter_csv
from .direct_barotrope import DirectBarotrope, audit_csv
from .solver import solve_tov_star, solve_tov_sequence, solve_cowling_spectrum

__all__ = [
    "build_adapter",
    "build_adapter_csv",
    "DirectBarotrope",
    "audit_csv",
    "solve_tov_star",
    "solve_tov_sequence",
    "solve_cowling_spectrum",
]

