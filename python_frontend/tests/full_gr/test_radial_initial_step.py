"""Surface-inward phase has a nearly stationary initial RHS on this star."""
import pytest

from compose_modes.background import solve_background
from compose_modes.radial import KRPolytrope, RadialProblem


def test_nearly_stationary_surface_phase_stays_inside_star():
    eos = KRPolytrope(100., 1.)
    star = solve_background(eos, central_h=eos.central_h_from_density(3.))
    problem = RadialProblem(star, "equilibrated")
    # Opposite signed phase mismatches bracket the stable fundamental.
    assert problem.phase(.15) == pytest.approx(-.0043864635, abs=2e-8)
    assert problem.phase(.164) == pytest.approx(.0037621256, abs=2e-8)
