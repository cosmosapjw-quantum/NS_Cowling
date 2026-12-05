"""The independently discretized H8 cross-check must meet the fixed KR3 target."""
import math
from compose_modes.background import solve_background
from compose_modes.radial import C_KM, KRPolytrope
from compose_modes.radial_hp import HighOvertoneRadialProblem

def test_kr3_h8_equal_assembly_budget():
    eos = KRPolytrope(100., 1.)
    star = solve_background(eos, central_h=eos.central_h_from_density(3.))
    problem = HighOvertoneRadialProblem(star, "equilibrated")
    eigenvalues, nodes, residuals = problem.matrix(512, 8)
    hz = math.sqrt(eigenvalues[8]) * C_KM / (2 * math.pi * star.radius_km)
    assert nodes == list(range(9))
    assert max(residuals) < 2e-6
    assert abs(hz - 29055.25186093047) < 2.9071702243371753
    # Coarsest valid public mesh retains an admissible discretization.
    assert len(problem.matrix(16, 8)[0]) == 9
