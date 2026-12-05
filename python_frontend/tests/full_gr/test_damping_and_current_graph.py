import numpy as np
import pytest

from compose_modes import solve_damped_spectrum
from compose_modes.api import prepare
from compose_modes.stationary_currents import current_graph


def test_stationary_quadrupole_basis_and_surface():
    b = prepare(dict(kind="kr_polytrope", K_km2=100., index=1., rho_c_1e15=3.),
                dict(operator_budget=15000), None)
    x = np.linspace(.01,.99,31)
    graph = current_graph(b,2,x)
    assert np.linalg.matrix_rank(graph["W"]) == graph["order"]
    np.testing.assert_allclose(np.asarray(graph["W"])[:,0],x*x*(1-x*x))
    with pytest.raises(ValueError):
        current_graph(b,2,[.9,.8])
    with pytest.raises(ValueError):
        current_graph(b,1,x)


def test_damping_unsupported_chart_and_nonpositive_budget():
    with pytest.raises(ValueError,match="smooth"):
        solve_damped_spectrum({}, {}, {}, {})
    with pytest.raises(ValueError,match="budget"):
        solve_damped_spectrum({}, {}, {}, {},refinement_budget=0)
