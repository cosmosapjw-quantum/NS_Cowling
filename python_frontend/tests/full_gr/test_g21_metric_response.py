"""Local checks for the frequency-dependent spherical axial Einstein row."""
import sys
from pathlib import Path

import numpy as np
import pytest

DIR = Path(__file__).resolve().parents[3] / "artifacts/full_gr/G21_cubic/metric_inertia"
sys.path.insert(0, str(DIR))
try:
    from interior import interior_addition
finally:
    sys.path.remove(str(DIR))


def flat_row(x, ell, powers, z):
    h = x[:, None] ** powers
    hp = powers * x[:, None] ** (powers - 1)
    hpp = powers * (powers - 1) * x[:, None] ** (powers - 2)
    metric = {"e2nu": np.ones_like(x), "g": 0*x, "gl": 0*x}
    return interior_addition(x, metric, ell, (h, hp, hpp), z)


def test_flux_static_limit_and_linear_response():
    x = np.array([.07, .2, .63, .99])
    powers = np.array([2, 3, 6])
    ell = 2
    np.testing.assert_array_equal(flat_row(x, ell, powers, 0.), 0.)
    dz = .0001
    tangent = (flat_row(x, ell, powers, dz) - flat_row(x, ell, powers, -dz)) / (2*dz)
    # d_z Q|0 = x^2(h'-2h/x)/(L-2) on a flat background.
    exact = (powers-2)*(powers+3)*x[:, None]**powers / (ell*(ell+1)-2)
    np.testing.assert_allclose(tangent, exact, rtol=3e-9, atol=1e-12)


def test_flux_chart_detects_singular_elimination():
    with pytest.raises(ValueError, match="singular"):
        flat_row(np.array([.25, 1.]), 2, np.array([3]), 4.)
