"""Pressure-variable replay and the spectral profile contract."""
import numpy as np
import pytest

from compose_modes.npemu import prepare_reactive_npemu
from validation.reference.matrix_pressure import _profile, pressure_root


@pytest.fixture(scope="module")
def star():
    bg, table, _ = prepare_reactive_npemu(.55, response_points=None)
    return bg, table


def test_pressure_root_from_real_seed(star):
    bg, p = star
    z = pressure_root(bg, 61.61319, p, samples=16385, match=.53)
    assert z.real == pytest.approx(61.612934, abs=1e-5)
    assert z.imag == pytest.approx(-.07228796, abs=1e-6)


def test_piecewise_linear_response(star):
    bg, p = star
    h = .5*(p[-2][0]+p[-1][0])
    np.testing.assert_allclose(_profile(bg, p)(h), np.mean(np.asarray(p[-2:])[:, 1:], axis=0))


@pytest.mark.parametrize("bad", [
    [[0., 1., 0., 1., 0.], [1., 0., 0., 1., 1.]],
    [[0., 1., 0., 1., 2.], [.01, 0., 0., 1., 1.]],
    [[0., 0., -1., 1., 2.], [1., 0., 0., 1., 1.]],
    [[0., True, 0., 1., 2.], [1., 0., 0., 1., 1.]],
    [[0., 1., 0., 1., 2.], [1., 0., 0., 1., np.nan]],
])
def test_invalid_rates_rejected(star, bad):
    with pytest.raises(ValueError, match="increasing finite"):
        pressure_root(star[0], 61., bad)
