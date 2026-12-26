"""Independent pressure-variable roots and units of the rate profile."""
import math

import pytest

from compose_modes.beta_rates import sfho_modified_urca
from compose_modes.frozen_eos import prepare_sfho
from validation.reference.finite_pressure import _proper_rate, pressure_root
from validation.reference.sfho_pressure import pressure_mismatch


@pytest.fixture(scope="module")
def background():
    return prepare_sfho(.55, native_samples=32769, response_points=2049)[0]


def test_frozen_limit_and_finite_rate(background):
    f = pressure_root(background, 104.165, 0.)
    assert f.imag == 0.
    assert (pressure_mismatch(background, f.real - .01) *
            pressure_mismatch(background, f.real + .01)) < 0
    z = pressure_root(background, 104 - 5j, 100.)
    assert abs(z - (103.9990 - 5.8863j)) < .0001


def test_modified_urca_from_real_seed(background):
    rate, _ = sfho_modified_urca(background, kbt_infinity_mev=.5, points=2049)
    # The start has zero damping. Check the small imaginary part separately.
    y = pressure_root(background, 36.62126, rate)
    assert abs(y.real - 36.62123) < .0001
    assert abs(y.imag + .000261238) < 1e-8


def test_rate_interpolates_in_enthalpy(background):
    bg = background
    table = [[bg.surface_h, 2.], [.03, 5.], [bg.h_c, 8.]]
    evaluate, stops = _proper_rate(bg, table)
    phi = bg.state_at_enthalpy(.5*(.03 + bg.surface_h))["Phi"]
    assert evaluate(math.exp(2*phi)) == pytest.approx(3.5)
    assert len(stops) == 1
    assert math.exp(stops[0]) == pytest.approx(bg.state_at_enthalpy(.03)["r_km"])


@pytest.mark.parametrize("rate", [
    True, -1., float("inf"), [[0., 1.], [.01, 2.]],
    [[0., 1.], [0., 2.], [1., 3.]], [[0., -1.], [1., 0.]],
    [[0., 2.], [1., float("nan")]],
])
def test_bad_rates_rejected(background, rate):
    with pytest.raises(ValueError, match="rate"):
        pressure_root(background, 104., rate)


@pytest.mark.parametrize("seed", [0., 2j, -3.4, complex(1., math.nan)])
def test_outside_local_problem(background, seed):
    with pytest.raises(ValueError, match="seed"):
        pressure_root(background, seed, 0.)
