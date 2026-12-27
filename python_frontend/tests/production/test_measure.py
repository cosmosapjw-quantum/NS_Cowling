"""Positive response interpolation and independent proper-time cross-checks."""
import numpy as np
import pytest

from compose_modes.matrix_response import inverse_change
from compose_modes.measure import interpolate_measure
from validation.reference.check_causal_response import run


@pytest.mark.parametrize("query", [0., 1., .5, [.1, .9], [[.2, .7], [.8, .3]]])
def test_measure_is_affine_in_response_not_in_pole_labels(query):
    table = np.array([[0., .125, .25, 0., 2.], [1., .25, .5, 8., 80.]])
    x = np.asarray(query)
    weights, rates = interpolate_measure(x, table)
    assert weights.shape == rates.shape == x.shape + (4,)
    assert np.all(weights >= 0.) and np.all(rates >= 0.)
    np.testing.assert_allclose(weights.sum(-1), .375*(1+x))
    for f in (.1, 3.-.01j):
        lapse = .7+.1*x
        val = inverse_change(f, weights, rates, lapse)
        # The interpolated response uses a single local lapse.
        ends = [inverse_change(f, row[1:3], row[3:], lapse) for row in table]
        np.testing.assert_allclose(val, (1-x)*ends[0]+x*ends[1], rtol=5e-15, atol=1e-16)


def test_causal_response_and_crossing_order():
    report = run()
    assert report["passed"]
    assert report["cases"]["no_current"]["work_mev"] == 0.
    assert report["cases"]["sfho_center"]["work_mev"] > 0.
    assert report["crossing"]["final_orders"]["measure_error"] > 1.97


def test_continuation_stages_at_crossing(monkeypatch):
    from types import SimpleNamespace
    from compose_modes import reactive
    from compose_modes.matrix_response import continue_matrix
    from validation.reference.check_causal_response import row

    bg = SimpleNamespace(surface_h=.75, h_start=1.5)
    profile = np.array([row(-.25), row(.5)])
    query = np.array([.75, 1., 1.5])

    def capture(*args):
        return args[-1]

    monkeypatch.setattr(reactive, "_continue", capture)
    spec = continue_matrix(bg, [1., 10.], profile=profile, interpolation="measure")
    assert spec.meta["interpolation"] == "linear_positive_measure"
    actual = spec.stages({"h": query})
    np.testing.assert_array_equal(actual, interpolate_measure(query, profile))
    w, b = actual
    assert w.shape == b.shape == (3, 4)
    old = continue_matrix(bg, [1., 10.], profile=profile)
    assert "interpolation" not in old.meta
    assert old.stages({"h": query})[0].shape == (3, 2)
    with pytest.raises(ValueError, match="interpolation"):
        continue_matrix(bg, [1., 10.], profile=profile, interpolation="nearest")
