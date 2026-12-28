"""Independent checks of the local rate inversion experiment."""
from dataclasses import replace
import math

import numpy as np
import pytest

from compose_cowling._run_io import read_json
from validation.reference.check_modal_kernel import publish
from validation.reference.kernel_experiment import (
    AMPLITUDE, EDGES, bumps, gate, load_star, tangent,
)
from validation.reference.modal_kernel import Model, shift, variance, work


def test_complex_pole_needs_the_correction_even_without_variance():
    z = 4.-.5j
    a = variance([[1., 0., 0., 0.]], [[1., 9., 0., 0.]], z)
    t = 1/(1-1j*z)
    assert t.real-abs(t)**2 < 0
    assert a["correction"] == pytest.approx(abs(t)**2-t.real)
    assert a["total"] == 0.


def test_three_variance_terms_have_distinct_support():
    for i, name in enumerate(("intrinsic", "interpolation", "radial")):
        rates = np.zeros((2, 4))
        q = np.zeros_like(rates)
        q[0, 0] = 1.
        q.flat[2**i] = 1.
        rates.flat[2**i] = 7.
        out = variance(q, rates, 7.)
        assert out[name] == pytest.approx(.125)
        assert out["total"] == pytest.approx(.125)
        assert variance(5*q, rates, 7.) == out


@pytest.mark.parametrize("bad", [-1., math.nan, math.inf])
def test_invalid_measures(bad):
    q = np.ones((2, 4))
    v = q.copy()
    v[0, 1] = bad
    for a, b in ((q, v), (v, q), (q*0, q)):
        with pytest.raises(ValueError):
            variance(a, b, 7.)


def test_disjoint_support_and_rank_guards():
    assert not bumps(EDGES).any()
    np.testing.assert_allclose(bumps(.5*(EDGES[1:]+EDGES[:-1])), np.eye(8), atol=1e-14)
    with pytest.raises(ArithmeticError):
        tangent(np.ones((3, 8), complex), np.ones(8), np.eye(8))
    v, info = tangent(np.eye(8, dtype=complex)[:3]+1j*np.eye(8)[3:6], np.ones(8), np.eye(8))
    np.testing.assert_allclose(np.array(info["matrix"])@v, 0., atol=1e-14)
    assert np.linalg.norm(v) == pytest.approx(AMPLITUDE)


def test_run_failure_does_not_publish(tmp_path):
    p = tmp_path/"result.json"

    def fail():
        raise ArithmeticError("mode missing")

    with pytest.raises(ArithmeticError):
        publish(p, fail)
    assert not p.exists()
    publish(p, lambda: dict(a=3))
    with pytest.raises(FileExistsError):
        publish(p, fail)
    assert read_json(p) == {"a":3}


@pytest.fixture(scope="module")
def example():
    bg, table, meta, ref = load_star("fine")
    model = Model(bg, table, 2048)
    n = np.r_[0., meta["density_grid_fm3"]]
    a = model.solve(complex(*ref["modes"][1]), np.ones_like(n))
    b = model.solve(a.omega/math.tau, gate(n), a)
    return a, b, n


def scale_mode(a, z):
    return replace(a, w=z*a.w, v=z*a.v, X=z*a.X)


def test_finite_identity_order_phase_and_support(example):
    a, b, n = example
    q, _ = shift(a, b)
    assert abs(q.sum()-(b.omega-a.omega)) < 1e-9
    np.testing.assert_array_equal(q[gate(n) == 1], 0.)
    np.testing.assert_allclose(shift(b, a)[0], -q, rtol=2e-13, atol=1e-21)
    alternate = shift(scale_mode(a, -2.+3j), scale_mode(b, 3.-.5j))[0]
    np.testing.assert_allclose(alternate, q, rtol=2e-13, atol=1e-21)
    np.testing.assert_array_equal(shift(a, a)[0], 0.)
    with pytest.raises(ValueError):
        shift(a, b, tangent=True)
    with pytest.raises(ArithmeticError):
        shift(a, replace(b, model=None))


def test_work_and_tangent(example):
    a, _, n = example
    loss, _ = work(a)
    assert abs(loss.sum()/a.omega.imag+1.) < 1e-6
    assert np.all(loss[n <= .16] == 0.)
    np.testing.assert_allclose(work(scale_mode(a, 1j-4))[0], loss, rtol=2e-13)
    j, _ = shift(a, a, tangent=True)
    eps = .001
    f = np.exp(-((n-.25)/.04)**2)
    x, y = [a.model.solve(a.omega/math.tau, np.exp(t*f), a) for t in (-eps, eps)]
    assert abs((y.omega-x.omega)/(2*eps)/(j@f)-1) < 1e-5
    with pytest.raises(ValueError):
        a.model.solve(a.omega/math.tau, np.zeros_like(n))
