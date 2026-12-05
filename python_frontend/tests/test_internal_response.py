"""Physics acceptance for the fractional-density beta-imbalance convention."""
import numpy as np
import pytest
from compose_eos.internal_response import passive_response, geometric_response


def test_one_channel_analytic_density_factor_and_lapse():
    s = np.array([0, 1j, 2 + 3j, 1e12])
    r = passive_response([[8.0]], [[0.5]], [3.0], .4, s, 12., lapse=.8)
    expected = 12 - .4 * 9 * .5 / (s / .8 + 4)
    np.testing.assert_allclose(r['K'], expected, rtol=1e-14, atol=1e-14)
    assert r['K_equilibrium'] == pytest.approx(12 - .4 * 9 / 8)
    assert r['rates_at_infinity'][0] == pytest.approx(3.2)


def test_original_and_spectral_noncommuting_operators():
    H = np.array([[9., 2.], [2., 3.]])
    M = np.array([[.8, -.1], [-.1, .04]])
    d = np.array([5., -2.])
    s = np.r_[0, np.logspace(-8, 8, 101) * (1 + 2j)]
    r = passive_response(H, M, d, .32, s, 30.)
    np.testing.assert_allclose(r['relaxation_original'], r['relaxation_spectral'], rtol=3e-13, atol=1e-14)
    assert np.all(r['residues'] >= 0)
    assert np.all(r['viscosity_kernel_local'].real >= 0)
    assert sum(r['residues']) == pytest.approx(r['K_frozen'] - r['K_equilibrium'])


def test_coordinate_covariance():
    H = np.array([[9., 2.], [2., 3.]])
    M = np.array([[.8, -.1], [-.1, .04]])
    d = np.array([5., -2.])
    A = np.array([[2., .3], [-.2, .7]])
    inverse = np.linalg.inv(A)
    # x=A*y: H_y=A^T H A, d_y=A^T d, M_y=A^-1 M A^-T.
    a = passive_response(H, M, d, .32, 1 + 2j, 30.)
    b = passive_response(A.T @ H @ A, inverse @ M @ inverse.T, A.T @ d, .32, 1 + 2j, 30.)
    np.testing.assert_allclose(a['K'], b['K'], rtol=2e-14)
    np.testing.assert_allclose(a['rates_local'], b['rates_local'], rtol=3e-14)


def test_constrained_du_modulus_and_rank_one_static_limit():
    H = np.array([[9., 2.], [2., 3.]])
    Mdu = np.diag([2., 0.])
    d = np.array([5., -2.])
    r = passive_response(H, Mdu, d, .32, [0, 1j], 30., du_mobility=Mdu)
    expected = 30 - .32 * 25 / 9
    assert r['K_DU'] == pytest.approx(expected)
    assert r['K_zero'] == pytest.approx(expected)
    assert r['K_zero'] > r['K_equilibrium']
    assert len(r['rates_local']) == 1
    np.testing.assert_allclose(r['K_original'], r['K'], rtol=2e-14)


def test_fast_du_intermediate_plateau():
    H = np.array([[9., 2.], [2., 3.]])
    Mdu = np.diag([1e8, 0.])
    Mslow = np.diag([0., 1e-8])
    r = passive_response(H, Mdu + Mslow, [5., -2.], .32, 1j, 30., du_mobility=Mdu, rank_rtol=0)
    assert abs(r['K'] - r['K_DU']) < 1e-6


def test_inactive_muon_is_removed_not_thermally_equilibrated():
    masked = passive_response([[8., np.nan], [np.nan, np.inf]],
                              [[.5, 0], [0, 0]], [3., np.nan], .4, 2j, 12., active=[True, False])
    physical = passive_response(8., .5, [3.], .4, 2j, 12.)
    np.testing.assert_allclose(masked['K'], physical['K'])
    assert masked['active_indices'].tolist() == [0]


def test_zero_mobility_and_explicit_geometric_time():
    a = passive_response(8., 0., [3.], .4, [0., 2j], 12.)
    np.testing.assert_array_equal(a['K'], [12., 12.])
    assert a['K_zero'] == 12.
    b = geometric_response(8., .5, [3.], .4, 1j / 299792.458, 12., lapse=.7)
    c = passive_response(8., .5, [3.], .4, 1j, 12., lapse=.7)
    np.testing.assert_allclose(b['K'], c['K'])


@pytest.mark.parametrize('H,M', [([[-1]], [[1]]), ([[1]], [[-1]]), ([[1, .2], [0, 1]], np.eye(2))])
def test_nonpassive_inputs_rejected(H, M):
    with pytest.raises(ValueError):
        passive_response(H, M, np.ones(len(H)), 1., 1j, 3.)


def test_pole_is_explicit_and_rank_truncation_is_reported():
    with pytest.raises(ValueError, match='pole'):
        passive_response(8., .5, [3.], .4, -4., 12.)
    r = passive_response(np.eye(2), np.diag([1., 1e-20]), [1., 1.], 1., 1j, 5.)
    assert r['mobility_diagnostics']['discarded_positive_eigenvalues'].tolist() == [1e-20]
    assert r['K_zero'] == 4.
    assert r['K_equilibrium'] == 3.
