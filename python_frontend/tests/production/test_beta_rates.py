"""SFHo entropy, Urca slope, proper-time normalization and rejection paths."""
import json

import numpy as np
import pytest
from scipy.integrate import quad

from compose_eos.artifact import digest
from compose_eos.rkte_lagrangian_star import ME
from compose_eos.rkte_nc_transport import mu_spectrum
from compose_eos.rkte_spectral_urca import phase_density
from compose_modes.beta_rates import _mass_curve, sfho_beta_rates, sfho_modified_urca
from compose_modes.frozen_eos import prepare_sfho


@pytest.fixture(scope="module")
def bg():
    return prepare_sfho(.55)[0]


def test_fixed_density_generator_and_core_gate(bg):
    ns = np.array([.16, .18, .2, .35, .55])
    ys = bg.eos.base.Y(np.log(ns))
    samples = np.column_stack([ns, ys, np.arange(1., 6.)])
    rows, meta = sfho_beta_rates(bg, samples)
    assert meta["samples_sha256"] == digest(samples.tolist())
    assert rows[0] == [bg.surface_h, 0.] and rows[-1][0] == bg.h_c
    assert np.all(np.diff(np.array(rows)[:, 0]) > 0)
    for (n, y, slope), gate in zip(samples, [0., .5, 1., 1., 1.], strict=True):
        # RKTE stores the negative affinity. Differentiate the restoring
        # generator directly at fixed n rather than reusing H.
        step = 1.e-7
        left, right = (bg.eos.base.scalar(n, 0., y+d)[3] for d in (-step, step))
        measured = gate*slope*(right-left)/(2*step*n)
        h = bg.eos.enthalpy_at_density(float(n))
        assert dict(rows)[h] == pytest.approx(measured, rel=1e-9)
    json.dumps(meta, allow_nan=False)


def test_baryon_entropy_against_effective_mass_anchors(bg):
    # INTERNAL06, n and p Dirac masses at 1 MeV interpolated to cold
    # Y_beta by PCHIP. See BETA_RATES.md for source identity and extraction.
    n = [.33113112, .63095734, 1.]
    mn = _mass_curve(bg.eos, None)(np.log(n))
    assert mn == pytest.approx([558.77469518, 391.74760757, 284.02332618], rel=3e-5)
    assert mn - 1.29334 == pytest.approx([557.48136282, 390.45427335, 282.72999458],
                                         rel=3e-5)


def test_spectral_net_derivative_and_time_frame(bg):
    # Independent energy quadrature of decay minus capture. At balance the
    # derivatives of the DOS and kinematic prefactor multiply zero net flux.
    n = .33113112
    h = bg.eos.enthalpy_at_density(n)
    kbT = .5*np.exp(-bg.state_at_enthalpy(h)["Phi"])
    y = float(bg.eos.base.Y(np.log(n)))
    mn = float(_mass_curve(bg.eos, None)(np.log(n)))
    H = bg.eos.base.scalar(n, 0., y+1e-6)[3]*1e6
    step = 1e-4*kbT

    def integrand(energy):
        def emission(sign):
            return mu_spectrum(n, kbT, y, y, [mn, mn-1.29334], ME,
                               step, energy, sign, proton=False)[0]

        return (emission(1)-emission(-1))*phase_density(energy)/step

    measured = quad(integrand, 0., 80*kbT, epsabs=0., epsrel=1.e-9)[0]*H/n
    rows, meta = sfho_modified_urca(bg, kbt_infinity_mev=.5)
    assert dict(rows)[h] == pytest.approx(measured, rel=1.e-8, abs=0.)
    assert meta["frame"] == "proper_time"
    assert meta["rate_sha256"] == digest(rows)
    assert 0 < meta["max_kbt_over_kinetic_fermi"] < .1
    assert meta["min_direct_deficit_mev"] > 0
    assert meta["peak_s_inv"] == pytest.approx(.023293601, rel=1.e-6)
    json.dumps(meta, allow_nan=False)


def test_sixth_power_and_cold_limit(bg):
    arrays = [np.array(sfho_modified_urca(bg, kbt_infinity_mev=t)[0])
              for t in (0., .25, .5)]
    assert np.all(arrays[0][:, 1] == 0)
    assert np.all(arrays[2][:, 1] == arrays[1][:, 1]*64)
    assert np.all(arrays[2][:2, 1] == 0) and np.all(arrays[2][2:, 1] > 0)


def test_bad_slopes_and_incompatible_samples(bg):
    n = np.array([.16, .3, .55])
    samples = np.column_stack([n, bg.eos.base.Y(np.log(n)), np.ones_like(n)])
    for sample in (samples[1:], samples[:-1], samples[::-1], samples[:, :2],
                   samples.astype(complex), np.repeat(samples, 2, axis=0)):
        with pytest.raises(ValueError):
            sfho_beta_rates(bg, sample)
    for column, value in ((0, -.1), (1, .1), (2, True), (2, -.1),
                          (2, np.inf), (2, np.nan), (2, 1.e308)):
        bad = samples.tolist()
        bad[1][column] = value
        with pytest.raises(ValueError):
            sfho_beta_rates(bg, bad)


def test_rejects_changed_entropy_before_parsing(bg, tmp_path):
    (tmp_path/"sfho_slices.npy").write_bytes(b"incorrect entropy table")
    with pytest.raises(ValueError, match="SHA-256"):
        sfho_modified_urca(bg, kbt_infinity_mev=.5, source_dir=tmp_path)


@pytest.mark.parametrize("temp", [-.3, 2., np.inf, np.nan, True, 1j])
def test_invalid_or_hot_source(bg, temp):
    with pytest.raises(ValueError):
        sfho_modified_urca(bg, kbt_infinity_mev=temp)
