"""Reference-only multipole checks with independent discrete counts and physical limits."""
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

from validation.reference import extended_multipoles as ext

ROOT = Path(__file__).resolve().parents[3]
REF = ROOT / "validation/reference"
RECEIPT = ROOT / "docs/production/multipole_reference_20261226.json"


@pytest.fixture(scope="module")
def star():
    return ext.ref.compactness_background(ext.ref.energy_eos(), .1, hcut=3e-8)


@pytest.mark.parametrize("ell", ext.DEGREES)
def test_mesh_and_stored_replay(star, ell):
    saved = json.loads(RECEIPT.read_bytes())
    assert saved["controls"]["degrees"] == list(ext.DEGREES)
    for name in ("independent_cowling.py", "extended_multipoles.py"):
        assert saved["source_sha256"][name] == hashlib.sha256((REF/name).read_bytes()).hexdigest()
    assert saved["background"]["hc"] == pytest.approx(star.hc, rel=1e-10)
    assert saved["background"]["surface_h"] == star.hcut
    runs = saved["multipoles"][str(ell)]
    assert [r["cells"] for r in runs] == list(ext.MESHES)
    previous = None
    for r in runs:
        fresh = ext.spectrum(star, ell, r["cells"], max_order=8)
        assert r["ell"] == ell and r["surface_inertia"] > 0
        assert fresh["inertia_counts"] == r["inertia_counts"] == list(range(10))
        assert len(r["modes"]) == len(fresh["modes"]) == 9
        freqs = np.array([m["frequency_hz"] for m in fresh["modes"]])
        assert np.all(np.diff(freqs) > 0)
        for j, (m, now) in enumerate(zip(r["modes"], fresh["modes"])):
            assert m["label"] == ("f" if j == 0 else f"p{j}")
            assert m["order"] == m["W_nodes"] == m["V_nodes"] == j
            assert now["scaled_matrix_residual"] < 1e-7
            assert m["frequency_hz"] == pytest.approx(now["frequency_hz"], rel=2e-8)
            assert m["sigma_bar"]*saved["background"]["Hz_per_sigma"] == pytest.approx(
                m["frequency_hz"], rel=1e-13)
        if previous is not None:
            differences = np.abs(freqs-previous)
            if r["cells"] == ext.MESHES[-1]:
                assert np.max(differences) < .01
                assert np.all(differences < coarse_change+1e-5)
            coarse_change = differences
        previous = freqs


def test_f_p1_p2_rounded_zero_pressure_benchmarks():
    table = json.loads((REF/"yoshida_kojima_1997.json").read_bytes())
    for example in table["rows"]:
        bg = ext.ref.compactness_background(ext.ref.energy_eos(), example["C"], hcut=0.)
        result = ext.spectrum(bg, 2, 256, max_order=2)
        assert result["surface_inertia"] == 0.
        for mode in result["modes"]:
            assert mode["sigma_bar"] == pytest.approx(
                example["cowling"][mode["label"]], abs=table["sanity_abs_tol"])


@pytest.mark.parametrize("ell", [2, 3, 8, 20])
def test_incompressible_cowling_newtonian_limit(ell):
    errors = []
    for compactness in (1e-3, 1e-4, 1e-5):
        e, hc = ext.ref.constant_eos(compactness)
        bg = ext.ref.radial_background(e, hc, rtol=2e-12, atol=2e-15)
        m = ext.spectrum(bg, ell, 128, max_order=0)["modes"][0]
        errors.append(abs(m["sigma_bar"]/math.sqrt(ell)-1))
        with pytest.raises(ValueError, match="incompressibility"):
            ext.spectrum(bg, ell, 128, max_order=1)
    assert errors[0] > errors[1] > errors[2]
    assert errors[-1] < 6e-6


def test_overtone_request_not_limited_by_saved_examples(star):
    result = ext.spectrum(star, 4, 1024, max_order=12)
    assert result["modes"][-1]["W_nodes"] == 12
    assert result["modes"][-1]["V_nodes"] == 12
    assert result["inertia_counts"][-1] == 13


@pytest.mark.parametrize("ell,cells,n", [(0,128,1), (1,128,1), (21,128,1), (2.0,128,1),
                                         (2,8,1), (2,128,-1), (2,128,True), (2,128,16)])
def test_scope_rejections(star, ell, cells, n):
    with pytest.raises(ValueError):
        ext.spectrum(star, ell, cells, max_order=n)


def test_discrete_index_rejects_skipped_root(monkeypatch, star):
    eigensolve = ext.eigsh

    def skip_lowest(*args, k, **kwargs):
        e, v = eigensolve(*args, k=k+1, **kwargs)
        valid = np.argsort(e)[1:]
        return e[valid], v[:, valid]

    monkeypatch.setattr(ext, "eigsh", skip_lowest)
    with pytest.raises(ArithmeticError, match="eigenpair index mismatch"):
        ext.spectrum(star, 3, 128, max_order=3)
