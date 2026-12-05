import numpy as np
import pytest
from compose_eos.independent_reference import IndependentReference


def test_smooth_reference_and_tidal_normalization(tmp_path):
    reference = IndependentReference(tmp_path)
    n = np.geomspace(1e-12, 2., 2000)
    p = 300 * n*n
    e = 914 * n + p
    r = reference.solve(p, e, 100.)
    assert 1 < r['mass_msun'] < 3
    assert 5 < r['radius_km'] < 30
    assert 0 < r['k2_cutoff'] < .2
    assert r['Lambda_cutoff'] * r['compactness']**5 == pytest.approx(2*r['k2_cutoff']/3, abs=1e-12)
    refined = reference.solve(p, e, 100., step_limit=.005)
    assert abs(refined['mass_msun']/r['mass_msun'] - 1) < 1e-6
    assert abs(refined['radius_km']/r['radius_km'] - 1) < 1e-6


def test_invalid_table_rejected_before_native_call(tmp_path):
    reference = IndependentReference(tmp_path)
    with pytest.raises(ValueError):
        reference.solve([1, 1, 2, 3], [2, 3, 4, 5], 1.5)
    with pytest.raises(ValueError):
        reference.solve([0, 1, 2], [1, 2, 3], 1.5)
