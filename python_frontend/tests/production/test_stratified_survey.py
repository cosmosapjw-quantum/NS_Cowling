"""Pressure reference, neutral limit, scaling, invalid responses and refinement."""
import json
from pathlib import Path

import numpy as np
import pytest

from compose_eos.stellar_cowling_tov_native import solve_background_native
from compose_modes import survey_stratified
from compose_modes import stratified
from validation.reference import frozen_pressure
from validation.reference.check_survey import EnergyPolytrope,TOV


DOCS = Path(__file__).resolve().parents[3]/"docs"/"production"
REFERENCE = json.loads((DOCS/"frozen_pressure_20261226.json").read_bytes())


@pytest.fixture(scope="module")
def star():
    return solve_background_native(EnergyPolytrope(), REFERENCE["hc"], **TOV)


def frequencies(receipt):
    json.dumps(receipt,allow_nan=False)
    assert receipt["status"] == "FINITE_WINDOW_EVALUATED"
    assert receipt["completeness"] == "NOT_CERTIFIED"
    assert all(q["matching"] < 1e-7 and q["order"] is None for q in receipt["modes"])
    return np.array([q["frequency_hz"] for q in receipt["modes"]])


def test_independent_pressure_equation(star):
    saved = [q["frequency_hz"] for q in REFERENCE["modes"]]
    rerun = [q["frequency_hz"] for q in frozen_pressure.benchmark()["modes"]]
    np.testing.assert_allclose(rerun,saved,rtol=1e-8,atol=1e-6)
    result = survey_stratified(star,(40.,200.),inverse_gap=2.,step_hz=2.)
    np.testing.assert_allclose(frequencies(result),rerun,rtol=0,atol=.0001)
    assert all(q["identity"] == "BUOYANCY_CANDIDATE" for q in result["modes"])
    assert 241 < result["scans"][-1]["peak_buoyancy_hz"] < 242


def test_barotropic_limit(star):
    ref = json.loads((DOCS/"multipole_reference_20261226.json").read_bytes())
    expected = [q["frequency_hz"] for q in ref["multipoles"]["2"][-1]["modes"][:3]]
    result = survey_stratified(star,(40.,2300.),inverse_gap=0.,step_hz=20.)
    np.testing.assert_allclose(frequencies(result),expected,rtol=0,atol=.001)
    assert result["scans"][-1]["peak_buoyancy_hz"] == 0
    assert all(m["identity"]=="UNASSIGNED" for m in result["modes"])


def test_frozen_response_scaling_and_azimuthal_degeneracy(star):
    a = frequencies(survey_stratified(star,(40.,200.),inverse_gap=2.,m=-2,step_hz=2.))
    table = [[0.,.5],[.1,.5],[.15,.5]]
    b = frequencies(survey_stratified(star,(20.,100.),inverse_gap=table,m=2,step_hz=1.))
    np.testing.assert_allclose(a,2*b,rtol=.006,atol=0)
    varied = [[0.,.5],[.1,1.5],[.15,1.5]]
    c = frequencies(survey_stratified(star,(20.,100.),inverse_gap=varied,m=2,step_hz=1.))
    assert c.size and not np.array_equal(c,b)


@pytest.mark.parametrize("gap",[-.01,True,10.,float("nan"),[[.01,1],[.2,1]],
                                [[0,0],[.1,1]],[[0,1],[.1,-1],[.2,1]],[[.2,0],[0,0]]])
def test_reject_invalid_response(star,gap):
    with pytest.raises(ValueError):
        survey_stratified(star,(40.,100.),inverse_gap=gap)


def test_underresolved_scan_is_diagnostic_only(star):
    result = survey_stratified(star,(40.,200.),inverse_gap=2.,step_hz=40.)
    assert result["status"] == "UNRESOLVED" and not result["modes"]
    assert len(result["scans"]) == 2
    with pytest.raises(ValueError):
        survey_stratified(star,(40.,200.),inverse_gap=2.,step_hz=.001)


def test_failure_preserved(star,monkeypatch):
    def failed(*args):
        raise ArithmeticError("injected integration fault")
    monkeypatch.setattr(stratified,"_scan",failed)
    result = survey_stratified(star,(40.,100.),inverse_gap=2.)
    assert result["reason"] == "injected integration fault"
    assert result["status"] == "UNRESOLVED" and not result["modes"]


def test_acausal_spike_between_both_grids(star):
    h = .0612345678
    spike = [[0.,1.],[h-1.e-10,1.],[h,200.],[h+1.e-10,1.],[.15,1.]]
    with pytest.raises(ValueError,match="causal"):
        survey_stratified(star,(40.,200.),inverse_gap=spike)
