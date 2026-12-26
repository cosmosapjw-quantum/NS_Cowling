"""SFHo source guard, independent thermodynamic paths and pressure shots."""
import json

import numpy as np
import pytest
from validation.reference.sfho_pressure import pressure_mismatch

from compose_eos.rkte_lagrangian_star import MSKM, star
from compose_modes.frozen_eos import load_sfho_response, prepare_sfho
from compose_modes.stratified import survey_stratified


@pytest.fixture(scope="module")
def model():
    return prepare_sfho(.35)


def test_beta_and_frozen_pressure_derivatives(model):
    bg,gap,meta = model
    eos = bg.eos
    assert len(meta["inputs_sha256"]) == 2
    assert meta["muons"] is False and meta["entropy_kB"] == 0.
    assert gap[0][1] == 0. and gap[-1][0] > bg.h_start
    assert all(b[0] > a[0] for a,b in zip(gap,gap[1:]))
    json.dumps(meta,allow_nan=False)
    for n in [1e-8,.001,.03,.0834,.119,.133,.16,.179,.24,.32,.42,.52]:
        state = eos.state_at_enthalpy(eos.enthalpy_at_density(n))
        assert state["n"] == pytest.approx(n,rel=1e-10,abs=0.)
        ce,cf = eos.response(n)
        assert ce == pytest.approx(state["cs2_over_c2"],abs=1e-10)
        assert (ce == cf) == (n <= .08)
        y = eos.base.scalar(n,0.)[-1]
        for expected,fraction in [(ce,None),(cf,y)]:
            left,right = n*(1-1e-5),n*(1+1e-5)
            em,pm,*_ = eos.base.scalar(left,0.,fraction)
            ep,pp,*_ = eos.base.scalar(right,0.,fraction)
            assert (pp-pm)/(right*ep-left*em) == pytest.approx(expected,abs=1e-9,rel=0.)


def test_different_tov_coordinate_and_integrator():
    bg,_,_ = prepare_sfho(.55)
    cut = bg.eos.state_at_enthalpy(bg.surface_h)["p"]
    ref = star(bg.eos.base,.55,lambda a:0.,pstop=cut,nprofile=17,max_step=.04,rtol=5e-10)
    # Compare geometric masses, since RKTE and TOV use different solar units.
    assert abs(bg.mass_geom_km-ref["M"]*MSKM) < 2.e-6
    assert abs(bg.radius_km-ref["R"]) < 2.e-6


def test_wrong_pin_rejected_before_parsing(tmp_path):
    (tmp_path/"beta_slices.json").write_bytes(b"missing columns")
    with pytest.raises(ValueError,match="SHA-256"):
        load_sfho_response(tmp_path)


@pytest.mark.parametrize("density", [0.,.08,1.9,3.,None,True,float("nan")])
def test_unusable_inputs(density):
    with pytest.raises(ValueError):
        prepare_sfho(density)


@pytest.mark.parametrize("controls", [{"response_points":True},{"native_samples":64},
                                       {"surface_h":.15}])
def test_invalid_controls(controls):
    with pytest.raises(ValueError):
        prepare_sfho(.35,**controls)


def test_sfho_survey_refinement_and_independent_pressure_shots(model):
    frequencies = []
    for bg,gap,meta in [model, prepare_sfho(.35,response_points=1025,native_samples=8193)]:
        result = survey_stratified(bg,(40.,400.),inverse_gap=gap,step_hz=2.)
        assert result["status"] == "FINITE_WINDOW_EVALUATED"
        assert result["response_sha256"] == meta["response_sha256"]
        assert all(m["identity"] == "BUOYANCY_CANDIDATE" for m in result["modes"])
        frequencies.append([m["frequency_hz"] for m in result["modes"]])
    np.testing.assert_allclose(frequencies[0],[45.627505,123.733482],rtol=0,atol=.003)
    np.testing.assert_allclose(*frequencies,rtol=0,atol=.002)
    for f in frequencies[0]:
        assert pressure_mismatch(model[0],f-.01)*pressure_mismatch(model[0],f+.01) < 0.
