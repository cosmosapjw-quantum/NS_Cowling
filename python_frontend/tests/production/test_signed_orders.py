"""Signed Cowling order, profile continuation and adversarial checks."""
import json
from copy import deepcopy

import numpy as np
import pytest

from compose_eos.stellar_cowling_tov_native import solve_background_native
from compose_modes import (buoyancy, identify_stratified,
                           survey_sfho, track_stratified)
from compose_modes.cli import main
from compose_modes.frozen_eos import load_sfho_response
from compose_modes.sfho_spectrum import _compare
from validation.reference.check_survey import EnergyPolytrope, TOV


@pytest.fixture(scope="module")
def star():
    return solve_background_native(EnergyPolytrope(),.1273485333381812,**TOV)


def test_joint_window_and_partial_orders(star):
    r = identify_stratified(star,(40.,2200.),inverse_gap=2.,step_hz=2.2)
    assert r["status"]=="SIGNED_WINDOW_CHECKED" and r["completeness"]=="NOT_CERTIFIED"
    assert [v["signed_order"] for v in r["modes"]]==list(range(-7,3))
    assert [v["label"] for v in r["modes"]][-4:]==["g1","f","p1","p2"]
    assert all(v["p_nodes"]-v["g_nodes"]==v["signed_order"] for v in r["modes"])
    assert all(v["refinement_overlap"]>.999 for v in r["modes"])
    assert all(q["gram_defect"]<.001 for q in r["levels"])
    partial = identify_stratified(star,(46.,68.),inverse_gap=2.,step_hz=1.)
    assert [v["label"] for v in partial["modes"]]==["g6","g5","g4"]
    assert not any("profile" in v for v in partial["modes"])
    json.dumps(r,allow_nan=False)


def test_high_ell_acoustic(star):
    r = identify_stratified(star,(8500.,9800.),ell=20,m=-20,inverse_gap=0.,step_hz=125.)
    assert [q["label"] for q in r["modes"]]==["p8","p9"]


def test_identical_omission_on_both_grids(star,monkeypatch):
    real = buoyancy.survey_stratified
    def flawed(*a,**kw):
        r = real(*a,**kw)
        for level in r["scans"]:
            del level["trials"][1:3]
        del r["modes"][1:3]
        return r
    monkeypatch.setattr(buoyancy,"survey_stratified",flawed)
    r = identify_stratified(star,(40.,200.),inverse_gap=2.,step_hz=2.)
    assert r["status"]=="UNRESOLVED" and not r["modes"]
    assert "missed roots" in r["reason"]


def test_oriented_crossings_and_invalid_nodes():
    trace = np.array([[1.,1.],[0.,1.],[-1.,1.],[-1.,2.],[1.,1.]])
    assert buoyancy._order(trace)==buoyancy._order(-trace)==(1,1)
    with pytest.raises(ArithmeticError):
        buoyancy._order(np.array([[1.,1.],[-1.,-1.]]))


def test_crossed_profiles_cannot_force_signed_labels():
    u = dict(label="g1",frequency_hz=100.,shift_hz=1e-6,profile=[1.,0.])
    v = dict(label="g2",frequency_hz=90.,shift_hz=1e-6,profile=[0.,1.])
    a = dict(modes=[u,v],comparison_space="same")
    b = deepcopy(a)
    b["modes"][0]["profile"],b["modes"][1]["profile"] = [0.,1.],[1.,0.]
    assert "PROFILE_AND_SIGNED_ORDER_DISAGREE" in buoyancy._pair(a,b,2,.9,.06,.2)["issues"]
    assert buoyancy._pair(a,dict(a,modes=[u]),2,.9,.06,.2)["issues"]


def test_relabeling_a_fixed_star_is_not_a_path(star):
    r = track_stratified([(t,star,2.) for t in (1.,2.,3.)],(99.,170.),step_hz=5.)
    assert r["status"]=="UNRESOLVED" and not r["branches"]
    assert "repeated" in r["reason"]


def test_sfho_profile_path_and_cli(tmp_path):
    out = tmp_path/"path.json"
    argv = ["sfho","--density-fm3",".35",".354",".358","--window-hz","32","160",
            "--step-hz","1","--output",str(out)]
    assert main(argv)==0
    r = json.loads(out.read_bytes())
    assert r["status"]=="LOCAL_PATH_CHECKED"
    assert [v["label"] for v in r["branches"]]==["g2","g1"]
    assert min(v["min_overlap"] for v in r["branches"])>.9
    assert len(r["edges"])==3
    assert len({q["state_sha256"] for q in r["samples"]})==3
    for q,m in zip(r["samples"],r["source_models"]):
        assert m["response_sha256"]==q["survey"]["response_sha256"]
        assert all("profile" not in v for v in q["modes"])
    assert main(argv)==3


def test_thermodynamic_inversion():
    eos = load_sfho_response()
    hs = np.r_[np.geomspace(3e-8,.25,171),eos.hnodes[:80]]
    expected = [eos.state_at_enthalpy(float(h))["cs2_over_c2"] for h in hs]
    np.testing.assert_allclose(eos.sound_speed2_grid(hs),expected,atol=1e-11,rtol=2e-8)
    with pytest.raises(ValueError):
        eos.sound_speed2_grid([0.])


def test_drift_above_target_even_with_good_final_step():
    rows = [dict(status="SIGNED_WINDOW_CHECKED",modes=[
             dict(label="p2",signed_order=2,p_nodes=2,g_nodes=0,frequency_hz=f,shift_hz=.001)])
            for f in [6322.40,6322.48,6322.49]]
    sensitivity,reason = _compare(rows,1e-5,.001)
    assert reason and not sensitivity[0]["within_target"]
    rows[0]["modes"][0]["signed_order"]=1
    assert not _compare(rows,1e-5,.001)[0]


@pytest.mark.parametrize("ds",[[],[.35,.36],[.35,.35,.37],[.4,.6,.45],[True]])
def test_invalid_sequence(ds):
    with pytest.raises(ValueError):
        survey_sfho(ds,(40.,200.))
