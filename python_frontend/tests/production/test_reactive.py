"""Adversarial checks for the positive-real-frequency continuation."""
import json
import math

import numpy as np
import pytest

from compose_modes import continue_reactive, prepare_sfho
from compose_modes import reactive
from compose_modes.cli import main


@pytest.fixture(scope="module")
def star():
    return prepare_sfho(.55)[:2]


def test_constitutive_map_from_local_composition_equation():
    ce,cf,lapse = .13,.22,.68
    gap = 1/ce-1/cf
    for nu in (0.,1e-8,110.,1e11):
        for hz in (132.,132.-5j):
            s = -1j*math.tau*hz/lapse
            # Solve (s+nu) delta_Y=nu for a unit forced equilibrium shift.
            chi = cf-(cf-ce)*nu/(s+nu)
            da = reactive._inverse_change(hz,gap,ce/cf,lapse,nu)
            assert 1/cf+da == pytest.approx(1/chi,abs=3e-14)
            assert da.imag>=0
            if not nu:
                assert da==0.


@pytest.mark.parametrize("rate",[-1.,np.nan,np.inf,True,[[0.,1.],[1.,-1.]],
                                 [[0.,1.],[1.,True]],[[0.,1.],[.02,1.]],
                                 [[0.,1.],[0.,1.],[1.,1.]]])
def test_invalid_rate(star,rate):
    with pytest.raises(ValueError,match="rate"):
        continue_reactive(star[0],[93.,115.],inverse_gap=star[1],rate_s_inv=rate)


def test_frozen_limit(star):
    r = continue_reactive(star[0],[95.,115.],inverse_gap=star[1],rate_s_inv=0.,steps=1)
    m, = r["modes"]
    assert m["real_hz"]==pytest.approx(m["frozen_hz"],abs=1e-8)
    assert m["imag_hz"]==0.
    json.dumps(r,allow_nan=False)


def test_reaction_path_and_two_contours(star):
    bg,gap = star
    rate = [[0.,100.],[.173,100.],[bg.h_c,100.]]
    r = continue_reactive(bg,[32.,115.],inverse_gap=gap,rate_s_inv=rate)
    assert r["status"]=="LOCAL_REACTION_PATH_CHECKED" and r["reason"] is None
    assert [m["frozen_label"] for m in r["modes"]]==["g2","g1"]
    for m,ref in zip(r["modes"],[36.14016-5.915715j,103.99824-5.886307j],strict=True):
        assert complex(m["real_hz"],m["imag_hz"])==pytest.approx(ref,abs=.0002)
    for path in r["paths"]:
        for b in path["samples"][-1]["branches"]:
            assert b["work_relative_error"]<.001
            assert [c["turns"] for c in b["contour"]["checks"]]==pytest.approx([1.,1.])


def test_bad_work_and_ambiguous_contour_are_rejected(star,monkeypatch):
    original = reactive._work
    monkeypatch.setattr(reactive,"_work",lambda *a: -original(*a))
    r = continue_reactive(star[0],[95.,115.],inverse_gap=star[1],rate_s_inv=100.)
    assert r["reason"]=="damping work balance" and not r["modes"] and r["paths"]

    class Pair:
        def shoot(self,z,fraction):
            return (z-100.)**2

    with pytest.raises(ArithmeticError,match="winding"):
        reactive._circle(Pair(),100.)


def test_unresolved_is_retained(tmp_path):
    path = tmp_path/"too-fast.json"
    args = ["sfho-reactive","--density-fm3",".55","--window-hz","32","115",
            "--rate-s-inv","900","--steps","1","--output",str(path)]
    assert main(args)==1
    raw = path.read_bytes()
    r = json.loads(raw)
    assert r["status"]=="UNRESOLVED" and not r["modes"] and r["reason"]
    assert "requirements/production-reference.lock" in r["runtime"]["files"]
    assert main(args)==3 and raw==path.read_bytes()


def test_temperature_cli(tmp_path):
    path = tmp_path/"murca.json"
    assert main(["sfho-reactive","--density-fm3",".55","--window-hz","95","115",
                 "--murca-kbt-infinity-mev",".5","--steps","1","--output",str(path)])==0
    r = json.loads(path.read_bytes())
    assert r["rate_sha256"]==r["rate_model"]["rate_sha256"]
    assert r["modes"][0]["imag_hz"]==pytest.approx(-6.839e-5,rel=.0002)
    assert r["source_model"]["inputs_sha256"]==r["rate_model"]["inputs_sha256"]
