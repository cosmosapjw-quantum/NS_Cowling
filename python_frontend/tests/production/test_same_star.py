"""Numerical and adversarial checks for the local SFHo comparison."""
from copy import deepcopy
import json
import math
from pathlib import Path

import numpy as np
import pytest

from compose_modes import same_star as ss


@pytest.fixture(scope="module")
def star():
    bg, gap, meta = ss.prepare_sfho(.55)
    eos = ss._SFHo(bg, gap, meta)
    b = ss.solve_background(eos, central_h=bg.h_c)
    assert abs(b.radius_km/bg.radius_km-1) < 2e-7
    assert abs(b.mass_geom_km/bg.mass_geom_km-1) < 2e-7
    return b


def records():
    root = Path(__file__).resolve().parents[3]
    path = root/"artifacts/production/continuation_20261226/same_star.json"
    return json.loads(path.read_bytes())["results"]


def test_sfho_surface_exponent(star):
    op = ss.PolarOperator(star, "frozen_composition", 2)
    omega = math.tau*(1948.-1j)
    terms = []
    for h in [2e-7, 1e-7]:
        q = star.state_at_enthalpy(h)
        frame, _ = ss._surface(op, omega, h)
        assert q.chi_eq == q.chi_frozen
        assert q.chi_eq/h == pytest.approx(1/3, rel=2e-7)
        H = q.epsilon+q.pressure
        terms.append((H, H*frame[3]))
    assert terms[0][0]/terms[1][0] == pytest.approx(8., rel=1e-6)
    np.testing.assert_allclose(terms[0][1], 16*terms[1][1], rtol=1e-4, atol=0)
    with pytest.raises(ArithmeticError, match="outside"):
        ss._surface(op, omega, star.eos.breaks[0])


def test_q_chart_against_ld(star):
    op = ss.PolarOperator(star, "frozen_composition", 2)
    w = .37-.002j
    state = star.state_at_enthalpy(.18)
    hratio = (state.epsilon+state.pressure)*op.R**2/op.Hc
    basis = np.diag([1., 1., 1., hratio])
    ref = np.linalg.solve(basis, op.matrix(state, w*ss.C_KM/op.R) @ basis)
    ref[3, 3] += state.dPhi_dr*(1+1/state.chi_eq)
    ref *= state.h*(1-state.h/star.central_h)/state.dPhi_dr
    np.testing.assert_allclose(ss._matrix(op, state, w), ref, rtol=3e-13, atol=1e-13)


def test_count_and_empty_control(star):
    disk = ss._Disk(star, "equilibrated", **ss._CONTROLS[0])
    p = disk.locate(1948., 30.)
    assert p["frequency_hz"] == pytest.approx(1948.13444, abs=.001)
    assert p["omega_imag_rad_s"] == pytest.approx(-5.63798, abs=.0001)
    assert disk.locate(105., 3., empty=True)["count"] == 0
    with pytest.raises(ArithmeticError, match="disk count"):
        disk.locate(105., 3.)


def test_paired_receipts():
    for closure, report in records().items():
        assert report["status"] == "LOCAL_FREQUENCIES_CHECKED"
        assert report["comparisons"].keys() == ss._DISKS[closure].keys()
        for label, result in report["comparisons"].items():
            assert result == ss._assess(report["levels"], label)
            if label.startswith("g"):
                assert result["rate_status"] == "UNRESOLVED"
                assert result["amplitude_time_s"] is result["omega_imag_rad_s"] is None
            else:
                assert result["omega_imag_rad_s"] < 0
        if closure == "equilibrated":
            for level in report["levels"]:
                assert {k: v["count"] for k, v in level["equilibrated_controls"].items()} == {
                    "g1": 0, "g2": 0}


def test_refuse_ambiguous_results():
    levels = records()["frozen_composition"]["levels"]
    for key, value in (("count", 2), ("frequency_hz", 2400.), ("svd_relative", 1.),
                       ("outgoing_mismatch", math.nan), ("roundoff_indicator_hz", -1.)):
        changed = deepcopy(levels)
        changed[1]["poles"]["f"][key] = value
        with pytest.raises(ArithmeticError):
            ss._assess(changed, "f")
    levels[2]["poles"]["f"]["kinetic_overlap"]["p1"] = .995
    with pytest.raises(ArithmeticError, match="ambiguous"):
        ss._assess(levels, "f")
    with pytest.raises(ValueError, match="equilibrated"):
        ss.compare_sfho_poles("finite_rate")


def test_failure_retains_evidence(monkeypatch):
    def fail(i, closure):
        if i:
            raise ArithmeticError("lost contour")
        return {"trial": True}
    monkeypatch.setattr(ss, "_level", fail)
    check = ss.compare_sfho_poles("equilibrated")
    assert check["status"] == "UNRESOLVED"
    assert check["reason"] == "lost contour"
    assert check["levels"] == [{"trial": True}]
    assert not check["comparisons"]
