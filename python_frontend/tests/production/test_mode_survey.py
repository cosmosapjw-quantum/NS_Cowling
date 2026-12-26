"""Public finite-window API, including partial spectra and withheld identities."""
import json
from pathlib import Path

import pytest

from compose_eos.stellar_cowling_tov_native import solve_background_native, solve_tov_contract
from compose_modes import cowling_spectrum, survey_cowling
from test_native_source_state import load, NCS
from validation.reference.check_survey import EnergyPolytrope, TOV

RECEIPT = Path(__file__).resolve().parents[3] / "docs/production/multipole_reference_20261226.json"
HIGH = dict(window_hz=(8500., 9800.), ell=20, step_hz=125.)


@pytest.fixture(scope="module")
def smooth():
    hc = json.loads(RECEIPT.read_bytes())["background"]["hc"]
    return solve_background_native(EnergyPolytrope(), hc, **TOV)


@pytest.fixture(scope="module")
def sharp():
    eos, _ = load("M2")
    return solve_tov_contract(eos, .55*NCS["M2"], surface_h=3e-8, native_samples=4097,
                              rtol=2e-10, atol=2e-12, max_step_h=.001)


def test_partial_spectrum_high_order_and_m_degeneracy(smooth):
    # Starting above the f mode must not renumber the acoustic orders.
    kept = survey_cowling(smooth, **HIGH, m=-20, keep_profiles=True)
    small = survey_cowling(smooth, **HIGH, m=20)
    target = json.loads(RECEIPT.read_bytes())["multipoles"]["20"][-1]["modes"][8]
    for result in (kept, small):
        json.dumps(result, allow_nan=False)
        assert result["status"] == "FINITE_WINDOW_EVALUATED"
        assert result["frequency_unit"] == "Hz"
        assert result["completeness"] == "NOT_CERTIFIED"
        assert result["azimuthal_degeneracy"] == 41
        assert [m["label"] for m in result["modes"]] == ["p8", "p9"]
        assert result["modes"][0]["frequency_hz"] == pytest.approx(target["frequency_hz"], abs=.01)
        for n, mode in enumerate(result["modes"], start=8):
            assert mode["order"] == n
            assert [c["points"] for c in mode["checks"]] == [180, 360, 720]
            for check in mode["checks"]:
                assert check["signature"]["W_total"] == check["signature"]["V_total"] == n
                assert check["kinetic_geom_km3"] > 0
                assert max(check[k] for k in ("matching", "join", "surface")) <= 1e-5
                assert ("profile" in check) == (result is kept and check["points"] == 720)
    for a, b in zip(kept["modes"], small["modes"]):
        assert a["frequency_hz"] == pytest.approx(b["frequency_hz"], abs=1e-6)
        profile = a["checks"][-1]["profile"]
        assert profile[0]["r_km"] < profile[-1]["r_km"]
        assert profile[-1]["h"] == pytest.approx(smooth.surface_h)


@pytest.mark.parametrize("law, hz", [("rapid", 3038.30119), ("slow", 3071.40863)])
def test_maxwell_law_keeps_phase_signatures_without_acoustic_label(sharp, law, hz):
    # The frequencies here are native regression anchors for this specific TOV solution.
    result = survey_cowling(sharp, (2940., 3150.), step_hz=60., conversion=law)
    assert result["status"] == "FINITE_WINDOW_EVALUATED"
    assert result["background"]["interfaces"] == 1
    mode, = result["modes"]
    assert mode["frequency_hz"] == pytest.approx(hz, abs=.01)
    assert mode["label"] is mode["order"] is None
    assert mode["identity"] == "REQUIRES_BRANCH_CONTINUATION"
    assert mode["signature"]["phase_order"] == ["high", "low"]
    assert mode["signature"]["W_by_phase"] == [1, 0]
    assert mode["signature"]["V_by_phase"] == [0, 1]
    assert len(mode["checks"]) == 3
    for check in mode["checks"]:
        junction, = check["junctions"]
        assert junction["conversion"] == law
        assert junction["h"] == sharp.interfaces[0]["h"]
        assert junction["traction_relative_residual"] <= 1e-9
        assert junction["kinematic_relative_residual"] <= 1e-9


def test_law_must_match_background(sharp, smooth):
    for bg, law in ((sharp, None), (sharp, "finite_rate"), (smooth, "rapid")):
        with pytest.raises(ValueError, match="conversion"):
            survey_cowling(bg, (2940., 3150.), conversion=law)


@pytest.mark.parametrize("options", [
    dict(ell=1), dict(ell=21), dict(ell=2.), dict(m=True), dict(m=-3),
    dict(profile_points=63), dict(profile_points=4097), dict(keep_profiles=1),
])
def test_unsupported_inputs(smooth, options):
    with pytest.raises(ValueError):
        survey_cowling(smooth, (200., 600.), **options)


def test_budget_failure_distinct_from_empty_window(smooth):
    empty = survey_cowling(smooth, (10., 80.), ell=20, step_hz=10.)
    assert empty["status"] == "FINITE_WINDOW_EVALUATED"
    assert empty["modes"] == [] and empty["completeness"] == "NOT_CERTIFIED"
    short = survey_cowling(smooth, **HIGH, max_points=12)
    assert short["status"] == "UNRESOLVED"
    assert short["scans"][-1]["budget_exhausted"]
    assert short["modes"]
    for mode in short["modes"]:
        assert mode["frequency_hz"] is mode["label"] is mode["order"] is None
        assert mode["error"] == "SHOT_BUDGET"


@pytest.mark.parametrize("fault", ["ambiguous", "lost", "duplicate", "gap", "unequal", "unstable"])
def test_inconsistent_candidates_withhold_all_labels(smooth, monkeypatch, fault):
    # Inject one defect downstream of the native search and profile solve.
    # An unaffected neighbor must lose its label as well.
    level, reconstruct = cowling_spectrum._level, cowling_spectrum._reconstruct

    def changed_level(*args, **kwargs):
        solver, scan = level(*args, **kwargs)
        if scan["geometry_samples"] == 4097:
            if fault == "ambiguous":
                scan["trials"][1]["frequency_hz"] = scan["trials"][0]["frequency_hz"] + .01
            if fault == "lost":
                scan["trials"].pop()
        return solver, scan

    def changed_profile(*args, **kwargs):
        check = reconstruct(*args, **kwargs)
        sig = check["signature"]
        if sig["W_total"] == 9:
            if fault in ("duplicate", "gap") or (fault == "unstable" and check["points"] == 720):
                sig["W_total"] = sig["V_total"] = 8 if fault == "duplicate" else 10
            if fault == "unequal":
                sig["V_total"] = 10
        return check

    monkeypatch.setattr(cowling_spectrum, "_level", changed_level)
    monkeypatch.setattr(cowling_spectrum, "_reconstruct", changed_profile)
    result = survey_cowling(smooth, **HIGH)
    assert result["status"] == "UNRESOLVED"
    assert result["reason"]
    assert len(result["modes"]) == 2
    for mode in result["modes"]:
        assert mode["order"] is mode["label"] is None
    if fault == "unstable":
        assert result["modes"][1]["frequency_hz"] is None
        assert "signature" in result["modes"][1]["error"]
