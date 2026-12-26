"""Public signed radial spectrum. Run this module directly to regenerate the evidence."""
import json
import platform
import sys
from pathlib import Path

import numpy as np
import pytest
import scipy

from compose_modes.api import solve_spectrum, prepare
from compose_modes.contracts import ContractError
from compose_modes.radial_hp import HighOvertoneRadialProblem, p2_spectrum

BG = dict(kind="kr_polytrope", K_km2=100., index=1., rho_c_1e15=3.)
P = dict(sector="radial", ell=0, m=0, closure="equilibrated", boundary="free_surface")
S = dict(kind="radial_interval", lower=-1e9, upper=3e11, unit="rad2/s2")
A = dict(backend="python_reference", precision_digits=16, operator_budget=200000,
         frequency_budget=512, timeout_seconds=120, rtol=2e-8, mesh=512)
WINDOWS = [(0, 8), (9, 11), (12, 13), (14, 15), (16, 16), (17, 17),
           (18, 18), (19, 19), (20, 20)]
RECEIPT = (Path(__file__).resolve().parents[3] / "docs" / "production" /
           "radial_extended_20261226.json")


def window(lo, hi, **controls):
    a = dict(A, **controls)
    result = solve_spectrum(BG, P, dict(S, n_min=lo, n_max=hi), a)
    assert result.execution["status"] == "COMPLETED", result.execution
    assert result.execution["evaluations"] <= a["operator_budget"]
    assert result.regions[0]["status"] == "ORDERED_RADIAL_SUBSET"
    assert [m["overtone"] for m in result.modes] == list(range(lo, hi+1))
    rows = []
    for m in result.modes:
        n = m["overtone"]
        e = m["evidence"]
        r = e["residuals"]
        assert m["mode_id"] == f"radial-{n}" and m["family"] == "radial"
        assert m["root_status"] == "SIGNED_RADIAL_ROOT_VALIDATED"
        assert m["identity_status"] == "IDENTIFIED_SCOPED"
        assert m["signed_omega2"]["real"] == e["omega2"] > 0
        assert e["node_count"] == r["matrix_nodes"] == n
        assert e["radial_label"] == ("F" if n == 0 else f"H{n}")
        assert e["stability"] == "STABLE"
        assert r["frequency_evaluations_cumulative"] <= a["frequency_budget"]
        assert r["matrix_basis"] == "P2"
        assert r["matrix_surface_graded"] == (hi > 8)
        rows.append(dict(n=n, label=e["radial_label"], frequency_khz=e["frequency_khz"],
                         omega2=e["omega2"], phase=r["lambda_dimensionless"],
                         matrix=r["matrix_lambda"], nodes=r["matrix_nodes"],
                         matrix_residual=r["matrix_relative_residual"], mismatch=r["phase_mismatch"]))
    return dict(n_min=lo, n_max=hi, evaluations=result.execution["evaluations"],
                frequencies=r["frequency_evaluations_cumulative"], graded=r["matrix_surface_graded"],
                background=e["background_identity"], rows=rows)


def generate():
    batches = []
    for lo, hi in WINDOWS:
        batch = window(lo, hi)
        print(lo, hi, batch["evaluations"], batch["frequencies"], file=sys.stderr, flush=True)
        batches.append(batch)
    obj = HighOvertoneRadialProblem(prepare(BG, A, None), "equilibrated")
    matrices = []
    for elements, graded in [(256, False), (128, True), (256, True), (512, True)]:
        r = p2_spectrum(obj, elements, 20, surface_graded=graded)
        matrices.append(dict(elements=elements, graded=graded, lam=r["lambda_values"],
                             nodes=r["nodes"], residual=max(r["residuals"])))
    return dict(background=BG, perturbation=P, domain=S, accuracy=A, windows=batches,
                matrices=matrices, python=platform.python_version(), numpy=np.__version__,
                scipy=scipy.__version__)


def check_rows(rows):
    for row in rows:
        assert row["label"] == ("F" if row["n"] == 0 else f'H{row["n"]}')
        assert row["nodes"] == row["n"]
        assert row["matrix_residual"] < 2e-6
        assert row["mismatch"] < 2e-6
        assert abs(row["matrix"] / row["phase"] - 1) < 2e-5
        assert row["omega2"] == pytest.approx((row["frequency_khz"]*2e3*np.pi)**2)


def check_evidence(data):
    assert data["accuracy"] == A and data["domain"] == S
    assert data["background"] == BG and data["perturbation"] == P
    batches = data["windows"]
    assert [(v["n_min"], v["n_max"]) for v in batches] == WINDOWS
    assert len({v["background"] for v in batches}) == 1
    for v in batches:
        assert v["evaluations"] <= A["operator_budget"]
        assert v["frequencies"] <= A["frequency_budget"]
        assert [r["n"] for r in v["rows"]] == list(range(v["n_min"], v["n_max"]+1))
    rows = [r for v in batches for r in v["rows"]]
    assert [r["n"] for r in rows] == list(range(21))
    assert np.all(np.diff([r["omega2"] for r in rows]) > 0)
    check_rows(rows)
    for m in data["matrices"]:
        assert m["nodes"] == list(range(21))
        assert m["residual"] < 2e-6
    phase = np.array([r["phase"] for r in rows])
    errors = [np.max(abs(m["lam"] / phase - 1)) for m in data["matrices"]]
    uniform, coarse, base, fine = errors
    assert fine < base < coarse < uniform
    assert base < 2e-5 and fine < 2e-6


def test_published_windows_and_refinement():
    check_evidence(json.loads(RECEIPT.read_text()))


def test_h20_live_public_phase_and_matrix():
    result = window(20, 20)
    check_rows(result["rows"])
    control = json.loads(RECEIPT.read_text())["windows"][-1]["rows"][0]
    assert result["rows"][0]["frequency_khz"] == pytest.approx(control["frequency_khz"], rel=2e-6)


@pytest.mark.parametrize("lo,hi", [(-1, 1), (0, 21), (3, 2), (True, 2), (0, 20.)])
def test_invalid_orders(lo, hi):
    with pytest.raises(ContractError):
        solve_spectrum(BG, P, dict(S, n_min=lo, n_max=hi), A)


@pytest.mark.parametrize("controls,reason", [
    (dict(frequency_budget=1), "radial frequency budget"),
    (dict(operator_budget=5000), "phase evaluation budget"),
    (dict(operator_budget=3000), "RESOURCE_LIMIT FE"),
])
def test_no_partial_result_on_budget_exhaustion(controls, reason):
    a = dict(A, **controls)
    y = solve_spectrum(BG, P, dict(S, n_min=20, n_max=20), a)
    assert y.execution["status"] == "NUMERICALLY_UNRESOLVED"
    assert reason in y.execution["reason"]
    assert y.execution["evaluations"] <= a["operator_budget"]
    assert y.modes == []


def test_signed_interval_excluding_requested_overtone():
    y = solve_spectrum(BG, P, dict(S, n_min=20, n_max=20, upper=1e9), A)
    assert y.execution["status"] == "NUMERICALLY_UNRESOLVED"
    assert "ROOT_OUTSIDE_INTERVAL" in y.execution["reason"]
    assert y.modes == []


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Reference checks require assertions enabled")
    receipt = generate()
    check_evidence(receipt)
    print(json.dumps(receipt, allow_nan=False, indent=2))
