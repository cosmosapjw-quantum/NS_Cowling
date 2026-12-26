"""Public finite-window runner, including negative source and output cases."""
import hashlib
import json

import pytest

from compose_modes.cli import main


def argv(path):
    return ["cowling", "--window-hz", "200", "4400", "--step-hz", "130",
            "--output", str(path)]


HC = ["--energy-polytrope-hc", ".1273485333381812"]


def test_analytic_window(tmp_path, capsys):
    out = tmp_path / "window.json"
    assert main(argv(out) + HC + ["--ell", "2", "--m", "-2"]) == 0
    got = json.loads(out.read_text())
    assert got == json.loads(capsys.readouterr().out)
    assert got["status"] == "FINITE_WINDOW_EVALUATED"
    assert got["completeness"] == "NOT_CERTIFIED"
    assert got["m"] == -2 and got["ell"] == 2
    assert got["request"]["surface_h"] == 3e-8
    assert got["request"]["window_hz"] == [200, 4400]
    assert len(got["source_sha256"]) == 64
    assert got["background"]["radius_km"] == pytest.approx(38.17787994, rel=1e-7)
    assert [row["label"] for row in got["modes"]][:3] == ["f", "p1", "p2"]


@pytest.mark.parametrize("extra", [
    ["--surface-h", "nan"], ["--surface-h", "1"], ["--step-hz", "inf"],
    ["--ell", "1"], ["--m", "-3"], ["--conversion", "slow"], ["--inverse-gap", "-1"],
    ["--window-hz", "3", "1"], ["--window-hz", "0", "10"],
])
def test_invalid_request_keeps_prior_result(tmp_path, extra):
    out = tmp_path / "receipt.json"
    out.write_text("preserve")
    assert main(argv(out) + HC + extra) == 3
    assert out.read_text() == "preserve"


def test_source_alias_and_pinned_digest(tmp_path, capsys):
    src = tmp_path / "eos.json"
    src.write_bytes(b'{"x":1,"x":2}')
    alias = tmp_path / "alias.json"
    alias.hardlink_to(src)
    args = ["--source", str(src), "--density-fm3", ".4"]
    assert main(argv(alias) + args) == 3
    assert "input" in capsys.readouterr().err
    out = tmp_path / "out.json"
    assert main(argv(out) + args + ["--source-sha256", "0"*64]) == 3
    assert "SHA-256" in capsys.readouterr().err
    sha = hashlib.sha256(src.read_bytes()).hexdigest()
    assert main(argv(out) + args + ["--source-sha256", sha]) == 3
    assert "Duplicate JSON key" in capsys.readouterr().err
    assert not out.exists()


def test_n02_smooth_source(tmp_path):
    from pathlib import Path
    source = Path(__file__).resolve().parents[3] / "data/core_support_20261117/primary_v1/REPRESENTATION.json"
    sha = hashlib.sha256(source.read_bytes()).hexdigest()
    out = tmp_path / "source-window.json"
    args = ["cowling", "--source", str(source), "--source-sha256", sha, "--density-fm3", ".35",
            "--window-hz", "900", "3900", "--step-hz", "130", "--output", str(out)]
    assert main(args) == 0
    got = json.loads(out.read_text())
    assert got["source_sha256"] == sha
    assert len(got["runtime"]["sources_sha256"]) == 64
    assert got["runtime"]["python"]["dependencies"]["scipy"]
    assert got["background"]["interfaces"] == 0
    assert got["modes"][0]["label"] == "f"
    assert got["modes"][0]["frequency_hz"] == pytest.approx(2068.521594, abs=.01, rel=0)


@pytest.mark.parametrize("status,code", [("UNRESOLVED", 1), ("FINITE_WINDOW_EVALUATED", 0)])
def test_zero_gap_dispatch_and_status(tmp_path, monkeypatch, status, code):
    # Check dispatch independently of the stratified numerical solver.
    import sys
    from types import SimpleNamespace
    from compose_modes import cowling_cli
    monkeypatch.setattr(cowling_cli, "_background", lambda a, tov: (object(), {}, "a"*64))

    def survey(bg, window, **options):
        assert window == (200, 4400)
        assert options == {"ell": 2, "m": 0, "inverse_gap": 0., "step_hz": 5.}
        return {"status": status}

    monkeypatch.setitem(sys.modules, "compose_modes.stratified", SimpleNamespace(survey_stratified=survey))
    out = tmp_path / "gap.json"
    assert main(["cowling", "--window-hz", "200", "4400", "--output", str(out),
                 "--inverse-gap", "0"] + HC) == code
    assert json.loads(out.read_text())["status"] == status
