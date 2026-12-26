"""Independent topology and staged native checks for the quadrupolar cell solver."""
import csv
import json
from pathlib import Path

import pytest

from compose_cowling.research_cli import main
from compose_cowling.solver import cell_artifact, _surface_pressure, _direct_nodes

ROOT = Path(__file__).resolve().parents[2]
NAME = "GPPVA_DD2__BBB_BHF2__css"
TABLE = ROOT / "data/eos_original_normalized" / (NAME + ".csv")
COHORT = ROOT / "data/eos_direct_provider_v3/final_cohort/direct_v3_spectrum_234.csv"


@pytest.mark.parametrize("order,bracket,extra", [
    (True, (1, 2), {}), (-1, (1, 2), {}), (1., (1, 2), {}),
    (2, (1, 1), {}), (2, (0, 2), {}), (2, (1, float("inf")), {}),
    (2, (True, 2), {}), (2, "12", {}), (2, (1, 2), {"shooting": "outward"}),
    (2, (1, 2), {"frequency_lo": [10, 20]}), (2, (1, 2), {"nmode": 2}),
])
def test_reject_before_native(order, bracket, extra):
    with pytest.raises(ValueError):
        cell_artifact(TABLE, "mode", extra, order=order, bracket_hz=bracket)


def test_signed_nodes_and_invalid_match(tmp_path):
    # Products of adjacent tiny values can underflow. Sign bits remain exact.
    prefix = "r_m,m_kg,p_pa,w_over_r3,v_over_r2\n"
    path = tmp_path / "trace.csv"
    path.write_text(prefix + "1,1,3,1e-270,-2\n2,2,2,0,1\n3,3,1,-1e-270,3\n")
    assert _direct_nodes(path, "inner")[0] == {"W": 1, "V": 1}
    path.write_text(prefix + "1,1,3,1,-2\n1,1,3,-1,-2\n2,2,2,1,1\n")
    with pytest.raises(ValueError, match="repeated"):
        _direct_nodes(path, "inner")
    for bad in ("nan", "inf", "0"):
        path.write_text(prefix + f"1,1,2,1,1\n2,2,1,{bad},-1\n")
        with pytest.raises(ValueError):
            _direct_nodes(path, "inner")


def test_direct_p2_p3_and_wrong_label(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("NS_COWLING_CACHE_ROOT", str(tmp_path/"cache"))
    with COHORT.open() as f:
        row = next(r for r in csv.DictReader(f) if r["name"] == NAME)
    opts = dict(pc_pa=float(row["pc_pa"]), target_mass_kg=0., p_cut_pa=_surface_pressure(TABLE),
                r0_m=10., rtol=1e-9, mode_rtol=1e-9, mass_rtol=1e-10, step_cap=.05,
                residual_tol=1e-6, root_atol_hz=1e-8)
    options = tmp_path/"options.json"
    options.write_text(json.dumps(opts))
    args = ["mode", str(TABLE), "--order", "2", "--bracket-hz", "9500", "10000",
            "--options", str(options)]
    assert main(args) == 0
    first = json.loads(capsys.readouterr().out)
    assert first["mode"]["label"] == "p2"
    assert first["mode"]["frequency_hz"] == pytest.approx(9654.139261, abs=1e-4, rel=0)
    root = tmp_path/"cache"
    before = {p: (p.stat().st_size, p.stat().st_mtime_ns) for p in root.rglob("*") if p.is_file()}
    assert main(args) == 0
    again = json.loads(capsys.readouterr().out)
    assert again["reused"] and again["key"] == first["key"] and again["mode"] == first["mode"]
    assert before == {p: (p.stat().st_size, p.stat().st_mtime_ns) for p in root.rglob("*") if p.is_file()}
    third = cell_artifact(TABLE, "mode", opts, order=3, bracket_hz=(11000, 11500))
    assert first["key"] != third.manifest["key"]
    parent = json.loads(Path(first["manifest"]).read_text())["spec"]["background_state"]
    assert third.manifest["spec"]["background_state"] == parent
    assert len(list(root.rglob("result_background.csv"))) == 1
    for order, path in ((2, Path(first["manifest"]).parent), (3, third.path)):
        result = json.loads((path/"result.json").read_text())
        assert not {"f_hz", "p1_hz"} & result.keys()
        mode = result["mode"]
        assert mode["label"] == f"p{order}" and mode["order"] == order
        assert all(sum(r[k] for r in mode["nodes"].values()) == order for k in ("W","V"))
        assert abs(mode["match_radius_mismatch_m"]) < 1e-8 * result["radius_m"]
        assert abs(mode["match_mass_mismatch_kg"]) < 1e-8 * result["mass_kg"]
        assert abs(mode["residual"]) <= 1e-6 and abs(mode["surface_residual"]) <= 1e-12
    with pytest.raises(ValueError, match="node"):
        cell_artifact(TABLE, "mode", opts, order=1, bracket_hz=(9500,10000))
    assert len(list((root/"cell-mode").glob("*/manifest.json"))) == 2
    failures = list((root/"cell-mode").glob("*.failed-*/failure.json"))
    assert len(failures) == 1
    rejected = json.loads(failures[0].with_name("result.json").read_text())
    assert rejected["mode"]["label"] is None and "frequency_hz" not in rejected["mode"]
    # A denser background and different matching shell constitute a fresh solve.
    refined = cell_artifact(TABLE, "mode", dict(opts, step_cap=.025, match_index=85),
                            order=2, bracket_hz=(9600, 9700))
    finer = json.loads((refined.path/"result.json").read_text())["mode"]
    assert finer["frequency_hz"] == pytest.approx(first["mode"]["frequency_hz"], abs=.001, rel=0)
    assert refined.manifest["spec"]["background_state"] != parent
