"""Physical and API regressions for the cold single-charge matching path."""
from pathlib import Path

import numpy as np
import pytest

from compose_eos import NativeExecutionError, match_crust_core, read_compose, write_compose
from test_matching_slice_roundtrip import quadratic_source

SOURCES = Path(__file__).resolve().parents[2] / "eos_generator/eos_data_normalized"


def pair():
    return quadratic_source(.01, .04, 20), quadratic_source(.06, .15, 30)


@pytest.mark.parametrize("il", [0, 1])
@pytest.mark.parametrize("count", [8, 40, 137])
def test_moment_strict_export(il, count, tmp_path):
    crust, core = pair()
    for source in (crust, core):
        source.Il = il
        if il == 0:
            source.charge_fraction_grid = .25
            source.Q4[:] = -.015
            source.Q3 -= .25 * source.Q4
    out, info = match_crust_core(crust, core, method="causal_moment", n_bridge=count,
                                 require_causal_cells=True)
    assert info["causal_cells_resolved"]
    assert info["cell_audit"]["bridge"]["total"] == count + 1
    assert sum(r["total"] for r in info["cell_audit"].values()) == out.n - 1
    assert info["dcs2_left"] < 1e-11 and info["dcs2_right"] < 1e-11
    assert info["first_law_relative_residual"] < 1e-11
    assert not info["is_exact_maxwell"]
    profile = info["native_report"]["moment_profile"]
    assert 0 < profile["cs2_lower"] <= info["cs2_min_bridge"]
    assert info["cs2_max_bridge"] <= profile["cs2_upper"] < 1
    write_compose(tmp_path / "export", out)
    table = read_compose(tmp_path / "export")
    mu = table.mub + (1-il) * table.charge_fraction_grid * table.Q4 * table.mn
    q = table.nb / mu
    dp = np.diff(table.p)
    area = np.diff(mu) * (mu[1:] + mu[:-1])/2
    assert np.all(area*q[:-1] < dp) and np.all(dp < area*q[1:])
    u = (mu-info["mu1"])*(mu+info["mu1"])/(info["dmu"]*(info["mu1"]+info["mu2"]))
    for cut in profile["u"]:
        assert min(abs(u-cut)) < 1e-11


def test_retained_source_failures_survive_bridge_success():
    cr = read_compose(SOURCES / "GPPVA_FSU2H")
    co = read_compose(SOURCES / "GM_GM1")
    opts = dict(drop_composition=True, method="causal_moment")
    _, report = match_crust_core(cr, co, **opts)
    assert report["cell_audit"]["crust"]["violations"] > 0
    assert report["cell_audit"]["crust"]["first_bad_index"] >= 0
    assert not report["causal_cells_resolved"]
    assert report["diagnostic_only"]
    with pytest.raises(NativeExecutionError, match="causal cell"):
        match_crust_core(cr, co, **opts, require_causal_cells=True)


def test_cell_strict_switch_is_typed():
    with pytest.raises(TypeError, match="require_causal_cells"):
        match_crust_core(*pair(), require_causal_cells="false")


@pytest.mark.parametrize("method", ["cubic_F", "quintic_F", "cubic_P", "quintic_P",
                                   "first_law_constrained_hermite_pressure_bridge", "css"])
def test_every_legacy_bridge_has_audited_intervals(method):
    cr = read_compose(SOURCES / "GPPVA_FSU2H")
    co = read_compose(SOURCES / "GM_GM1")
    eos, report = match_crust_core(cr, co, method=method, drop_composition=True)
    counts = report["cell_audit"]
    assert sum(row["total"] for row in counts.values()) == eos.n-1-int(method == "css")
    assert counts["bridge"]["total"] == report["n_bridge"]+1
    assert counts["crust"]["total"] == report["i1"]
    assert counts["core"]["total"] == co.n-report["i2"]-1
    assert "moment_profile" not in report["native_report"]


@pytest.mark.parametrize("damage", ["absent", "order", "mass", "negative", "nan", "boolean",
                                    "pressure", "endpoint", "index", "bounds", "counts", "domain", "filter"])
def test_bad_native_receipt_is_rejected(monkeypatch, damage):
    import compose_eos.api as api
    native = api.run_native

    def tamper(operation, *args, **kwargs):
        payload = native(operation, *args, **kwargs)
        if operation != "match-core":
            return payload
        shape = payload["moment_profile"]
        if damage == "absent":
            del shape["g"]
        elif damage == "domain":
            payload["density_window_fm3"] = [.01, .03]
        elif damage == "filter":
            payload["window_density_filtered"] = -1
        elif damage == "order":
            shape["u"][1] = shape["u"][0]
        elif damage == "mass":
            shape["g"][1] *= 1.5
        elif damage == "negative":
            shape["g"][1] *= -1.
        elif damage == "nan":
            shape["g"][0] = float("nan")
        elif damage == "boolean":
            shape["u"][0] = False
        elif damage == "pressure":
            payload["P2"] *= 1.01
        elif damage == "endpoint":
            payload["cs2_source_left"] *= .5
        elif damage == "index":
            payload["i1"] = 3.2
        elif damage == "bounds":
            shape["cs2_upper"] = .0001
        else:
            payload["cell_audit"]["crust"]["total"] += 2
        return payload

    monkeypatch.setattr(api, "run_native", tamper)
    with pytest.raises(NativeExecutionError):
        match_crust_core(*pair(), method="causal_moment", require_causal_cells=True)


@pytest.mark.parametrize("method", ["causal_moment", "quintic_P"])
def test_inclusive_density_window(method):
    cr, co = pair()
    window = (.035, .075)
    _, info = match_crust_core(cr, co, method=method, density_window_fm3=window,
                              require_causal_cells=True)
    assert info["density_window_fm3"] == window
    assert window[0] <= info["n1"] < info["n2"] <= window[1]
    exact = (info["n1"], info["n2"])
    _, second = match_crust_core(cr, co, method=method, density_window_fm3=exact)
    assert (second["n1"], second["n2"]) == exact
    with pytest.raises(NativeExecutionError, match="no certified window"):
        match_crust_core(cr, co, method=method, density_window_fm3=(.07, .09))


def test_bounded_search_changes_pair():
    _, info = match_crust_core(*pair(), method="causal_moment")
    assert info["density_window_fm3"] is None
    assert info["window_search"]["density_filtered"] == 0
    cr, co = pair()
    # Exclude leading crust candidates while keeping both sides feasible.
    co = quadratic_source(.03, .15, 40)
    _, selected = match_crust_core(cr, co, method="causal_moment",
                                   density_window_fm3=(.02, .039))
    assert selected["window_search"]["density_filtered"] > 0
    assert .02 <= selected["n1"] < selected["n2"] <= .039


@pytest.mark.parametrize("bad", [0, True, "12", (.02,), (.02, .04, .08), (0, .1),
                                 (.1, .1), (.2, .1), (False, .1), (.1, True),
                                 (np.nan, .1), (.01, np.inf), ("0.01", .1)])
def test_invalid_density_request(bad):
    with pytest.raises((TypeError, ValueError), match="density_window_fm3 requires"):
        match_crust_core(*pair(), density_window_fm3=bad)


@pytest.mark.parametrize("flags", [("0.1",), ("/", ".12"), ("0.01", "nan"),
                                   ("0", ".11"), (".1", ".05"), (".1", ".12", "--invalid")])
def test_cli_rejects_bad_bounds_before_io(flags):
    from compose_eos.native import run_native
    with pytest.raises(NativeExecutionError, match="density-window"):
        run_native("match-core", "absent", "absent", "absent", "causal_moment",
                   "40", "true", "--density-window", *flags)


def test_unresolved_first_export_retries_inside_domain(tmp_path):
    import json
    from compose_eos.native import run_native

    root = SOURCES.parents[1]
    catalog = root / "data/eos_matching_reaudit_20261123/SOURCE_CATALOG_EXPANDED.json"
    inputs = {r["source_id"]: root / r["internal_path"] for r in json.loads(catalog.read_bytes())["sources"]
              if r["available"] and not r["private"]}
    result = run_native("match-core", inputs["external_nuda:2022-GMRS-RATP:crust"],
                        inputs["public_original:GM_GM1:core"], tmp_path, "causal_moment", "40",
                        "true", "--density-window", "0.04", "0.12")
    assert .04 <= result["n1"] < result["n2"] <= .12
    assert 0 < result["window_export_rejected"] <= result["window_candidates_rejected"]
    assert result["window_candidates_constructed"] == result["window_candidates_rejected"] + 1
    assert result["cell_audit"]["bridge"]["first_bad_index"] == -1
