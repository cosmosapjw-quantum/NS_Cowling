"""Fixed-endpoint minimax controls for cold matter."""
from pathlib import Path

import numpy as np
import pytest

from compose_eos import NativeExecutionError, match_crust_core, read_compose, write_compose
from test_causal_moment_matching import pair, SOURCES
from test_causal_moment_shape import decimal_bound


@pytest.mark.parametrize("count", [8, 40, 160])
@pytest.mark.parametrize("il", [0, 1])
def test_capped_integral(count, il, tmp_path):
    crust, core = pair()
    for source in (crust, core):
        source.Il = il
        if not il:
            source.charge_fraction_grid = .25
            source.Q4[:] = -.015
            source.Q3 -= .25 * source.Q4
    matched, info = match_crust_core(crust, core, method="capped_moment", n_bridge=count,
                                     density_window_fm3=(.035, .075), require_causal_cells=True)
    r = info["native_report"]
    cert = r["moment_profile"]
    floor = max(decimal_bound(r["n1"], r["n2"], r["mu1"], r["mu2"], r["P2"]-r["P1"]),
                r["cs2_source_left"], r["cs2_source_right"])
    assert abs(cert["peak_floor"]-floor) < 2e-12
    assert floor <= cert["cs2_upper"]+2e-12
    assert r["cs2_max"] <= cert["cs2_upper"] <= cert["peak_cap"] <= 1.01*floor+2e-12
    assert info["dcs2_left"] < 1e-12 and info["dcs2_right"] < 1e-12
    assert info["cell_audit"]["bridge"]["total"] == count+1
    assert info["first_law_relative_residual"] < 1e-10
    write_compose(tmp_path/"table", matched)
    recovered = read_compose(tmp_path/"table")
    assert np.array_equal(matched.Iphase, recovered.Iphase)
    mu = recovered.mub + (1-il)*recovered.charge_fraction_grid*recovered.muq
    i, j = info["i1"], info["i1"]+count+2
    secants = np.diff(recovered.p[i:j])/np.diff(recovered.eps[i:j])
    assert np.all((secants > 0) & (secants <= cert["peak_cap"]+1e-9))
    assert np.all(np.diff(mu) > 0)


def test_conformal_fixed_limit(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"scripts"))
    from check_causal_moment import conformal
    _, info = match_crust_core(conformal(890., 960.), conformal(1060., 1120.),
                               method="capped_moment", require_causal_cells=True)
    p = info["native_report"]["moment_profile"]
    assert p["peak_floor"] == pytest.approx(1/3, abs=1e-12)
    assert 1/3 <= p["peak_cap"] <= 1.01/3+1e-12


@pytest.mark.parametrize("key", ["peak_cap", "peak_floor", "cs2_upper", "g",
                                 "offset", "fake_range", "residual", "wrong_F"])
def test_cap_tamper(monkeypatch, key):
    import compose_eos.api as api
    native = api.run_native

    def corrupt(op, *args, **kwargs):
        r = native(op, *args, **kwargs)
        if op == "match-core":
            p = r["moment_profile"]
            if key == "offset":
                r["P1"] += 1.
                r["P2"] += 1.
            elif key == "wrong_F":
                r["F2"] += .01
            elif key == "fake_range":
                r["cs2_min"] = r["cs2_max"] = p["cs2_upper"] = p["cs2_lower"] = p["peak_floor"]*.5
            elif key == "residual":
                r["first_law_relative_residual"] = float("inf")
            elif key == "g":
                p["g"][0] *= 2
            else:
                p[key] *= .8
        return r

    monkeypatch.setattr(api, "run_native", corrupt)
    with pytest.raises(NativeExecutionError):
        match_crust_core(*pair(), method="capped_moment")


def test_original_rejection_survives():
    with pytest.raises(NativeExecutionError, match="causal cell"):
        match_crust_core(read_compose(SOURCES/"GPPVA_FSU2H"), read_compose(SOURCES/"GM_GM1"),
                         method="capped_moment", require_causal_cells=True, drop_composition=True)


def test_raised_cutoff_pressure_domain(monkeypatch):
    """SPG_M1 row 10 rounded down by 35 ulps after exp(log(P)) on Linux."""
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"scripts"))
    from compare_matching_stars import PAIRS, EOSData, ensure_native, measure, sources
    groups, _ = sources()
    paths = {item.name: item.path for group in groups.values() for item in group}
    cr, co = (EOSData.from_internal_directory(paths[k], source_dir=str(paths[k])) for k in PAIRS[1])
    table, info = match_crust_core(cr, co, method="causal_moment", n_bridge=160,
                                   density_window_fm3=(.04, .12), require_causal_cells=True,
                                   drop_composition=True)
    assert not info["diagnostic_only"]
    shot = measure(ensure_native("solver")/"cell_solve", table, info["i1"]+161, True, True)
    assert shot["surface_offset"] == 9
    assert shot["cowling"]["p_cut_pa"] == pytest.approx(9.068763602058643e28, rel=1e-13)
    assert shot["cowling"]["surface_pressure_rel_error"] < 1e-9
