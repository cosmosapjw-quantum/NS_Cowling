"""Bounded three-level experiments for each material operator."""
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.special import spherical_jn

from compose_modes.background import BackgroundEOS, solve_background
from compose_modes.elastic import ElasticAxialProblem, ElasticMaterial
from compose_modes.material import MaterialModel
from compose_modes import material_refinement as mr
from compose_modes.rotating_modes import RestMassPolytrope, RotatingModeProblem
from compose_modes.slow_rotation import SlowRotationBackground
from compose_modes.superfluid_coupled import CoreMaterial, CoupledCore, kr3_background
from compose_modes.superfluid_radial import CounterflowProfile


C = 299792.458


def relative_profile():
    x = np.linspace(0., .8, 129)
    return CounterflowProfile(x, np.ones_like(x), -.16*np.ones_like(x), x*0, x*0)


def sweep():
    results = {}

    def run(sector, problem, levels, **controls):
        result = mr.refine_material_spectrum(problem, sector=sector, levels=levels,
                                             rtol=3e-4, **controls)
        results[sector] = result
        return result

    eos = BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
                                      completion="declared_analytic_to_zero")
    star = solve_background(eos, central_h=.15, max_step_h=.01)
    shell = ElasticMaterial(star, .8, .98, 1e-4, "relaxed_pullback", "zero", "free_tangential_slip")
    meshes = [24, 48, 96]
    torsion = run("torsional",shell,meshes,ell=2,count=3)
    seed = torsion["trials"][0]["candidates"][0]["omega_R_over_c"]
    run("elastic_polar",shell,[64,128,256],ell=2,count=3)
    results["legacy_polar"] = results.pop("elastic_polar")
    run("elastic_polar",shell,[64,128,256],ell=2,count=3,solid_projection=True,
        split_shell_mesh=True)
    run("elastic_axial",ElasticAxialProblem(shell,2,rtol=2e-9),meshes,seed_omega_R_over_c=seed)
    run("counterflow",relative_profile(),meshes,ell=2,count=3,radius_km=12.)
    run("superfluid_polar",CoupledCore(kr3_background(),CoreMaterial(.04,.2),steps=48),
        [48,96,192], seed_GM_omega_over_c3=.1153)
    star = solve_background(RestMassPolytrope(100.), central_h=.0003, max_step_h=.0003/50,
                            rtol=2e-12)
    spin = C/star.radius_km*math.sqrt(.0025*star.compactness)
    rot = SlowRotationBackground.solve(star, center_fraction=.001, step=.02, rtol=2e-10)
    bg = rot.at_spin(spin, expansion_order=1, rotation_tolerance=.01)
    for m,sector,br in [(2,"r_branch",(.65,.68)),(-2,"inertial",(-.68,-.65))]:
        run(sector,RotatingModeProblem(bg,m,"axial_led",4,1),[6,8,10],bracket_kappa=br)
    return results


def summary(results):
    return {sector: {k:r[k] for k in ("levels","rtol","atol_hz","status","reason","checks")}
            for sector,r in results.items()}


if __name__ == "__main__":
    print(json.dumps(summary(sweep()),indent=2,sort_keys=True,allow_nan=False))


@pytest.fixture(scope="module")
def results():
    return sweep()


def test_all_sectors_reproduce_signed_drift(results):
    receipt = Path(__file__).resolve().parents[3]/"docs/production/material_refinement_20261226.json"
    saved = json.loads(receipt.read_bytes())
    assert set(results) == set(mr._ROUTES) | {"legacy_polar"} == set(saved)
    json.dumps(results,allow_nan=False)
    for key, result in results.items():
        assert not result["identity_certified"] and not result["damping_certified"]
        assert not result["global_completeness"] and result["continuum_bound_hz"] is None
        assert result["status"] == saved[key]["status"]
        assert len(result["checks"]) == len(saved[key]["checks"]) == result["requested_count"]
        for a,b in zip(result["checks"],saved[key]["checks"]):
            np.testing.assert_allclose(a["signed_frequency_hz"],b["signed_frequency_hz"],
                                       rtol=1e-6,atol=1e-6)
        if key == "legacy_polar":
            assert result["status"] == "UNRESOLVED" and not result["candidates"]
            assert "CHARACTER_CHANGED" in result["checks"][0]["reasons"]
            continue
        assert result["status"] == "SAMPLED_DRIFT_WITHIN_TARGET"
        assert len(result["candidates"]) == result["requested_count"]
        for check in result["checks"]:
            assert not check["reasons"]
            assert abs(check["signed_shifts_hz"][-1]) <= check["target_hz"]
        for row in result["candidates"]:
            assert row["family"] is row["overtone"] is row["damping_time_s"] is None
    f = results["r_branch"]["candidates"][0]["frequency_hz"]
    assert f > 0 and results["inertial"]["candidates"][0]["frequency_hz"] == pytest.approx(-f)
    for row, bracket in zip(results["counterflow"]["candidates"], [(3,4),(7,8),(10,11)]):
        root = brentq(lambda x:spherical_jn(2,x,derivative=True),*bracket)
        assert row["frequency_hz"] == pytest.approx(.4*C*root/(math.tau*.8*12.),rel=1e-4)


def test_projection_preserves_null_count_and_decreases_bulk_form():
    from compose_modes.elastic import polar_cowling
    eos = BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
                                      completion="declared_analytic_to_zero")
    star = solve_background(eos,central_h=.15,max_step_h=.01)
    solid = ElasticMaterial(star,.8,.98,1e-4,"relaxed_pullback","zero","free_tangential_slip")
    old,new = [polar_cowling(solid,2,64,compression_projection=True,solid_projection=flag)
               for flag in (False,True)]
    assert old["nullity"] == new["nullity"] > 0
    assert np.allclose(old["matrix_mass"],new["matrix_mass"])
    assert np.all(new["lambda_values"] <= old["lambda_values"]+1e-8)
    i = old["nullity"]
    assert 0 < new["lambda_values"][i] < old["lambda_values"][i]
    with pytest.raises(ValueError):
        polar_cowling(solid,2,64,solid_projection=1)


def test_static_and_too_strict_target():
    result = mr.refine_material_spectrum(relative_profile(),sector="counterflow",levels=[8,16,32],
                                         rtol=1e-12,radius_km=12.,ell=0,count=2)
    assert result["status"] == "UNRESOLVED" and not result["candidates"]
    assert result["checks"][0]["signed_frequency_hz"] == [0.,0.,0.]
    assert "DRIFT_ABOVE_TARGET" in result["checks"][1]["reasons"]


@pytest.mark.parametrize("defect", ["basis","id","guard","order","angular_sign","unsolved","nonfinite"])
def test_injected_failure(results,monkeypatch,defect):
    import copy
    sector = "r_branch" if defect == "angular_sign" else "counterflow"
    trials = copy.deepcopy(results[sector]["trials"])
    row = trials[1]["candidates"][0]
    if defect == "basis":
        row["frequency_hz"] *= 2
    elif defect == "id":
        trials[1]["profile_sha256"] = "0"*64
    elif defect == "guard":
        trials[1]["candidates"].pop()
    elif defect == "order":
        trials[1]["candidates"].reverse()
    elif defect == "angular_sign":
        row["frequency_hz"] *= -1
        row["omega_rad_s"] *= -1
    elif defect == "unsolved":
        trials[1]["candidates"].clear()
    elif defect == "nonfinite":
        row["frequency_hz"] = math.nan
    if sector == "r_branch":
        assert not mr._consistent(sector,trials)
        return
    monkeypatch.setattr(mr,"_level",lambda p,s,n,i,c:trials[i])
    r = mr.refine_material_spectrum(relative_profile(),sector=sector,levels=[24,48,96],rtol=.01,
                                    radius_km=12.,ell=2,count=3)
    assert not r["candidates"] and r["status"] == "UNRESOLVED"


@pytest.mark.parametrize("levels", [[True,16,32],[8,8,16],[8,16],[8,16,1024]])
def test_invalid_levels(levels):
    with pytest.raises(mr.MaterialSpectrumError):
        mr.refine_material_spectrum(relative_profile(),sector="counterflow",levels=levels,
                                    rtol=.01,radius_km=12.,ell=2)
