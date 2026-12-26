"""Independent frequency, constitutive and rejection checks for the sector adapters."""
import json
import math

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.special import spherical_jn

from compose_modes.background import BackgroundEOS, solve_background
from compose_modes.elastic import ElasticAxialProblem, ElasticMaterial
from compose_modes.material import MaterialModel
from compose_modes.material_spectrum import MaterialSpectrumError, solve_material_spectrum
from compose_modes.rotating_modes import RestMassPolytrope, RotatingModeProblem
from compose_modes.slow_rotation import SlowRotationBackground
from compose_modes.superfluid_coupled import (CoreMaterial, CoupledCore,
    independent_counter_spectrum, kr3_background)
from compose_modes.superfluid_radial import CounterflowProfile

C = 299792.458


def check(problem, sector, **options):
    result = solve_material_spectrum(problem, sector=sector, **options)
    assert result == json.loads(json.dumps(result, allow_nan=False))
    assert not result["global_completeness"] and not result["identity_certified"]
    for row in result["candidates"]:
        assert row["omega_rad_s"] == pytest.approx(math.tau*row["frequency_hz"])
        assert row["imag_omega_rad_s"] is row["damping_time_s"] is None
        assert row["family"] is row["overtone"] is None
    return result


@pytest.fixture(scope="module")
def shell():
    eos = BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
                                      completion="declared_analytic_to_zero")
    star = solve_background(eos, central_h=.15, max_step_h=.01)
    return ElasticMaterial(star, .8, .98, 1e-4, "relaxed_pullback", "zero", "free_tangential_slip")


def test_axial_and_elastic_polar(shell):
    a = check(shell, "torsional", ell=2, mesh=24, count=3)
    seed = a["candidates"][0]["omega_R_over_c"]
    assert a["candidates"][0]["omega_rad_s"] == pytest.approx(seed*C/shell.background.radius_km)
    assert check(shell, "torsional", ell=1, count=1)["candidates"][0]["status"] == "STATIC_NULL"
    problem = ElasticAxialProblem(shell, 2, radial_points=32, mesh=24, rtol=2e-9)
    real = check(problem, "elastic_axial", seed_omega_R_over_c=seed, real_only=True)
    radiative = check(problem, "elastic_axial", seed_omega_R_over_c=seed)
    assert real["status"] == "LOCAL_REAL_PROJECTION"
    assert radiative["status"] == "LOCAL_COMPLEX_CANDIDATE"
    assert radiative["candidates"][0]["frequency_hz"] == pytest.approx(
        real["candidates"][0]["frequency_hz"], rel=1e-7)
    polar = check(shell, "elastic_polar", ell=2, mesh=32)
    assert polar["discarded_near_zero"] > 0
    assert all(0 <= v["shear_fraction"] <= 1 for v in polar["candidates"])


def test_inertial_candidate_and_mirror():
    star = solve_background(RestMassPolytrope(100.), central_h=.0003, max_step_h=.0003/50,
                            rtol=2e-12)
    spin = C/star.radius_km*math.sqrt(.0025*star.compactness)
    rot = SlowRotationBackground.solve(star, center_fraction=.001, step=.02, rtol=2e-10)
    bg = rot.at_spin(spin, expansion_order=1, rotation_tolerance=.01)
    for m, branch, br in [(2,"r_branch",(.65,.68)),(-2,"inertial",(-.68,-.65))]:
        p = RotatingModeProblem(bg, m, "axial_led", 4, 1)
        r = check(p, branch, degree=7, bracket_kappa=br)
        omega = r["candidates"][0]["omega_rad_s"]
        assert omega == pytest.approx(r["diagnostics"]["trial_corotating_rad_s"]+m*spin)
        assert omega/spin == pytest.approx(2*m/3, abs=.003)


def test_counter_motion_neumann_limit():
    x = np.linspace(0., .8, 129)
    p = CounterflowProfile(x, np.ones_like(x), -.16*np.ones_like(x), x*0, x*0)
    a = check(p, "counterflow", radius_km=12., ell=2, mesh=60)
    for row, (lo,hi) in zip(a["candidates"], [(3,4),(7,8),(10,11)]):
        root = brentq(lambda z: spherical_jn(2,z,derivative=True),lo,hi)
        assert row["omega_rad_s"] == pytest.approx(.4*root*C/(.8*12.), rel=.0004)
    zero = check(p, "counterflow", radius_km=12., ell=0, mesh=40, count=1)
    assert zero["candidates"][0]["frequency_hz"] == 0


def test_coupled_superfluid_and_failed_trial(monkeypatch):
    star = kr3_background()
    mat = CoreMaterial(0.,.2)
    ref = independent_counter_spectrum(star, mat, degree=9, points=32)[0]
    p = CoupledCore(star, mat, steps=64)
    z = check(p, "superfluid_polar", seed_GM_omega_over_c3=ref)
    assert z["candidates"][0]["omega_rad_s"] == pytest.approx(
        ref*C/(star.radius_km*star.compactness), rel=3e-4)
    assert z["diagnostics"]["relative_energy"] > .99999
    monkeypatch.setattr(p, "mode", lambda seed: dict(z["diagnostics"],root_success=False))
    assert not check(p, "superfluid_polar", seed_GM_omega_over_c3=ref)["candidates"]


@pytest.mark.parametrize("sector,controls", [
    ("inertial", {}), ("unrecognized", {}), ("torsional", {"ell": True}),
    ("torsional", {"ell":2, "count":500}), ("elastic_polar", {"ell":1}),
    ("elastic_polar", {"ell":2,"seed_GM_omega_over_c3":.1})])
def test_invalid_control_or_sector(shell, sector, controls):
    with pytest.raises(MaterialSpectrumError):
        solve_material_spectrum(shell, sector=sector, **controls)


def test_nonzero_chemical_coupling_refinement():
    star = kr3_background()
    uncoupled = independent_counter_spectrum(star, CoreMaterial(0., .2), degree=9, points=32)[0]
    values = []
    for n in (64, 128):
        z = check(CoupledCore(star, CoreMaterial(.04,.2), steps=n), "superfluid_polar",
                  seed_GM_omega_over_c3=uncoupled)
        assert z["status"] == "LOCAL_COMPLEX_CANDIDATE"
        assert 0 < z["diagnostics"]["relative_energy"] < 1
        assert z["diagnostics"]["relative_flux_defect"] < 1e-7
        values.append(z["diagnostics"]["k"][0])
    assert values[0] == pytest.approx(values[1], rel=1e-5)
    assert abs(values[1]-uncoupled) > 100 * abs(values[0]-values[1])


def test_nonfinite_seed_and_missing_length_scale(shell):
    problem = ElasticAxialProblem(shell, 2, radial_points=24)
    for z in (True, 0, -1, math.nan, complex(.1, math.inf)):
        with pytest.raises(MaterialSpectrumError):
            solve_material_spectrum(problem, sector="elastic_axial", seed_omega_R_over_c=z)
    x = np.linspace(0., .8, 129)
    p = CounterflowProfile(x, np.ones_like(x), -.16*np.ones_like(x), x*0, x*0)
    with pytest.raises(MaterialSpectrumError):
        solve_material_spectrum(p, sector="counterflow", ell=2)
