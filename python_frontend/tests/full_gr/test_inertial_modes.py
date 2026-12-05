import math
import numpy as np
import pytest
from compose_modes.rotating_modes import (RestMassPolytrope, RotatingModeProblem,
    ModeError, q_lm, exterior_log_derivative, pattern_diagnostic)
from compose_modes.background import solve_background
from compose_modes.slow_rotation import SlowRotationBackground,C_KM

@pytest.fixture(scope="module")
def weak():
    e=RestMassPolytrope(100.)
    b=solve_background(e,central_h=.0003,max_step_h=.0003/50,rtol=2e-12)
    return SlowRotationBackground.solve(b,center_fraction=.001,step=.02,rtol=2e-10)

def test_model_and_frame(weak):
    e=weak.tov.eos
    q=e.point(.1);rho=math.expm1(.1)/(2*e.K)
    assert q.pressure==pytest.approx(e.K*rho*rho)
    assert q.epsilon==pytest.approx(rho+q.pressure)
    assert q_lm(2,2)==0
    assert q_lm(3,2)==pytest.approx(1/math.sqrt(7))
    assert exterior_log_derivative(2,0.)==-2.
    d=pattern_diagnostic(2,100.,2/3,energy_integral=1.)
    assert d["omega_in_rad_s"]==pytest.approx(400/3)
    assert d["omega_co_rad_s"]==pytest.approx(-200/3)
    assert d["canonical_energy_sign"]=="NEGATIVE" and d["Imomega_rad_s"] is None
    n=pattern_diagnostic(-2,100.,-2/3,energy_integral=1.)
    assert n["omega_in_rad_s"]==-d["omega_in_rad_s"] and n["omega_co_rad_s"]==-d["omega_co_rad_s"]
    assert n["canonical_energy_sign"]==d["canonical_energy_sign"]

def test_actual_hybrid_weak_limit(weak):
    a=weak.at_spin(C_KM/weak.tov.radius_km*math.sqrt(.0025*weak.tov.compactness),expansion_order=1,rotation_tolerance=.01)
    p=RotatingModeProblem(a,2,"axial_led",4,1)
    z=p.solve_r_branch(degree=7,bracket=(.65,.68))
    assert abs(z.kappa-2/3)<.003
    assert z.residual<2e-3 and z.weights["A2"]>.99
    assert z.frequency("corotating").real==pytest.approx(-z.kappa*a.omega_rad_s)
    assert z.character["Imomega_rad_s"] is None

def test_bad_order_and_zero(weak):
    a=weak.at_spin(0.,expansion_order=0)
    with pytest.raises(ModeError,match="ZERO_FREQUENCY"):
        RotatingModeProblem(a,2,"axial_led",4,1)
    a=weak.at_spin(1.,expansion_order=1)
    for args in [(0,"axial_led",4,1),(2,"axial_led",4,2),(2,"axial_led",3,1),(1,"axial_led",3,1)]:
        with pytest.raises(ModeError):RotatingModeProblem(a,*args)

def test_native_and_singular_actual(weak):
    import os
    from compose_modes.rotating_modes import NativeRotationBlocks,singular_axial_pencil
    a=weak.at_spin(C_KM/weak.tov.radius_km*math.sqrt(.0025*weak.tov.compactness),expansion_order=1,rotation_tolerance=.01)
    z=RotatingModeProblem(a,2,"axial_led",4,1).solve_r_branch(degree=7,bracket=(.65,.68),native=NativeRotationBlocks(os.environ["G21_NATIVE_KERNEL"]))
    assert z.evidence["native_check"]["max_absolute_delta"]<1e-10
    assert max(abs(x) for x in z.evidence["surface_matching"].values())<1e-10
    r=singular_axial_pencil(weak,2,2,16)
    assert r["inside_count"]>0
    assert all(x["status"]=="SINGULAR_UNRESOLVED" for x in r["roots"] if x["inside_singular_band"])

def test_mirror_and_profile(weak):
    from compose_modes.rotating_modes import profile_overlap
    om=C_KM/weak.tov.radius_km*math.sqrt(.001*weak.tov.compactness)
    a=weak.at_spin(om,expansion_order=1,rotation_tolerance=.01)
    b=weak.at_spin(-om,expansion_order=1,rotation_tolerance=.01)
    r=RotatingModeProblem(a,2,"axial_led",4,1).solve_local_branch(degree=7,bracket=(.65,.68))
    q=RotatingModeProblem(a,-2,"axial_led",4,1).solve_local_branch(degree=7,bracket=(-.68,-.65))
    n=RotatingModeProblem(b,2,"axial_led",4,1).solve_local_branch(degree=7,bracket=(.65,.68))
    assert abs(r.kappa+q.kappa)<1e-8 and r.kappa==n.kappa
    assert r.frequency().real==-n.frequency().real
    assert profile_overlap(r,n,weak)>1-1e-12
    assert r.character["canonical_energy_sign"]==q.character["canonical_energy_sign"]==n.character["canonical_energy_sign"]=="NEGATIVE"
    assert r.character["Imomega_rad_s"] is None and r.character["flux_outward"] is None
