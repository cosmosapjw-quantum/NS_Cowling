import math, os
import numpy as np
import pytest
from compose_modes.background import solve_background,BackgroundEOS
from compose_modes.radial import KRPolytrope
from compose_modes.slow_rotation import SlowRotationBackground,RotationError,NativeRotationKernel,C_KM

@pytest.fixture(scope="module")
def star():
    e=KRPolytrope(100.,1.)
    return solve_background(e,central_h=e.central_h_from_density(3.),max_step_h=.003)

@pytest.fixture(scope="module")
def coeff(star):
    return SlowRotationBackground.solve(star,rtol=2e-10,center_fraction=.001,step=.025)

def test_zero_and_sign(star,coeff):
    r=.6*star.radius_km;q=star.state_at_radius(r)
    z=coeff.at_spin(0.);v=z.evaluate(r,1.1)
    assert v["matter"]["pressure_geom_km2"]==q.pressure
    assert v["matter"]["epsilon_geom_km2"]==q.epsilon
    assert v["metric"][0,0]==pytest.approx(-math.exp(2*q.Phi),rel=1e-14)
    a=coeff.at_spin(2*math.pi*100);b=coeff.at_spin(-2*math.pi*100)
    assert a.J_geom_km2==-b.J_geom_km2 and a.mass_geom_km==b.mass_geom_km
    assert a.Q_oblate_geom_km3==b.Q_oblate_geom_km3 and a.surface==b.surface
    G=a.evaluate(r,1.1)["metric"];H=b.evaluate(r,1.1)["metric"]
    assert G[0,3]==-H[0,3] and np.allclose(np.diag(G),np.diag(H),rtol=0,atol=0)

def test_matching_and_inertia(star,coeff):
    a=coeff.at_spin(2*math.pi*100)
    assert abs(coeff.inertia_integral/coeff.inertia-1)<2e-7
    assert max(abs(v) for v in coeff.matching.values())<1e-8
    R=star.radius_km
    x=a.evaluate(R,1.,side="interior");y=a.evaluate(R,1.,side="exterior")
    assert np.max(np.abs(x["metric"]-y["metric"]))<1e-7
    assert y["frame_dragging_rad_s"]==pytest.approx(2*C_KM*a.J_geom_km2/R**3,rel=1e-12)

def test_negative_inputs(star,coeff):
    for kw in (dict(expansion_order=3),dict(sequence_constraint="fixed_baryon_number"),dict(omega_unit="Hz")):
        with pytest.raises(RotationError):coeff.at_spin(10.,**kw)
    with pytest.raises(RotationError,match="APPROXIMATION_OUT_OF_RANGE"):coeff.at_spin(C_KM/star.radius_km)
    with pytest.raises(RotationError,match="SURFACE"):coeff.at_spin(10.).evaluate(star.radius_km,1.)
    css=solve_background(BackgroundEOS.piecewise_css(),central_h=.35,max_step_h=.003)
    with pytest.raises(RotationError,match="SURFACE_OR_INTERFACE"):SlowRotationBackground.solve(css)

def test_native_actual(star,coeff):
    lib=NativeRotationKernel(os.environ["G20_NATIVE_KERNEL"])
    a=SlowRotationBackground.solve(star,rtol=2e-10,center_fraction=.001,step=.025,native=lib)
    assert a.inertia==pytest.approx(coeff.inertia,rel=2e-9)
    assert np.allclose(a.exterior_coefficients,coeff.exterior_coefficients,rtol=2e-8,atol=2e-9)

def test_order_ledger_and_finite_high_spin(star,coeff):
    a=coeff.at_spin(2*math.pi*10,expansion_order=1)
    q=star.state_at_radius(.5*star.radius_km)
    v=a.evaluate(.5*star.radius_km,1.)
    assert not v["order_ledger"]["second_order"]
    assert v["matter"]["epsilon_geom_km2"]==q.epsilon
    assert v["metric"][0,0]==pytest.approx(-math.exp(2*q.Phi),rel=1e-14)
    assert a.mass_geom_km==star.mass_geom_km and a.Q_oblate_geom_km3==0.
    z=coeff.at_spin(0.,expansion_order=0).evaluate(.5*star.radius_km,1.)
    assert z["order_ledger"]["first_order"]==z["order_ledger"]["second_order"]==[]
    with pytest.raises(RotationError,match="APPROXIMATION_OUT_OF_RANGE"):coeff.at_spin(1e300)
    with pytest.raises(RotationError,match="APPROXIMATION_OUT_OF_RANGE"):coeff.at_spin(2*math.pi*100,rotation_tolerance=1e-8)

def test_metric_derivative_contract(star,coeff):
    a=coeff.at_spin(2*math.pi*100)
    r=.5*star.radius_km
    v=a.evaluate(r,1.,derivative_order=1)
    d=v["metric_derivatives"]
    assert d["dr_km"]>0 and np.isfinite(d["dr"]).all()
    assert np.isfinite(d["dtheta"]).all()
    with pytest.raises(RotationError,match="SURFACE"):a.evaluate(star.radius_km,1.,1,side="interior")
