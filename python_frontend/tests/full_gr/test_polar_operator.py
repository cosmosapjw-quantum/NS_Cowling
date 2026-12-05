"""G07 DL85: explicit finite-frequency polar interior and vacuum handoff."""
import math
import numpy as np
import pytest
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel

@pytest.fixture(scope="module")
def star():
    return solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
         completion="declared_analytic_to_zero"),central_h=.15,max_step_h=.01)

def test_regular_center_and_artificial_pole(star):
    from compose_modes.polar import PolarOperator,PolarError,C_KM
    p=PolarOperator(star,"equilibrated",2)
    q=star.state_at_radius(.55*star.radius_km)
    omega=p.legacy_pole_omega(q)
    out=p.bulk(q,omega,np.array([.02,.03,.01,.04j]))
    assert abs(out["legacy_coefficient"])<1e-12
    assert out["h0_denominator"]>0 and np.all(np.isfinite(out["rhs"]))
    b=p.regular_basis(2*math.pi*1800,.002*star.radius_km)
    assert b.shape==(4,2) and np.linalg.matrix_rank(b)==2
    with pytest.raises(PolarError,match="ZERO_FREQUENCY"):
        p.bulk(q,0.,np.ones(4))
    with pytest.raises(PolarError,match="ell"):
        PolarOperator(star,"equilibrated",1)

def test_fixed_frequency_interior_and_vacuum_handoff(star):
    from compose_modes.polar import PolarOperator
    p=PolarOperator(star,"equilibrated",2)
    b=p.solve_interior(2*math.pi*(1800-10j),center_fraction=.003,surface_fraction=2e-4,rtol=1e-8)
    assert b["status"]=="INTERIOR_RESPONSE_NOT_QNM"
    assert b["match_residual"]<1e-7
    assert abs(b["surface_X"])==0.
    assert np.all(np.isfinite(b["master"]))
    assert np.linalg.norm(b["master"])>0

def test_native_complex_matrix_and_surface(star):
    import os
    from compose_modes.polar import PolarOperator,NativePolarKernel
    native=NativePolarKernel(os.environ["G07_NATIVE_KERNEL"])
    p=PolarOperator(star,"frozen_composition",3,native=native)
    ref=PolarOperator(star,"frozen_composition",3)
    q=star.state_at_radius(.44*star.radius_km)
    omega=2*math.pi*(3400-17j)
    np.testing.assert_allclose(p.matrix(q,omega),ref.matrix(q,omega),rtol=2e-13,atol=2e-13)
    np.testing.assert_allclose(p.regular_basis(omega,.003*star.radius_km),ref.regular_basis(omega,.003*star.radius_km),rtol=2e-13,atol=2e-13)
    a=p.solve_interior(omega,rtol=1e-8)
    b=ref.solve_interior(omega,rtol=1e-8,normalization=[[2,1j],[.3,1]])
    # Compare normalized physical one-dimensional response lines, not phase.
    u=a["surface_state"];v=b["surface_state"]
    assert np.linalg.norm(np.outer(u,u.conj())-np.outer(v,v.conj()))<2e-6
    assert a["match_residual"]<1e-7

def test_explicit_cowling_is_not_full_gr_weak_field(star):
    from compose_modes.polar import PolarOperator, fixed_metric_cowling
    from compose_modes.operators import cowling_rhs
    p=PolarOperator(star,"equilibrated",2)
    r=.6*star.radius_km;R=star.radius_km;x=r/R
    q=star.state_at_radius(r);w=2*math.pi*2100
    W,V=.03,-.012
    u,v=cowling_rhs(q,2,R**3*x**3*W,R**2*x**2*V,w)
    expected=[(u/R**2/x**2-3*W)/r,(v/R/x-2*V)/r]
    np.testing.assert_allclose(fixed_metric_cowling(q,2,R,w,W,V),expected,rtol=1e-13,atol=1e-14)
