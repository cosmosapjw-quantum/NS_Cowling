"""G08 axial master and stationary source regression."""
import math
import numpy as np
import pytest
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel
from compose_modes.operators import vacuum_axial_potential,C_KM

@pytest.fixture(scope="module")
def star():
    return solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
        completion="declared_analytic_to_zero"),central_h=.15,max_step_h=.01)

def test_axial_wave(star):
    from compose_modes.axial import AxialOperator,AxialError
    o=AxialOperator(star,2)
    r=star.radius_km*1.4
    assert o.axial_potential(r)==pytest.approx(vacuum_axial_potential(star.state_at_radius(r),2))
    omega=2*math.pi*(5000-50j)
    a=o.propagate_regular(omega,r0_fraction=.002)
    assert a["kind"]=="REGULAR_AXIAL_RESPONSE_NOT_QNM"
    assert np.all(np.isfinite(a["surface_state"]))
    assert np.linalg.norm(a["surface_state"])>0
    assert a["diagnostic_only"] is False
    with pytest.raises(AxialError,match="ZERO_FREQUENCY"):
        o.axial_regular_basis(0.,star.radius_km*.002)
    with pytest.raises(AxialError,match="ell"):
        AxialOperator(star,1)
    assert o.log_derivative([0.,1.])["kind"]=="CHART_POLE"

def test_stationary(star):
    from compose_modes.axial import AxialOperator
    o=AxialOperator(star,3)
    a=o.stationary_axial_current([1e-5,-2e-6],closure="frozen_composition")
    assert a["kind"]=="STATIONARY_AXIAL_CURRENT" and a["omega"]==0.
    assert a["angular_momentum_geom_km2"]==0.
    assert abs(a["surface_residual"])<1e-10
    assert a["exterior_current_multipole"]!=0.
    assert a["physical_degeneracy"]=="UNRESOLVED_NULLSPACE"

def test_native_complex_and_interface(star):
    import os
    from compose_modes.axial import AxialOperator,NativeAxialKernel
    k=NativeAxialKernel(os.environ["G08_NATIVE_KERNEL"])
    o=AxialOperator(star,4,native=k);p=AxialOperator(star,4)
    omega=2*math.pi*(6100-40j);x=.48;y=np.array([.21+.03j,-.11+.07j])
    np.testing.assert_allclose(o.coeff(x),p.coeff(x),rtol=1e-14,atol=1e-14)
    for reg in (False,True):
        np.testing.assert_allclose(o.rhs(x,omega,y,regular=reg),p.rhs(x,omega,y,regular=reg),rtol=1e-13,atol=1e-13)
    assert o.tortoise(star.radius_km*1.8)==pytest.approx(p.tortoise(star.radius_km*1.8),rel=1e-13)
    eos=BackgroundEOS.piecewise_css()
    b=solve_background(eos,central_h=.15,max_step_h=.01)
    o=AxialOperator(b,2,native=k);z=o.propagate_regular(omega)
    assert len(z["joins"])==2
    assert max(j["relative"] for j in z["joins"])<1e-13
    for j in z["joins"]:
        inner=o.reconstruct(j["x"],omega,j["inner"],side="interior" if j["x"]==1 else "high")
        outer=o.reconstruct(j["x"],omega,j["outer"],side="exterior" if j["x"]==1 else "low")
        assert inner["h0"]==pytest.approx(outer["h0"],rel=1e-12)
        assert inner["extrinsic_tA"]==pytest.approx(outer["extrinsic_tA"],rel=1e-12)
