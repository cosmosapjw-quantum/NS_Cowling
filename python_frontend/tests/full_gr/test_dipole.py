"""G06 exceptional dipole: direct equations, gauge and stationary currents."""
import math
import numpy as np
import pytest
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel

@pytest.fixture(scope="module")
def star():
    return solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
        completion="declared_analytic_to_zero"),central_h=.15)

def test_dipole_pure_gauge_and_center(star):
    from compose_modes.dipole import DipoleProblem
    p=DipoleProblem(star,"equilibrated",True)
    q=star.state_at_radius(star.radius_km*.45)
    w=2*math.pi*2500/299792.458
    y=p.gauge_vector(q,w)
    assert np.linalg.norm(p.project_gauge_subspace(q,w,y))<1e-12
    assert np.linalg.norm(p.project_gauge_subspace(q,w,y+np.array([.1,.2,0.])))>.1
    a=p.center_state(w,1.,0.,1e-3)
    c=p.center_state(w,1.,0.,5e-4)
    assert a[2]==pytest.approx(c[2],rel=2e-5)
    assert p.center_regularity(1.,1.) and not p.center_regularity(1.,-.5)

def test_stationary_dipole(star):
    from compose_modes.zero_frequency import solve_stationary_axial,zero_frequency_sector
    a=solve_stationary_axial(star,[1e-5,3e-6],mesh=64)
    assert a.kind=="STATIONARY_AXIAL_CURRENT" and a.omega==0
    assert abs(a.surface_residual)<1e-8
    assert a.angular_momentum!=0 and a.news_flux==0
    assert zero_frequency_sector(star,"equilibrated").polar_current_allowed
    assert not zero_frequency_sector(star,"frozen").polar_current_allowed

def test_native_and_real_internal_dipole(star):
    import os
    from compose_modes.dipole import DipoleProblem,NativeDipoleKernel,DipoleError
    from compose_modes.zero_frequency import solve_stationary_axial
    k=NativeDipoleKernel(os.environ["G06_NATIVE_KERNEL"])
    p=DipoleProblem(star,"equilibrated",native=k)
    q=star.state_at_radius(star.radius_km*.45)
    w=2*math.pi*1750/299792.458
    y=np.array([.001,-.0004,.01])
    py=DipoleProblem(star,"equilibrated").bulk(q,w,y)
    na=p.bulk(q,w,y)
    np.testing.assert_allclose(py[0],na[0],rtol=1e-12,atol=1e-12)
    assert py[1]==pytest.approx(na[1],rel=1e-12,abs=1e-12)
    with pytest.raises(DipoleError,match="ZERO_FREQUENCY"):
        p.bulk(q,0.,y)
    mode=p.solve((1.74,1.75),center_fraction=.004,surface_fraction=.0002,rtol=1e-7)
    assert mode.kind=="COM_FIXED_INTERNAL_POLAR"
    assert mode.frequency_khz==pytest.approx(1.74522,rel=3e-4)
    assert mode.match_residual<1e-7 and mode.news_flux==0
    assert max(abs(x["gauge_quotient"][0]) for x in mode.profile)>.01
    a=solve_stationary_axial(star,[1e-5,3e-6],mesh=48,native=k)
    assert a.angular_momentum==pytest.approx(a.angular_momentum_integral,rel=1e-6)

def test_stationary_polar_velocity_basis(star):
    from compose_modes.zero_frequency import stationary_polar_profile
    from compose_modes.dipole import DipoleError
    r=star.radius_km*.4
    z=stationary_polar_profile(star,"equilibrated",r,[1e-5,2e-6])
    assert z["u"]!=0 and z["v"]!=0 and z["h_tr"]!=0
    assert abs(z["advection_constraint"])<1e-14
    with pytest.raises(DipoleError,match="BUOYANCY"):
        stationary_polar_profile(star,"frozen",r,[1e-5,2e-6])
