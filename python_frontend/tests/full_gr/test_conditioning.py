"""G12 low-frequency chart, scaling and error-policy contracts."""
import math,os
import numpy as np
import pytest
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel
from compose_modes.polar import PolarOperator,coefficients
from compose_modes.operators import C_KM

@pytest.fixture(scope="module")
def star():
    return solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
        completion="declared_analytic_to_zero"),central_h=.15,max_step_h=.01)

def test_low_chart_preserves_physical_state(star):
    from compose_modes.lowfreq import LowFrequencyPolar
    p=LowFrequencyPolar(star,"equilibrated",2)
    q=star.state_at_radius(.3*star.radius_km);w=.3-.002j;om=w*C_KM/star.radius_km
    z=np.array([.05+.01j,.07,.16,-.09])
    a=p.bulk_low(q,om,z)
    v=PolarOperator(star,"equilibrated",2).bulk(q,om,a["ld_state"])
    assert a["H0"]==pytest.approx(v["H0"],rel=1e-12)
    assert z[3]==pytest.approx(v["V"],rel=1e-12)
    np.testing.assert_allclose(a["rhs"][:3],v["rhs"][:3],rtol=1e-11)
    b=p.bulk_low(q,0.,z)
    assert np.isfinite(b["rhs"]).all() and b["status"]=="BAROTROPIC_FINITE_DISPLACEMENT_LIMIT"

def test_damping_unresolved_and_model_absence():
    from compose_modes.precision_policy import damping_estimate
    a=damping_estimate(2-1e-10j,{"interior":1e-10,"exterior":1e-11})
    assert a.status=="DAMPING_UNRESOLVED" and a.time_seconds is None
    assert a.sign_interval[0]<0<a.sign_interval[1]
    b=damping_estimate(2-1j,{"interior":1e-4})
    assert b.status=="DAMPING_RESOLVED_EMPIRICAL" and b.time_seconds==1
    c=damping_estimate(2+0j,{},absence_reason="spherical_radial_gravitational_radiation")
    assert c.status=="ABSENT_BY_MODEL" and c.time_seconds is None

def test_phase_budget_and_collapse():
    from compose_modes.precision_policy import ConditioningPolicy,phase_mesh,scaled_columns
    p=ConditioningPolicy()
    a=phase_mesh(30.,1.5,0.,1.,p)
    assert a["status"]=="RESOLUTION_PLANNED" and a["phase_per_cell"]<=p.phase_resolution
    z=scaled_columns(np.array([[1.,1.],[0.,1e-15]]),p)
    assert z["status"]=="NUMERICALLY_UNRESOLVED"
    assert phase_mesh(1e8,2.,0.,1.,p)["status"]=="NUMERICALLY_UNRESOLVED"

def test_actual_native_zero_and_buoyancy(star):
    from compose_modes.lowfreq import LowFrequencyPolar,NativeLowFrequencyKernel,zero_frequency_local_constraints,PolarError
    n=NativeLowFrequencyKernel(os.environ["G12_LOW_NATIVE"])
    p=LowFrequencyPolar(star,"equilibrated",2,low_native=n)
    q=star.state_at_radius(.3*star.radius_km);y=np.array([.05+.01j,.07,.16,-.09])
    a=p.bulk_low(q,0.,y);b=LowFrequencyPolar(star,"equilibrated",2).bulk_low(q,0.,y)
    np.testing.assert_allclose(a["rhs"],b["rhs"],rtol=1e-13)
    assert zero_frequency_local_constraints(p,q,y)["constraint"]==0
    p=LowFrequencyPolar(star,"frozen_composition",2)
    with pytest.raises(PolarError,match="ZERO_FREQUENCY_STRATIFIED"):
        p.bulk_low(q,0.,y)
    z=zero_frequency_local_constraints(p,q,y)
    assert z["discriminant"]>0 and abs(z["constraint"])>1e-6

def test_scaled_native_and_precision_exhaustion():
    from compose_modes.scaled_propagation import NativeScaledKernel
    from compose_modes.precision_policy import solve_with_error_budget
    p=NativeScaledKernel(os.environ["G12_SCALED_NATIVE"])
    A=np.array([[1e-180,1e100],[1j*1e-180,2e100]])
    b,s=p.equilibrate(A)
    np.testing.assert_allclose(np.linalg.norm(b,axis=0),np.ones(2),rtol=1e-13)
    np.testing.assert_allclose(b*s,A,rtol=1e-13)
    a=solve_with_error_budget(lambda d:dict(omega=1+1e-15j,real_error=1e-10,imag_errors={"fixed_cut":1e-13}),
        target_real=1e-8,target_imag=1e-14)
    assert a["status"]=="NUMERICALLY_UNRESOLVED" and len(a["attempts"])==3

def test_python_column_equilibration_and_invalid_frequency(star):
    from compose_modes.precision_policy import scaled_columns,choose_chart,ConditioningError
    A=np.array([[1e-180,1e100],[1j*1e-180,2e100]])
    v=scaled_columns(A)
    assert v["status"]=="RANK_RESOLVED_NUMERICALLY"
    np.testing.assert_allclose(v["matrix"]*v["column_scale"],A,rtol=1e-13)
    with pytest.raises(ConditioningError,match="finite frequency"):
        choose_chart(float("nan"),star)
