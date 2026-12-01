import numpy as np
import pytest
from compose_modes.error_budget import (ErrorBudget, ErrorComponent, AccuracyDecision, PhysicalDomain,
    evaluate_budget, simple_root_diagnostic, compare_reference, signed_radial_interval,
    determinant_diagnostic, BudgetError, REQUIRED_NUMERICAL)

def domain(**kw):
    x=dict(model="KR3",closure="equilibrated",sector="polar",ell=2,
           boundary="retarded_outgoing",sheet="right_upper_ray",unit="rad/s",
           time_sign=-1,root_anchor="local A",normalization="infinity")
    x.update(kw);return PhysicalDomain(**x)

def components():
    return {k:ErrorComponent(k,0.00001,0.00001,"MEASURED","paired refinement",k) for k in REQUIRED_NUMERICAL}

def test_unknown_and_sign():
    c=components();c["surface"]=ErrorComponent("surface",None,None,"UNKNOWN","no experiment","")
    b=ErrorBudget(100.,-1e-6,c,{"status":"SIMPLE_LOCAL"},domain(),True)
    d=evaluate_budget(b,target_real=.01,target_imag=.001)
    assert d.frequency_status=="NUMERICALLY_UNRESOLVED" and d.damping_status=="DAMPING_UNRESOLVED"
    assert d.time_seconds is None and "surface" in d.unknown_real
    b=ErrorBudget(100.,-1e-6,components(),{"status":"SIMPLE_LOCAL"},domain(),True)
    d=evaluate_budget(b,target_real=.01,target_imag=.001)
    assert d.frequency_status=="RESOLVED_EMPIRICALLY"
    assert d.imag_interval[0]<0<d.imag_interval[1] and d.time_seconds is None

def test_model_and_reference_identity():
    d=domain()
    z=compare_reference(d,domain(closure="frozen"),1-1j,1-1j,real_error=0,imag_error=0)
    assert z["status"]=="MODEL_MISMATCH"
    z=compare_reference(d,domain(unit="Hz"),1-1j,1-1j,real_error=0,imag_error=0)
    assert z["status"]=="UNIT_MISMATCH"
    z=compare_reference(d,d,1-1j,1-1j,real_error=0,imag_error=None,contaminated=True)
    assert z["status"]=="REFERENCE_UNRESOLVED"
    z=compare_reference(d,d,1-1j,1-1j,real_error=0,imag_error=None)
    assert z["real"]==0 and z["imag"] is None

def test_near_double():
    p=lambda z:np.array([[z,1],[0,z]],complex)
    a=simple_root_diagnostic(p,0j,1e-5,separation_radius=.001)
    assert a["status"]=="CONDITIONING_UNRESOLVED"
    p=lambda z:np.diag([z-1,1.])
    a=simple_root_diagnostic(p,1+1e-7j,1e-5,separation_radius=.01)
    assert a["status"]=="SIMPLE_LOCAL" and abs(a["correction"]+1e-7j)<1e-10
    a=simple_root_diagnostic(lambda z:np.diag([z*z-1e-12,1]),1e-6,1e-5,separation_radius=.01)
    assert a["status"]=="CONDITIONING_UNRESOLVED"

def test_signed_radial_and_exact_zero():
    z=signed_radial_interval(1e-10,2e-10,scale=4.)
    assert z["status"]=="NEUTRAL_UNRESOLVED" and z["growth_time"] is None
    z=signed_radial_interval(-1.,.01,scale=4.)
    assert z["status"]=="UNSTABLE_EMPIRICAL" and z["growth_time"]==pytest.approx(.5)
    z=signed_radial_interval(0.,0.,scale=4.)
    assert z["status"]=="NEUTRAL_UNRESOLVED"

def test_analytic_scaling():
    f=lambda z:z-1
    a=determinant_diagnostic(f,1.0001,1e-6)
    b=determinant_diagnostic(lambda z:np.exp(20*(z-1))*f(z),1.0001,1e-6)
    assert a["residual"]!=b["residual"] and abs(a["correction"]-b["correction"])>1e-9
    assert abs(b["correction"]+1e-4)<3e-7

def test_reference_compatibility_not_accuracy_or_statistical_independence():
    d=domain()
    z=compare_reference(d,d,100-1j,100.1-1.1j,real_error=.2,imag_error=.3,real_target=.01,imag_target=.01)
    assert z["real_status"]=="COMPATIBLE_LOW_RESOLUTION"
    assert z["imag_status"]=="COMPATIBLE_LOW_RESOLUTION"
    assert z["status"]=="REFERENCE_COMPATIBLE_LOW_RESOLUTION"
    z=compare_reference(d,d,100-1j,101-1j,real_error=.2,imag_error=.001,real_target=.01,imag_target=.01)
    assert z["real_status"]=="REFERENCE_DISAGREEMENT"

def test_unknown_cannot_be_zero():
    with pytest.raises(BudgetError):
        ErrorComponent("center",0.,0.,"UNKNOWN","missing","")
