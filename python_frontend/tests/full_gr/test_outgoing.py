"""G10 outgoing boundary, no stellar roots."""
import math
import numpy as np
import pytest
from compose_modes.operators import C_KM

def test_outgoing_sheet_and_flux():
    from compose_modes.exterior import ExteriorProblem,ExteriorError
    p=ExteriorProblem(2.,2,"axial")
    om=.3*C_KM/2
    a=p.exterior_dtn(om,12.)
    assert a["status"]=="AGREE_SCOPED"
    assert a["comparison_error"]<2e-6
    assert np.imag(a["state"][0].conjugate()*a["state"][1])==pytest.approx(.3,rel=2e-7)
    with pytest.raises(ExteriorError,match="BRANCH_CUT"):
        p.outgoing_subspace(-.3j*C_KM/2,12.)
    with pytest.raises(ExteriorError,match="ell"):
        ExteriorProblem(2.,1,"axial")

def test_damped_polar_and_chart():
    from compose_modes.exterior import ExteriorProblem,projective_chart
    p=ExteriorProblem(2.,2,"polar")
    om=(.25-.35j)*C_KM/2
    a=p.exterior_dtn(om,10.)
    assert a["status"]=="AGREE_SCOPED"
    assert a["comparison_error"]<2e-6
    assert a["state"].shape==(2,)
    assert projective_chart([0.,1.])["kind"]=="DTN_CHART_POLE"
    assert p.plane_wave(om,10.)["status"]=="FINITE_RADIUS_APPROXIMATION_NOT_OUTGOING"

def test_native_and_surface_adapter():
    import os
    from compose_modes.exterior import ExteriorProblem,NativeExteriorKernel,line_distance,ExteriorError
    from compose_modes.background import BackgroundEOS,solve_background
    from compose_modes.polar import PolarOperator
    k=NativeExteriorKernel(os.environ["G10_NATIVE_KERNEL"])
    p=ExteriorProblem(2.,3,"polar",native=k)
    q=ExteriorProblem(2.,3,"polar")
    om=(.35-.84j)*C_KM/2
    a=p.contour(om,10.);b=q.contour(om,10.)
    assert line_distance(a["state"],b["state"])<1e-11
    np.testing.assert_allclose(a["state"],b["state"],rtol=1e-9)
    bg=solve_background(BackgroundEOS.piecewise_css(),central_h=.07)
    p=ExteriorProblem.from_background(bg,2,"axial",native=k)
    omega=.25*C_KM/p.M;z=p.exterior_dtn(omega,bg.radius_km)
    assert z["status"]=="AGREE_SCOPED"
    x=p.surface_line_R(bg,z)
    assert x[1]==pytest.approx(z["state"][1]*bg.radius_km/p.M)
    bad=solve_background(BackgroundEOS.piecewise_css(),central_h=.07,surface_policy="truncated",surface_h=.01)
    with pytest.raises(ExteriorError,match="BLOCKED_INPUT"):
        ExteriorProblem.from_background(bad,2,"polar")

def test_located_exterior_dirichlet_zero_not_qnm():
    from compose_modes.exterior import ExteriorProblem
    p=ExteriorProblem(1.,2,"axial")
    k=.12245664880652275-.15015518303461803j
    a=p.exterior_dtn(k*C_KM,8.,contour_options=dict(rtol=2e-12,order=20),collocation_options=dict(points=112))
    assert a["status"]=="AGREE_SCOPED"
    assert a["chart"]["kind"]=="DTN_CHART_POLE"
    assert a["dtn_km_inverse"] is None
    assert abs(a["state"][1])>.1 and not a["physical_qnm"]
    assert abs(a["chart"]["inverse_chart"])<1e-8
    assert p.exterior_residual_and_poles()["stellar_root_status"]=="NOT_RUN"

def test_low_frequency_normalization_reject_and_refine():
    from compose_modes.exterior import ExteriorProblem,ExteriorError
    p=ExteriorProblem(1.,4,"axial")
    om=(.015-.0001j)*C_KM
    a=p.exterior_dtn(om,5.)
    assert a["status"]=="UNRESOLVED_OUTGOING"
    assert a["normalization_error"]>1e-3
    b=p.exterior_dtn(om,5.,collocation_options=dict(points=128,scale=20.))
    assert b["status"]=="AGREE_SCOPED"
    with pytest.raises(ExteriorError,match="LOG_BRANCH"):
        p.tortoise(1.)
    with pytest.raises(ExteriorError,match="decaying"):
        p.contour((.35-.84j)*C_KM,5.,theta=0.)
