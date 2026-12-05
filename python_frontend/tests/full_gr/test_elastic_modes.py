import math,os
import numpy as np
import pytest
from compose_modes.elastic import (ElasticMaterial,ElasticError,ElasticAxialProblem,
    strain_stress,local_speeds,traction_jump,NativeElasticKernel,
    torsional_cowling,polar_cowling,sa_rhs,fluid_to_solid,solid_to_fluid)
from compose_modes.material import MaterialModel
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.axial import AxialOperator
from compose_modes.exterior import line_distance
@pytest.fixture(scope="module")
def star():
    return solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),completion="declared_analytic_to_zero"),central_h=.15,max_step_h=.01)
def mat(b,lo=.8,hi=.98,s=1e-4):
    return ElasticMaterial(b,lo,hi,s,material_metric="relaxed_pullback",prestress="zero",slip_policy="free_tangential_slip")
def test_strain_local_and_traction():
    S=np.array([[2.,1.,0.],[1.,-1.,3.],[0.,3.,-1.]])
    assert np.allclose(strain_stress(S,2.),-2*S)
    assert np.trace(strain_stress(np.eye(3),2.))==0
    assert local_speeds(2.,.02,.3)==pytest.approx((.01,.3+4*.01/3))
    assert np.linalg.norm(traction_jump(0.,0.,np.eye(3)*0,np.zeros((3,3)),[1,0,0]))==0
    with pytest.raises(ElasticError):local_speeds(1.,1.,.3)
def test_bad_material(star):
    for args in [(.8,.8,1e-4),(.8,.98,-1e-4),(.8,1.,1e-4)]:
        with pytest.raises(ElasticError):mat(star,*args)
    with pytest.raises(ElasticError):ElasticMaterial(star,.8,.98,1e-4,material_metric="unspecified",prestress="zero",slip_policy="free_tangential_slip")
def test_zero_shear_chart(star):
    a=ElasticAxialProblem(mat(star,s=0),2,radial_points=20)
    om=.12*299792.458/star.radius_km
    ref=AxialOperator(star,2).propagate_regular(om,mesh=32,profile_points=5)
    assert a.dimension==2
    assert line_distance(a.fluid_response(om),ref["surface_state"])<1e-8
    with pytest.raises(ElasticError):a.matrix(.12)
def test_cowling_scaling_and_rigid(star):
    a=torsional_cowling(mat(star),2,32,3)
    b=torsional_cowling(mat(star,s=4e-4),2,32,3)
    assert np.allclose(b["w"],2*a["w"],rtol=1e-8)
    assert a["w"][0]>0 and a["w"][1]>a["w"][0]
    assert torsional_cowling(mat(star),1,32,2)["w"][0]==0
    thin=torsional_cowling(mat(star,.969,.97),2,16,1)
    q=star.state_at_radius(.9695*star.radius_km)
    expect=math.exp(q.Phi)*math.sqrt(4e-4)/.9695
    assert abs(thin["w"][0]/expect-1)<1e-3
def test_native_point(star):
    p=NativeElasticKernel(os.environ["G25_NATIVE_KERNEL"])
    q=star.state_at_radius(.9*star.radius_km);F=math.exp(q.Phi-q.Lambda);A=math.exp(2*q.Phi);H=(q.epsilon+q.pressure)*star.radius_km**2
    v=np.array([1+2j,3-1j,4+3j,5-2j])*1e-4
    assert np.allclose(p.rhs(2,.9,.1-.01j,F,A,H,H*1e-4,v),sa_rhs(2,.9,.1-.01j,F,A,H,H*1e-4,v),rtol=1e-13,atol=1e-13)
    assert np.allclose(p.stress(np.eye(3)*2,.01),np.zeros((3,3)))
def test_coupled_real_branch(star):
    m=mat(star);c=torsional_cowling(m,2,32,1)
    p=ElasticAxialProblem(m,2,radial_points=32,mesh=24,rtol=2e-9)
    z=p.locate(float(c["w"][0]),real_only=True)
    assert abs(z["w"].real/c["w"][0]-1)<.04
    assert z["surface_traction_relative"]<1e-6
    assert z["character"]["damping_status"]=="DAMPING_UNRESOLVED"
    assert z["character"]["Imomega_rad_s"] is None
def test_polar_cowling_matrix(star):
    z=polar_cowling(mat(star),2,mesh=40)
    assert np.isfinite(z["lambda"]).all() and z["lambda"][0]>-1e-8
    assert z["mass_min"]>0 and z["symmetry_residual"]<1e-12
    assert z["tangential_dofs"]>z["radial_dofs"]

def test_zero_shear_acoustic_rank(star):
    from compose_modes.elastic import fluid_cowling_acoustic
    z=polar_cowling(mat(star,s=0),2,mesh=64,compression_projection=True)
    ref=fluid_cowling_acoustic(star,2,mesh=128,nmode=3)
    pos=z["lambda"][z["lambda"]>1e-7]
    assert z["nullity"]>=60
    assert np.allclose(pos[:3],ref["lambda"],rtol=.03)
