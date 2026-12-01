"""G04 covariant point operator and radial on-shell contract."""
import pytest

def test_radial_onshell_nontrivial_metric_and_matter():
    from compose_modes.operators import EquationContract,RadialData
    from compose_modes.background import BackgroundEOS,solve_background
    from compose_modes.material import MaterialModel
    b=solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
        completion="declared_analytic_to_zero"),central_h=.2)
    c=EquationContract(b,"equilibrated",0,0,"polar")
    out=c.constraint_residual(RadialData(.01+0.003j,-1e-7j),20000.-3j,b.radius_km*.55)
    assert out["max_scaled_einstein_residual"]<2e-10
    assert abs(out["metric_variations"]["delta_lambda"])>0
    assert abs(out["matter_variations"]["delta_pressure"])>0

import numpy as np
import math,os
from dataclasses import replace
from pathlib import Path
from compose_modes.operators import (Jet,NativeOperator,EquationContract,RadialData,EquationError,
    linearize,nonlinear_einstein,metric_inverse,spherical_metric_jet,zero_jet,
    matter_perturbation_map,varied_divergence,mixed_divergence,cowling_rhs,orthonormal,KAPPA)
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel
from compose_modes.conventions import CANONICAL,Signature,TimePhase,convert
@pytest.fixture(scope="module")
def native():
    return NativeOperator(os.environ["G04_NATIVE_KERNEL"])
@pytest.fixture(scope="module")
def star():
    return solve_background(BackgroundEOS.from_material(MaterialModel.analytic(),
        completion="declared_analytic_to_zero"),central_h=.23)

def test_radial_baryon_residual_present(star,native):
    c=EquationContract(star,"frozen_composition",0,0,"polar",native=native)
    z=c.constraint_residual(RadialData(.012-.004j,1e-7+2e-8j),12345.+3j,star.radius_km*.63)
    assert "baryon_residual" in z
    assert abs(z["baryon_residual"])<1e-12

def test_general_metric_independent_complex_step(native):
    rng=np.random.default_rng(20261201)
    g=np.diag([-1.7,1.3,1.4,1.6]);g[0,2]=g[2,0]=.09
    def symmetric(x):return (x+np.swapaxes(x,-1,-2))/2
    d=symmetric(rng.normal(size=(4,4,4))*.04)
    dd=symmetric(rng.normal(size=(4,4,4,4))*.03);dd=(dd+dd.swapaxes(0,1))/2
    h=symmetric(rng.normal(size=(4,4))*.02)
    dh=symmetric(rng.normal(size=(4,4,4))*.02)
    ddh=symmetric(rng.normal(size=(4,4,4,4))*.02);ddh=(ddh+ddh.swapaxes(0,1))/2
    a=Jet(g,d,dd);b=Jet(h,dh,ddh)
    oracle=nonlinear_einstein(g+1e-25j*h,d+1e-25j*dh,dd+1e-25j*ddh).imag/1e-25
    p=linearize(a,b);f=native.evaluate(a,b)
    np.testing.assert_allclose(p["delta_G"],oracle,rtol=2e-13,atol=1e-14)
    np.testing.assert_allclose(f["delta_G"],oracle,rtol=2e-13,atol=1e-14)
    np.testing.assert_allclose(f["delta_Gamma"],p["delta_Gamma"],rtol=2e-13,atol=1e-14)

@pytest.mark.parametrize("closure",["equilibrated","frozen_composition"])
@pytest.mark.parametrize("fraction",[.03,.2,.5,.8,.97])
def test_radial_all_components_native(star,native,closure,fraction):
    c=EquationContract(star,closure,0,0,"polar",native=native)
    out=c.constraint_residual(RadialData(.011+0.002j,-2e-7+1e-8j,.0003j),15000.-.2j,star.radius_km*fraction)
    assert out["max_scaled_einstein_residual"]<2e-10
    assert abs(out["euler_residual"])<1e-12
    assert abs(out["normalization_residual"])<1e-12
    assert out["background_residual"]<1e-12
    py=linearize(out["metric"],out["perturbation"])
    nt=native.evaluate(out["metric"],out["perturbation"])
    np.testing.assert_allclose(nt["delta_G"],py["delta_G"],rtol=2e-10,atol=1e-12)
    # b'' is an arbitrary unused local jet in areal radial gauge.
    h=out["perturbation"];dd=h.second.copy();dd[1,1,1,1]+=123.456-4j
    alt=native.evaluate(out["metric"],Jet(h.value,h.first,dd))
    np.testing.assert_allclose(alt["delta_G"],nt["delta_G"],rtol=2e-9,atol=1e-11)

def test_vacuum_and_invalid_conventions(star,native):
    q=star.state_at_radius(2*star.radius_km)
    g=spherical_metric_jet(q,1.1)
    z=native.evaluate(g,zero_jet())
    assert np.max(abs(orthonormal(z["G"],g.value)))<1e-13
    assert not z["delta_G"].any()
    for conv in (replace(CANONICAL,signature=Signature.PLUS_MINUS),replace(CANONICAL,time_phase=TimePhase.PLUS_I)):
        with pytest.raises(EquationError):EquationContract(star,"equilibrated",0,0,"polar",conv)
    with pytest.raises(EquationError):EquationContract(star,"finite_rate",0,0,"polar")
    for l,m,p in ((1,0,"polar"),(1,0,"axial"),(2,0,"polar"),(2,0,"axial")):
        c=EquationContract(star,"equilibrated",l,m,p)
        with pytest.raises(EquationError,match="UNSUPPORTED_SECTOR"):
            c.constraint_residual(RadialData(.01,1e-7),1000.,star.radius_km*.5)
    c=EquationContract(star,"equilibrated",0,0,"polar")
    with pytest.raises(EquationError,match="zero-frequency"):c.constraint_residual(RadialData(.01,1e-7),0.,star.radius_km*.5)
    for r in (0.,star.radius_km):
        with pytest.raises(EquationError):c.constraint_residual(RadialData(.01,1e-7),1000.,r)

def test_missing_frozen_bulk_not_substituted(native):
    b=solve_background(BackgroundEOS.piecewise_css(),central_h=.35)
    c=EquationContract(b,"frozen_composition",0,0,"polar",native=native)
    with pytest.raises(EquationError,match="INPUT_UNDERSPECIFIED"):
        c.constraint_residual(RadialData(.01,1e-7),1000.,b.radius_km*.5)

def test_units_and_frequency_mutation(star,native):
    for dim,a,b,x in (("length","m","km",12234.),("pressure","Pa","geom_km^-2",2e34),
       ("energy_density","J/m^3","geom_km^-2",1e35),
       ("gravitational_mass","kg","geom_km",2e30),("frequency","rad/s","omega_over_c_km^-1",12345.-3j)):
        assert convert(convert(x,dim,a,b),dim,b,a)==pytest.approx(x,rel=5e-14)
    c=EquationContract(star,"equilibrated",0,0,"polar",native=native)
    z=c.constraint_residual(RadialData(.01+1e-3j,2e-7),20000.,star.radius_km*.6)
    h=z["perturbation"];d=h.first.copy();dd=h.second.copy()
    d[0]*=2*math.pi;dd[0,0]*=(2*math.pi)**2;dd[0,1:]*=2*math.pi;dd[1:,0]*=2*math.pi
    wrong=native.evaluate(z["metric"],Jet(h.value,d,dd))["delta_G"]-KAPPA*z["matter_variations"]["delta_T"]
    assert np.max(abs(orthonormal(wrong,z["metric"].value)))>1e-8
    d=h.first.copy();dd=h.second.copy()
    d[0]*=-1;dd[0,1:]*=-1;dd[1:,0]*=-1
    wrong=native.evaluate(z["metric"],Jet(h.value,d,dd))["delta_G"]-KAPPA*z["matter_variations"]["delta_T"]
    assert np.max(abs(orthonormal(wrong,z["metric"].value)))>1e-8

def test_invalid_jet(native):
    g=np.eye(4);z=zero_jet()
    with pytest.raises(EquationError,match="signature"):native.evaluate(Jet(g,z.first,z.second),z)
    g[0,0]=-1.;d=z.first.copy();d[0,1,2]=1
    with pytest.raises(EquationError,match="symmetry"):native.evaluate(Jet(g,d,z.second),z)

def test_sector_counts_and_stationary_exception():
    from compose_modes.operators import sector_dimensions
    rows=[(0,"polar",2,1,1),(1,"polar",4,2,2),(2,"polar",4,2,2),(2,"axial",2,1,1),(1,"axial",0,0,0)]
    for l,p,n,c,b in rows:
        d=sector_dimensions(l,0,p,omega=1000.)
        assert d["radial_order"]==n and d["regular_dimension"]==c and d["independent_boundary_conditions"]==b
        assert c==b
        assert d["sector_BVP_implemented"] is False
        z=sector_dimensions(l,0,p,omega=0.)
        assert z["radial_order"] is None and z["status"]=="UNRESOLVED_NULLSPACE"

def test_generic_tensor_residual_is_not_artificially_zero(native):
    from compose_modes.operators import tensor_residual
    g=Jet(np.diag([-1.,1.,1.,1.]),np.zeros((4,4,4)),np.zeros((4,4,4,4)))
    dd=g.second.copy();dd[1,1,0,0]=.04
    h=Jet(np.zeros((4,4)),np.zeros((4,4,4)),dd)
    out=tensor_residual(g,h,np.zeros((4,4)),np.zeros((4,4)),native=native)
    assert np.max(abs(out["delta_E"]))>.01

def test_exact_interface_does_not_become_smooth_bulk():
    b=solve_background(BackgroundEOS.piecewise_css(),central_h=.35)
    r=b.interface_states()[0]["inner"]["r_km"]
    c=EquationContract(b,"equilibrated",0,0,"polar")
    with pytest.raises(EquationError,match="INTERFACE_REQUIRED"):
        c.constraint_residual(RadialData(.01,1e-7),1000.,r)

def test_g03_background_derivative_missing(star):
    q=star.state_at_radius(.5*star.radius_km)
    with pytest.raises(EquationError,match="INPUT_UNDERSPECIFIED"):spherical_metric_jet(replace(q,de_dr=None),1.1)

def test_equation_ledger_and_fixed_successor_overlay():
    import json,runpy,hashlib
    from compose_modes.operators import sector_dimensions,VERSION
    root=Path(__file__).resolve().parents[3]
    spec=json.loads((root/"theory/fullgr/conventions.json").read_text())
    assert spec["schema"]==VERSION and spec["canonical_fingerprint"]==CANONICAL.fingerprint()
    assert spec["source_chart_counts"]==[sector_dimensions(l,0,p,omega=1000.) for l,p in ((0,"polar"),(1,"polar"),(1,"axial"),(2,"polar"),(2,"axial"))]
    assert spec["implementation"]["python"]==hashlib.sha256((root/"python_frontend/compose_modes/operators.py").read_bytes()).hexdigest()
    m=runpy.run_path(str(root/"scripts/validate_full_gr_epoch.py"))
    d=m["read"](root/"specs/full_gr/dag_lock.json")
    s=m["g04_completed_overlay"](d)
    assert m["verify_current_overlay"](d,s)==s and s["next_node"]=="G05"
    assert s["acceptance_counts"]=={"PASS_SCOPED":20,"NOT_RUN":108}
    assert s["scientific_solver_execution"]=="NOT_RUN" and s["release"]=="NOT_CERTIFIED"
    assert [k for k,v in s["nodes"].items() if v=="READY"]==["G05","G06","G07","G08","G09","G10","G20"]
    s["nodes"]["G11"]="READY"
    with pytest.raises(ValueError):m["verify_current_overlay"](d,s)
