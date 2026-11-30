"""N04 operator/boundary contract, genuine native regressions."""
import ctypes as ct
import math, json, os
from pathlib import Path
import numpy as np
import pytest
from compose_eos import stellar_cowling_native as native
from compose_eos.stellar_cowling import scaled_rhs_radius, CowlingSettings
from test_units_and_contract import si_lib, point
from test_native_source_state import load,NCS
from compose_eos.stellar_cowling_tov_native import solve_tov_contract
from compose_eos.stellar_background import C_SI,G_SI,MEV_FM3_TO_PA,MEV_FM3_TO_GEOM_KM2
ROOT=Path(__file__).resolve().parents[3]
def segment(initial,omega=.04):
    x=np.array([0.,.1,.2,.3])
    values=np.asfortranarray([1+x, -.2+0*x,.1+0*x,.02+0*x,.4+0*x])
    d=np.asfortranarray(np.vstack([np.ones(4),np.zeros((4,4))]))
    targets=np.array([.05,.1]);out=np.full((2,2),np.nan,order="F");n=ct.c_int();st=ct.c_int(-1)
    with native._LOCK:
        dll=native._native_library()
        dll.cowling_native_setup(4,x,values,d,ct.byref(st))
        native._ACTIVE=None
        assert st.value==0
        dll.cowling_native_segment(omega,2,1e-9,1e-12,.001,10,2,targets,
             np.array(initial,dtype=float),out,ct.byref(n),ct.byref(st))
    return st.value,n.value,out
@pytest.mark.parametrize("initial",[[0.,0.],[1e-200,-1e-200]])
def test_amplitude_native_rejects_unresolvable_initial(initial):
    status,n,out=segment(initial)
    assert status!=0 and n==0
    assert np.all(out==0)

@pytest.mark.parametrize("model",["M2","M3"])
def test_equation_source_sound_speed_near_vacuum(model):
    from test_fortran_source_exact_cs2_20261120 import setup,evaluate
    eos,_=load(model)
    dll=setup(eos)
    gamma=eos.barotrope.surface.gamma
    for h in (0.,1e-20,1e-16,1e-12,1e-10):
        value,sector,status=evaluate(dll,h)
        assert status==0 and sector==1
        expected=(gamma-1)*(-math.expm1(-h))
        assert value==pytest.approx(expected,rel=2e-13,abs=0)

from compose_eos.cowling_operator_contract import (radial_rhs_native,center_coefficients,
    match_diagnostics,surface_diagnostics,profile_scale,kinetic_product,
    profile_kinetic_product,CowlingContractError)

def record(name,data):
    if os.environ.get("N04_EVIDENCE_DIR"):
        (Path(os.environ["N04_EVIDENCE_DIR"])/(name+".json")).write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")

@pytest.mark.parametrize("r,m,p,f",[(12000.,1.4,5e33,1800.),(6000.,.2,1e34,5000.),(12000.,.00008,1e26,5.)])
def test_equation_units_actual_si_native(si_lib,r,m,p,f):
    from compose_eos.stellar_background import M_SUN_KG
    mass=m*M_SUN_KG
    C=G_SI*mass/(C_SI**2*r)
    phi=.5*math.log1p(-2*C);lam=-phi
    w,v=.9,-.31
    x=point(si_lib,"n01_point",7,r,mass,p,math.tau*f,phi,lam,w*r**3,v*r**2)
    st=dict(r_km=r/1000,Phi=phi,lambda_metric=lam,dPhi_dr_km=x[2]*1000,cs2_over_c2=x[6])
    actual=radial_rhs_native(st,[w,v],f)
    ref=np.array([x[3]/r**3-3*w/r,x[4]/r**2-2*v/r])*1000
    np.testing.assert_allclose(actual,ref,rtol=5e-13,atol=1e-14)
    np.testing.assert_allclose(actual,scaled_rhs_radius(st,[w,v],math.tau*f/299792.458),rtol=5e-13,atol=1e-14)
    # W and V in SI convert by different powers; scaled ell=2 amplitudes agree.
    np.testing.assert_allclose([w*r**3/1e9,v*r**2/1e6],[w*(r/1000)**3,v*(r/1000)**2],rtol=5e-15)
    A=(math.tau*f/299792.458)**2*math.exp(lam-2*phi)*(r/1000)
    surf=[1.,-st["dPhi_dr_km"]/A]
    si=point(si_lib,"n01_surface",2,r,math.tau*f,phi,lam,x[2],r**3,surf[1]*r**2)
    got=surface_diagnostics(st,surf,f)
    assert got["term_relative"]<=5e-13 and abs(si[0])<=5e-13
    record("equation_"+str(int(f)),dict(native=actual.tolist(),SI_scaled=ref.tolist(),
        max_abs=float(np.max(abs(actual-ref))),surface=got,SI_surface=si.tolist()))

def test_equation_invalid_inputs():
    st=dict(r_km=1.,Phi=-.2,lambda_metric=.1,dPhi_dr_km=.02,cs2_over_c2=.4)
    for chi in (0.,-1.,1.01,np.nan):
        with pytest.raises(CowlingContractError):radial_rhs_native(dict(st,cs2_over_c2=chi),[1.,-.5],1000.)
    for f in (0.,-1.,np.nan,np.inf,1e-200,1e200):
        with pytest.raises(CowlingContractError):radial_rhs_native(st,[1.,-.5],f)
    with pytest.raises(CowlingContractError,match="UNSUPPORTED_SCOPE"):radial_rhs_native(st,[1.,-.5],1000.,closure="frozen")
    with pytest.raises(CowlingContractError,match="UNSUPPORTED_SCOPE"):radial_rhs_native(st,[1.,-.5],1000.,ell=3)

def test_center_next_series_residual():
    e,p,chi,pc,f=.001,.0002,.3,-.4,1800.
    y0,z=center_coefficients(e,p,chi,pc,f)
    assert y0[0]==-2*y0[1]
    a=4*math.pi*(e/3+p);b=4*math.pi*e/3
    def defect(r,corrected):
        y=y0+z*r*r if corrected else y0
        state=dict(r_km=r,Phi=pc+a*r*r/2,lambda_metric=b*r*r,
                   dPhi_dr_km=a*r,cs2_over_c2=chi)
        return float(np.linalg.norm(radial_rhs_native(state,y,f)-(2*z*r if corrected else 0.)))
    rows=[dict(r_km=r,leading=defect(r,False),corrected=defect(r,True)) for r in (.1,.05,.025)]
    for x in rows: assert x["corrected"]<x["leading"]*.01
    for x,y in zip(rows,rows[1:]):assert 6< x["corrected"]/y["corrected"] <10
    record("center_series",dict(coeff=z.tolist(),rows=rows,scope="local manufactured smooth metric, not integrated mode accuracy"))

@pytest.mark.parametrize("factor",[-1.,1.,1e-120,1e120])
def test_boundary_amplitude_and_join(factor):
    u=np.array([1.,-.6])*factor;v=np.array([.6,1.])
    d,s,j=match_diagnostics(u,v)
    assert abs(d)==pytest.approx(1.,rel=5e-15)
    assert j==pytest.approx(1.,rel=5e-15)
    u=np.array([1.,-.6])*factor;v=np.array([-1.,.6])
    d,s,j=match_diagnostics(u,v)
    assert abs(d)<=2e-15 and j<=2e-15
    st=dict(r_km=10.,Phi=-.2,lambda_metric=.1,dPhi_dr_km=.02,cs2_over_c2=.4)
    f=2000.;A=(math.tau*f/299792.458)**2*math.exp(.5)*10
    y=np.array([1.,-.02/A])*factor
    assert surface_diagnostics(st,y,f)["term_relative"]<=5e-15

def test_boundary_bad_vectors_fail_closed():
    st=dict(r_km=10.,Phi=-.2,lambda_metric=.1,dPhi_dr_km=.02,cs2_over_c2=.4)
    for y in ([0.,0.],[1e-200,-1e-200],[np.inf,0.],[1e200,-1e200]):
        with pytest.raises(CowlingContractError):match_diagnostics(y,[1.,-.5])
        with pytest.raises(CowlingContractError):surface_diagnostics(st,y,2000.)
    for W,V in (([0.,0.],[1.,1.]),([1e-200,2e-200],[1.,1.]),([1.,np.nan],[1.,1.]),([1.,1.],[1.,np.inf])):
        with pytest.raises(CowlingContractError):profile_scale(W,V)
    st=dict(st,dPhi_dr_km=1e-300)
    assert surface_diagnostics(st,[1e-150,0.],2000.)["term_relative"]==1.

def test_shift_native_rhs_and_boundary():
    st=dict(r_km=10.,Phi=-.2,lambda_metric=.1,dPhi_dr_km=.02,cs2_over_c2=.4)
    y=[.9,-.31];f=2000.;orig=radial_rhs_native(st,y,f);b=surface_diagnostics(st,y,f)
    for shift in (-.7,.4,2.):
        ss=dict(st,Phi=st["Phi"]+shift);ff=f*math.exp(shift)
        np.testing.assert_allclose(radial_rhs_native(ss,y,ff),orig,rtol=2e-14,atol=2e-15)
        assert surface_diagnostics(ss,y,ff)["signed"]==pytest.approx(b["signed"],rel=2e-14,abs=1e-15)

def test_norm_flat_analytic_and_phasewise():
    r=np.linspace(.01,10,20001);H=np.full(len(r),.001);phi=0*r;lam=0*r;phase=np.zeros(len(r),dtype=int)
    W=r**3;V=-r**2/2
    result=kinetic_product(r,H,phi,lam,phase,W,V)
    exact=.001*(10**5-.01**5)/2
    assert result["K_a_geom_km3"]==pytest.approx(exact,rel=1e-8)
    for factor in (-1.,1e-120,1e120):
        z=kinetic_product(r,H,phi,lam,phase,W,V,W*factor,V*factor)
        assert z["normalized_signed"]==pytest.approx(math.copysign(1,factor),rel=2e-14)
        assert z["K_b_geom_km3"]/z["K_a_geom_km3"]==pytest.approx(factor**2,rel=5e-13)
    shifted=kinetic_product(r,H,phi+.8,lam,phase,W,V)
    assert shifted["K_a_geom_km3"]/result["K_a_geom_km3"]==pytest.approx(math.exp(-.8),rel=2e-14)
    # Exact two-phase integral with same R at event and factor 2 in H.
    a=np.linspace(.01,4,8001);b=np.linspace(4,10,12001);q=np.r_[a,b]
    phase=np.r_[np.zeros(len(a),int),np.ones(len(b),int)]
    H=np.where(phase==0,.002,.001)
    z=kinetic_product(q,H,q*0,q*0,phase,q**3,-q**2/2)
    want=.002*(4**5-.01**5)/2+.001*(10**5-4**5)/2
    assert z["K_a_geom_km3"]==pytest.approx(want,rel=1e-8)
    assert sum(z["phase_fraction_a"])==pytest.approx(1.)
    record("norm_analytic",dict(flat=result,exact_K_geom_km3=exact,two_phase=z,exact_two_phase=want,
        relative_error=abs(result["K_a_geom_km3"]/exact-1)))

def test_norm_invalid_mesh_and_amplitude():
    r=np.array([1.,2.,3.,4.]);h=np.ones(4);w=r**3;v=-r**2/2
    for phase in (np.array([0,0,1,1]),np.array([0,1,0,1])):
        with pytest.raises(CowlingContractError):kinetic_product(r,h,h*0,h*0,phase,w,v)
    for factor in (0.,1e-200,1e200):
        with pytest.raises(CowlingContractError):kinetic_product(r,h,h*0,h*0,np.zeros(4,int),w*factor,v*factor)
    with pytest.raises(CowlingContractError):kinetic_product(r,-h,h*0,h*0,np.zeros(4,int),w,v)
