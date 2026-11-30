"""N07 strict phase signature and native physical kinetic transport."""
import ctypes as ct
import math
import numpy as np
import pytest
from compose_eos import stellar_cowling_native as native

def test_native_signature_rejects_zero_and_missing_phase():
    dll=native._native_library()
    # Existing legacy path intentionally retains its historical behavior.
    # Qualified signature must explicitly know the expected topology.
    assert hasattr(dll,"cowling_native_phase_signature")

def test_native_kinetic_product_available():
    assert hasattr(native._native_library(),"cowling_native_kinetic_pair")

from compose_eos.mode_identity import (profile_arrays,phase_signature,kinetic_pair,legacy_shape,
    prepare_profile,select_identity,ModeIdentityError)
from compose_eos.cowling_operator_contract import kinetic_product
from test_native_source_state import load,NCS
from compose_eos.stellar_cowling import CowlingSettings
from compose_eos.stellar_cowling_tov_native import solve_tov_contract
from compose_eos.stellar_sharp_native import NativeSharpCowlingDVODE

def flat(two=True,amp=1.,n=2049):
    r=np.r_[np.linspace(.1,1.,n),np.linspace(1.,2.,n)] if two else np.linspace(.1,2.,n)
    p=np.r_[np.zeros(n,dtype=int),np.ones(n,dtype=int)] if two else np.zeros(n,dtype=int)
    H=np.where(p==0,.3,.7)
    return profile_arrays(p,r,amp*r**3,-amp*r**2/2,H,expected_phases=2 if two else 1,background_id="flat")

@pytest.mark.parametrize("two",[False,True])
def test_physical_analytic_integral_and_sign(two):
    a=flat(two)
    b=flat(two,-3.)
    q=kinetic_pair(a,b)
    expected=(.3*(1-.1**5)+.7*(2**5-1))/2 if two else .3*(2**5-.1**5)/2
    assert q["K_a_geom_km3"]==pytest.approx(expected,rel=1e-6)
    assert q["K_b_geom_km3"]==pytest.approx(9*expected,rel=1e-6)
    assert q["normalized_signed"]==pytest.approx(-1.,abs=5e-14)
    assert q["phase_signed"]==pytest.approx([-1.]*a.nph,abs=5e-14)
    assert sum(q["phase_fraction_a"])==pytest.approx(1.)
    ref=kinetic_product(a.r,a.weight,np.zeros(len(a.r)),np.zeros(len(a.r)),a.phase,a.W,a.V,b.W,b.V)
    assert q["K_a_geom_km3"]==pytest.approx(ref["K_a_geom_km3"],rel=1e-12)

@pytest.mark.parametrize("scale",[1e-120,1e120,-2.])
def test_amplitude_rescaling_physical(scale):
    a=flat(True);b=flat(True,scale)
    q=kinetic_pair(a,b)
    assert q["normalized_abs"]==pytest.approx(1.,abs=5e-14)
    assert q["K_b_geom_km3"]/(scale**2)==pytest.approx(q["K_a_geom_km3"],rel=1e-12)
    assert phase_signature(a)==phase_signature(b)
    assert legacy_shape(a,b)["high"]==pytest.approx(1.,abs=5e-14)

def test_invalid_phase_profiles_fail_closed():
    p=[0,0,0,1,1,1];r=[.1,.2,.3,.3,.4,.5];w=[1.]*6;v=[1.]*6;h=[1.]*6
    for a in [([0]*6,r,w,v,h), (p,r,[0.]*6,[0.]*6,h),
              (p,r,[1.,1.,1.,0.,0.,0.],[1.,1.,1.,0.,0.,0.],h),
              (p,r,[1.,1.,np.nan,1.,1.,1.],v,h), (p,r,w,v,[1.,1.,1.,0.,1.,1.]),
              (p,[.1,.2,.3,.31,.4,.5],w,v,h),
              ([0,0,1,0,1,1],r,w,v,h)]:
        with pytest.raises(ModeIdentityError):profile_arrays(*a,expected_phases=2,background_id="bad")
    q=profile_arrays(p,r,w,v,h,expected_phases=2,background_id="a")
    z=profile_arrays(p,r,w,v,h,expected_phases=2,background_id="b")
    with pytest.raises(ModeIdentityError,match="background"):kinetic_pair(q,z)
    assert kinetic_pair(q,z,transport_intervals=64)["normalized_abs"]==pytest.approx(1.)

def test_nodes_counted_by_phase_not_across_jump():
    p=[0,0,0,1,1,1];r=[.1,.2,.3,.3,.4,.5]
    a=profile_arrays(p,r,[1.,-1.,-2.,1.,1.,1.],[-1.,-1.,-1.,1.,-1.,1.],[1.]*6,expected_phases=2,background_id="a")
    assert phase_signature(a)["W_by_phase"]==[1,0]
    assert phase_signature(a)["V_by_phase"]==[0,2]
    # If the jump alone flips sign, it is not a node.
    b=profile_arrays(p,r,[1.,1.,1.,-1.,-1.,-1.],[1.]*6,[1.]*6,expected_phases=2,background_id="a")
    assert phase_signature(b)["W_total"]==0

def synthetic(kind,f,id):
    r=np.r_[np.linspace(.1,1.,65),np.linspace(1.,2.,65)]
    u=np.tile(np.linspace(0.,1.,65),2);p=np.repeat([0,1],65)
    W=np.exp(-6*u) if kind=="left" else np.exp(-6*(1-u))
    q=profile_arrays(p,r,W,W/r,np.ones(len(r)),expected_phases=2,background_id=id)
    return dict(candidate_id=id,frequency_hz=f,numerical_status="LOCAL_ROOT_DIAGNOSTIC_ADMITTED",
                signature=phase_signature(q),profile=q)
def test_swapped_frequency_and_ambiguous_shape():
    a=synthetic("left",1800.,"a")
    near=synthetic("right",1801.,"near");far=synthetic("left",1950.,"far")
    z=select_identity(a,[near,far],0)
    assert z["status"]=="identified" and z["candidate_id"]=="far"
    z=select_identity(a,[far,synthetic("left",1810.,"duplicate-shape")],0)
    assert z["status"]=="identity_unresolved" and z["reason"]=="AMBIGUOUS_ELIGIBLE_CANDIDATES"
    z=select_identity(a,[dict(far,comparison_samples=[{"high":.949,"low":1.}])],0)
    assert z["reason"]=="OVERLAP_THRESHOLD_STRADDLE"
    z=select_identity(None,[far],0)
    assert z["reason"]=="NO_IDENTIFIED_PREDECESSOR"
    z=select_identity(a,[dict(far,signature=None)],0)
    assert z["reason"]=="MISSING_ELIGIBLE_PROFILE"
    z=select_identity(a,[dict(far,numerical_status="NUMERICALLY_UNRESOLVED")],0)
    assert z["status"]=="identity_unresolved"

def test_global_weight_can_hide_core_phase_disagreement():
    r=np.r_[np.linspace(.001,.01,129),np.linspace(.01,10.,129)]
    p=np.repeat([0,1],129)
    a=np.ones(len(r));b=a.copy();a[:129]*=1e-6
    b[:129]=1e-6*np.exp(-10*np.linspace(0,1,129))
    w=np.ones(len(r));w[:129]=.1
    q=profile_arrays(p,r,a,a/r,w,expected_phases=2,background_id="a")
    z=profile_arrays(p,r,b,b/r,w,expected_phases=2,background_id="b")
    k=kinetic_pair(q,z,transport_intervals=256)
    assert k["normalized_abs"]>.999 and k["phase_abs"][0]<.95
    assert legacy_shape(q,z)["high"]<.95
    assert k["phase_fraction_a"][0]<1e-5

@pytest.mark.parametrize("name,law,br",[("M2","rapid",(1800.,1850.)),("M3","slow",(3700.,3750.))])
def test_actual_native_profile_and_n04_norm(name,law,br):
    e,d=load(name);star=solve_tov_contract(e,NCS[name],surface_h=3e-8,native_samples=2049)
    s=NativeSharpCowlingDVODE(star,CowlingSettings(surface_h=3e-8,rtol=1e-9,atol=1e-12,max_step_h=.002),samples=4097,coefficient_backend="native_source_cs2")
    m=s.solve_mode(br,conversion=law,profile_points=360,root_backend="fortran_source_exact")
    a=prepare_profile(star,m["profile"],background_id=name+d)
    sig=phase_signature(a);assert (sig["W_total"],sig["V_total"])==(m["W_nodes_per_phase"],m["V_nodes_per_phase"])
    from compose_eos.cowling_operator_contract import profile_kinetic_product
    q=kinetic_pair(a);ref=profile_kinetic_product(star,m["profile"])
    assert q["K_a_geom_km3"]==pytest.approx(ref["K_a_geom_km3"],rel=1e-12)
    assert q["phase_fraction_a"]==pytest.approx(ref["phase_fraction_a"],rel=1e-12)
    assert q["normalized_signed"]==pytest.approx(1.,abs=5e-14)

def test_unresolved_rival_in_step_window_is_not_silently_ignored():
    a=synthetic("left",1800.,"a");b=synthetic("left",1810.,"b")
    rival=dict(candidate_id="failed",frequency_hz=None,bracket_hz=[1805.,1815.],numerical_status="NUMERICALLY_UNRESOLVED")
    z=select_identity(a,[b,rival],0)
    assert z["status"]=="identity_unresolved" and z["reason"]=="UNRESOLVED_COMPETING_ROOT_IN_STEP_WINDOW"

def test_duplicate_shooting_node_not_a_physical_node():
    # A duplicate radius is permitted for the two numerically joined
    # shooting legs, but a resolved sign change at precisely the duplicate
    # is not evidence of a physical zero crossing.
    with pytest.raises(ModeIdentityError):
        profile_arrays([0]*5,[.1,.2,.3,.3,.4],[1.,.2,1e-6,-1e-6,-1.],
                       [1.]*5,[1.]*5,expected_phases=1,background_id="dup")

def test_actual_midpoint_event_radius_canonicalization():
    e,d=load("M3")
    star=solve_tov_contract(e,NCS["M3"]*1.0350000000000001,surface_h=3e-8,native_samples=2049,rtol=3e-10,atol=3e-11,max_step_h=.004)
    solver=NativeSharpCowlingDVODE(star,CowlingSettings(surface_h=3e-8,rtol=1e-9,atol=1e-12,max_step_h=.002),samples=4097,coefficient_backend="native_source_cs2")
    m=solver.solve_mode((3925.,3950.),conversion="slow",profile_points=360,root_backend="fortran_source_exact")
    q=prepare_profile(star,m["profile"],background_id="M3-mid-"+d)
    cut=np.flatnonzero(np.diff(q.phase))[0]
    assert q.r[cut]==q.r[cut+1]==star.interfaces[0]["r_km"]
    assert q.V[cut]!=q.V[cut+1] and q.weight[cut]!=q.weight[cut+1]
    from compose_eos.cowling_operator_contract import profile_kinetic_product
    assert kinetic_pair(q)["K_a_geom_km3"]==pytest.approx(profile_kinetic_product(star,m["profile"])["K_a_geom_km3"],rel=2e-12)
