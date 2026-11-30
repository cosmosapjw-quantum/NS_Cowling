"""N05: direct native ABI, independent physical traction/isobar checks and routing."""
import ctypes as ct
import math
import json
import os
from pathlib import Path
from dataclasses import replace
import numpy as np
import pytest
from compose_eos import stellar_cowling_native as native
from compose_eos.stellar_cowling import CowlingSettings,C_KM_S
from compose_eos.stellar_sharp import transfer_interface
from compose_eos.stellar_sharp_native import NativeSharpCowlingDVODE,native_interface_transfer
from compose_eos.stellar_cowling_tov_native import solve_tov_contract
from test_native_source_state import load,NCS

def raw(y,omega=.04,e1=3.,e2=5.,p=1.,law=1,r=10.,phi=-.2,lam=.1,B=.02):
    y=np.ascontiguousarray(y,dtype=float);out=np.full(2,np.nan)
    tr,kr,st=ct.c_double(),ct.c_double(),ct.c_int(-1)
    with native._LOCK:
        native._native_library().cowling_native_interface_transfer(omega,r,phi,lam,B,p,e1,e2,
            law,y,out,ct.byref(tr),ct.byref(kr),ct.byref(st))
    return st.value,out,tr.value,kr.value

@pytest.mark.parametrize("kwargs,y",[
    ({},[0.,0.]),({},[1e-200,-1e-200]),({"e1":-.5},[1.,-.4]),
    ({"e2":-.5},[1.,-.4]),({"omega":1e200,"law":2},[1.,0.])])
def test_transfer_invalid_native_clears_output(kwargs,y):
    st,z,_,_=raw(y,**kwargs)
    assert st!=0
    assert np.array_equal(z,np.zeros(2))

@pytest.fixture(scope="module",params=["M2","M3"])
def model(request):
    name=request.param;e,d=load(name)
    star=solve_tov_contract(e,NCS[name],surface_h=3e-8,native_samples=2049)
    settings=CowlingSettings(surface_h=3e-8,rtol=1e-9,atol=1e-12,max_step_h=.002)
    solver=NativeSharpCowlingDVODE(star,settings,samples=4097,coefficient_backend="native_source_cs2")
    return name,d,star,solver

def raw_scan(solver,geom):
    high,low=solver._phases
    freqs=np.array([1500.,1600.,1800.,1900.,3700.,3800.,5100.,5200.])
    det=np.zeros(len(freqs));ns=np.zeros(len(freqs),np.int32);states=np.full(len(freqs),-1,np.int32)
    cuts,status=ct.c_int(),ct.c_int(-1)
    with native._LOCK:
        dll=native._native_library();solver._native_exact_eos_setup(dll)
        dll.cowling_native_sharp_source_scan(len(freqs),freqs,2,1e-9,1e-12,
            min(solver._smax/200,.002/(2*solver._smax)),10,
            len(high["s"]),high["s"],high["vals"],high["slopes"],
            len(low["s"]),low["s"],low["vals"],low["slopes"],
            solver.background.h_start,.5*high["s"][-1],np.ascontiguousarray(geom),1,.01,
            det,ns,states,ct.byref(cuts),ct.byref(status))
        native._ACTIVE=None
    return status.value,states,det,ns

def wire(star):
    h=star.interfaces[0]["h"];lo=star.state_at_enthalpy(h,"low");hi=star.state_at_enthalpy(h,"high")
    return np.array([lo["r_km"],lo["Phi"],lo["lambda_metric"],lo["dPhi_dr_km"],lo["p"],lo["epsilon"],hi["epsilon"]])

def test_routing_source_mismatch_raw_scan(model):
    _,_,star,solver=model
    g=wire(star);s,st,_,_=raw_scan(solver,g)
    assert s==0 and np.any(st==0)
    g[-1]*=1.0001  # structurally positive but NOT the locked EOS row
    s,st,det,ns=raw_scan(solver,g)
    assert s!=0 or np.all(st!=0)
    assert np.all(det==0) and np.all(ns==0)

def test_routing_invalid_background_metadata(model):
    _,_,star,solver=model
    # Mismatched event metadata must fail at the actual solver boundary.
    bad=replace(star,interfaces=[dict(star.interfaces[0],epsilon_high_MeV_fm3=1.0001*star.interfaces[0]["epsilon_high_MeV_fm3"])])
    with pytest.raises(ValueError,match="interface|Maxwell|source"):
        NativeSharpCowlingDVODE(bad,solver.settings,samples=4097,coefficient_backend="native_source_cs2")

from compose_eos.maxwell_interface_contract import SharpInterface,transfer_condition
from compose_eos.stellar_sharp_native import MaxwellInterfaceError
import mpmath as mp

def local(r=10.,p=1.,e=3.,B=.02):
    return dict(r_km=r,Phi=-.2,lambda_metric=.1,dPhi_dr_km=B,p=p,epsilon=e)

def physical(st,y,k):
    # Independently use unscaled W,V and displacement, not the implemented
    # q1/q2 transfer expression. Thermodynamics in MeV/fm^3, r in km.
    r=st["r_km"];H=st["epsilon"]+st["p"];l=st["lambda_metric"]
    W=r**3*y[0];V=r**2*y[1]
    xi=math.exp(-l)*W/r**2
    delta=-H*k*k*math.exp(-2*st["Phi"])*V
    Pprime=-H*st["dPhi_dr_km"]
    dP=delta+xi*Pprime
    return dP,xi,xi-dP/Pprime

def oracle(src,dst,y,k,conv):
    # Solve the two physical equations at high precision, using the
    # unscaled displacement, rather than copying transfer matrix entries.
    mp.mp.dps=70
    m=lambda z:mp.mpf(float(z))
    r=m(src["r_km"]);B=m(src["dPhi_dr_km"]);L=m(src["lambda_metric"]);Phi=m(src["Phi"])
    h1=m(src["epsilon"])+m(src["p"]);h2=m(dst["epsilon"])+m(dst["p"])
    C=m(k)**2*mp.exp(-2*Phi);D=mp.exp(-L)*r
    # xi=D*w; DeltaP=-H(C*r^2*v+B*D*w)
    Q=-h1*(C*r*r*m(y[1])+B*D*m(y[0]))
    xi=D*m(y[0]);z=xi-Q/(-h1*B)
    mat=mp.matrix([[-h2*B*D,-h2*C*r*r],[D,0] if conv=="slow" else [0,-C*r*r/B]])
    rhs=mp.matrix([Q,xi if conv=="slow" else z])
    return np.array([float(x) for x in mp.lu_solve(mat,rhs)])

@pytest.mark.parametrize("conv",["slow","rapid"])
@pytest.mark.parametrize("reverse",[False,True])
def test_transfer_inverse_and_physical_traction(conv,reverse):
    a,b=local(e=3.),local(e=5.)
    if reverse:a,b=b,a
    rng=np.random.default_rng(5205)
    for k in (.015,.04,.12):
        for y in ([.8,-.43],[-1.,.2],*[rng.uniform(-2,2,2) for _ in range(9)]):
            z,diag=native_interface_transfer(y,a,b,k,conv)
            expected=oracle(a,b,y,k,conv)
            np.testing.assert_allclose(z,expected,rtol=1e-11,atol=1e-13)
            back,_=native_interface_transfer(z,b,a,k,conv)
            np.testing.assert_allclose(back,y,rtol=1e-11,atol=1e-13)
            x1=physical(a,y,k);x2=physical(b,z,k)
            i=1 if conv=="slow" else 2
            assert x1[0]==pytest.approx(x2[0],rel=1e-11,abs=1e-13)
            assert x1[i]==pytest.approx(x2[i],rel=1e-11,abs=1e-13)
            assert max(diag["traction_relative_residual"],diag["kinematic_relative_residual"])<=1e-11
            T=np.array([[1.,0.],[0.,1.]])
            T[:,0]=oracle(a,b,[1.,0.],k,conv);T[:,1]=oracle(a,b,[0.,1.],k,conv)
            assert transfer_condition(a,b,k,conv)["condition_inf"]==pytest.approx(np.linalg.cond(T,np.inf),rel=1e-12)
@pytest.mark.parametrize("conv",["slow","rapid"])
def test_zero_jump_limit(conv):
    a=local();y=np.array([.8,-.43]);k=.04
    z,_=native_interface_transfer(y,a,a,k,conv)
    assert np.array_equal(z,y)
    errs=[]
    for gap in (1e-2,1e-4,1e-6,1e-8):
        b=local(e=a["epsilon"]*(1+gap));z,_=native_interface_transfer(y,a,b,k,conv)
        errs.append(np.linalg.norm(z-y))
    assert all(x>50*y for x,y in zip(errs,errs[1:]))
def test_transfer_low_frequency_conditioning():
    a,b=local(e=3.),local(e=5.)
    # q≠1. At fixed r and g, slow condition ~k^-4, rapid stays finite.
    ks=[.04,.004,.0004,.00004]
    slow=[transfer_condition(a,b,k,"slow")["condition_inf"] for k in ks]
    rapid=[transfer_condition(a,b,k,"rapid")["condition_inf"] for k in ks]
    assert all(x<y for x,y in zip(slow,slow[1:]))
    assert slow[-1]>1e10 and rapid[-1]<3
    for law in (1,2):
        for k in (0.,np.nan,np.inf,1e-200):
            st,z,_,_=raw([1.,-.4],omega=k,law=law)
            assert st!=0 and np.all(z==0)
@pytest.mark.parametrize("kwargs",[{"law":0},{"r":0.},{"B":0.},{"e1":float("nan")},{"phi":float("inf")}])
def test_transfer_invalid_input(kwargs):
    st,z,_,_=raw([.8,-.43],**kwargs)
    assert st!=0 and np.all(z==0)

def test_routing_typed_interface(model):
    name,d,star,sol=model;conv="rapid" if name=="M2" else "slow"
    x=SharpInterface.from_background(star,conversion=conv)
    y=[.8,-.43];after,diag=x.transfer(y,2000.,source_side="low",target_side="high")
    ref=oracle(x.low,x.high,y,2*math.pi*2000/C_KM_S,conv)
    np.testing.assert_allclose(after,ref,rtol=1e-11,atol=1e-13)
    assert diag["source_side"]=="low" and diag["target_side"]=="high"
    assert len(x.coefficient_sha256)==64 and x.pressure_MeV_fm3==star.interfaces[0]["p_MeV_fm3"]
    back,_=x.transfer(after,2000.,source_side="high",target_side="low")
    np.testing.assert_allclose(back,y,rtol=1e-11,atol=1e-13)
    for kw in ({"conversion":"finite_rate"},{"conversion":None},{"conversion":conv,"surface_layer":True},
               {"conversion":conv,"ell":1},{"conversion":conv,"closure":"frozen"}):
        with pytest.raises(MaxwellInterfaceError,match="UNSUPPORTED_SCOPE"):SharpInterface.from_background(star,**kw)
    with pytest.raises(MaxwellInterfaceError):x.transfer(y,2000.,source_side="low",target_side="low")
    if conv=="rapid":
        slow=SharpInterface.from_background(star,conversion="slow")
        with pytest.raises(MaxwellInterfaceError,match="NUMERICAL_CONDITIONING"):
            slow.transfer(y,1e-3,source_side="low",target_side="high")
    with pytest.raises(MaxwellInterfaceError):
        SharpInterface.from_background(replace(star,interfaces=[star.interfaces[0]]*2),conversion=conv)
    bad=replace(star,interfaces=[dict(star.interfaces[0],h=star.interfaces[0]["h"]+.001)])
    with pytest.raises(MaxwellInterfaceError):SharpInterface.from_background(bad,conversion=conv)

def test_routing_native_actual_restarts(model):
    name,d,star,solver=model;law="rapid" if name=="M2" else "slow"
    hi,lo=solver._phases;ht=star.interfaces[0]["h"]
    assert hi["h1"]==lo["h0"]==ht and hi["s"][-1]==lo["s"][0]
    assert hi["vals"][4,-1]==pytest.approx(star.eos.state_at_enthalpy(ht,"high")["cs2_over_c2"],rel=2e-10)
    assert lo["vals"][4,0]==pytest.approx(star.eos.state_at_enthalpy(ht,"low")["cs2_over_c2"],rel=2e-10)
    for p in (hi,lo):
        assert p["pchip"] is None and np.all((p["source_restart_s"]>p["s"][0])&(p["source_restart_s"]<p["s"][-1]))
    assert solver.source_restart_count>0
    br=(1800.,1850.) if name=="M2" else (1550.,1600.)
    m=solver.solve_mode(br,conversion=law,profile_points=360,root_backend="fortran_source_exact")
    assert m["source_callback_rhs_calls"]==0 and m["root_fortran_restart_count"]==solver.source_restart_count
    assert len(m["interface_junctions"])==1 and m["interface_junctions"][0]["direction"]=="outer_to_inner"
    assert m["interface_junctions"][0]["h"]==ht
    with pytest.raises(ValueError):solver.scan_source_brackets_native([1000.,1100.],conversion=None)
    with pytest.raises(ValueError):NativeSharpCowlingDVODE(star,replace(solver.settings,surface_h=ht),samples=4097)
