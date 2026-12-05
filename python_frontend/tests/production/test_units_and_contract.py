"""N01 contract and actual SI/geometrized point-equation regressions."""
import ctypes as ct
from copy import deepcopy
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import numpy as np
import pytest
from compose_eos import production_contract as pc
from compose_eos.stellar_cowling import scaled_rhs_radius
from compose_eos.stellar_sharp import transfer_interface
from compose_eos.stellar_sharp_native import native_interface_transfer
from compose_eos.stellar_cowling_native import _native_library
ROOT=Path(__file__).resolve().parents[3]
def q(v,u): return {"value":v,"unit":u}
def uncertainty(unit): return {k:{"status":"NOT_EVALUATED","value":None,"unit":unit,"method_or_reason":"later scoped measurement"} for k in pc.UNCERTAINTY_COMPONENTS}
def observable(value,unit):
    return {"value":value,"unit":unit,"reason":None if value is not None else "not admitted","uncertainty":uncertainty(unit)}
def request():
    return {"schema":"ns_cowling.production.request.v1","source_sha256":"a"*64,
            "central":{"kind":"baryon_density","quantity":q(.30385128926615257,"fm^-3")},
            "ell":2,"closure":"Gamma1=Gamma_eq","source_jump_count":1,"crossed_jump_count":1,"conversion":"rapid",
            "surface":{"policy":"finite_enthalpy_cutoff","cutoff":q(3e-8,"1"),"time_normalization":"finite_cutoff_schwarzschild_time"},
            "frequency_window":{"lower":500.,"upper":6000.,"unit":"Hz"},
            "controls":{"tov_rtol":3e-10,"tov_atol":3e-11,"mode_rtol":1e-9,"mode_atol":1e-12,"root_xtol_hz":1e-5,
                        "center_radius_km":.001,"tov_max_step_h":.004,"mode_max_step_h":.002,"geometry_samples":2049,"source_samples":4097,
                        "match_h_fraction":.15,"source_restart_relative_jump":.01,"compiler_profile":"gfortran/O2",
                        "arithmetic_profile":"binary64","requested_backend":"fortran_native"}}
def result(r=None):
    if r is None:r=request()
    c=pc.convert(1.4,"gravitational_mass","M_sun_nominal","geom_km")/14.42
    return {"schema":"ns_cowling.production.result.v1",
            **{k:deepcopy(r[k]) for k in ("source_sha256","ell","closure","source_jump_count","crossed_jump_count","conversion","surface","frequency_window")},
            "solver_commit":"a"*40,"solver_tree":"b"*40,"input_sha256":"b"*64,"config_sha256":"c"*64,
            "build_sha256":"d"*64,"environment_sha256":"e"*64,"cache_identity":"fixture-cache",
            "execution":{"status":"completed","exit_code":0,"actual_backend":"fortran_native","command":"fixture only",
                         "stdout":"","stderr":"","reason":None},
            "background":{"status":"accepted","mass":observable(1.4,"M_sun_nominal"),"radius":observable(14.42,"km"),
                          "compactness_GM_over_Rc2":c,"two_GM_over_Rc2":2*c},
            "modes":{k:{"science_status":"accepted","root_status":"found","identity_status":"identified",
                        "frequency":observable(v,"Hz"),"reason":None} for k,v in (("f",1842.31),("p1",5143.72))},
            "profile_normalization":"W/max_abs_W;V/max_abs_W[km^-1]","check_status":"NOT_EVALUATED",
            "receipt_artifact_sha256":"f"*64}
@pytest.fixture(scope="module")
def si_lib(tmp_path_factory):
    d=tmp_path_factory.mktemp("n01_si")
    s=ROOT/"oscillation_source/support/src"; sol=ROOT/"oscillation_source/solutions/src"
    files=[s/f"{x}.f90" for x in ("ns_precision","ns_status","ns_physical_constants","ns_safe_math","ns_units",
                                    "ns_numerics_types","ns_dopri_stages","ns_background_records","ns_surface_events","ns_background_access")]
    files += [sol/x for x in ("eos/ns_eos_types.f90","numerics/ns_adaptive_rk.f90","structure/ns_tov.f90",
                              "modes/ns_center_state.f90","modes/ns_surface_residual.f90","modes/ns_cowling.f90",
                              "modes/ns_interface_transfer.f90")]
    files += [Path(__file__).with_name("n01_si_probe.f90")]
    cmd=["gfortran","-O2","-fcheck=all","-fPIC","-shared","-ffree-line-length-none","-J",str(d),"-I",str(d),*map(str,files),"-o",str(d/"si.so")]
    subprocess.run(cmd,cwd=d,check=True,capture_output=True,text=True,timeout=90)
    lib=ct.CDLL(str(d/"si.so"))
    lib.n01_convert.argtypes=[ct.c_int,ct.c_double,ct.POINTER(ct.c_double),ct.POINTER(ct.c_int)]
    lib.n01_convert.restype=None
    for n,count,prefix in (("n01_point",8,[]),("n01_center",2,[]),("n01_surface",7,[]),("n01_jump",10,[ct.c_int])):
        fn=getattr(lib,n);fn.argtypes=prefix+[ct.c_double]*count+[np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS"),ct.POINTER(ct.c_int)]
        fn.restype=None
    return lib
def fconvert(lib,op,x):
    y=ct.c_double(); st=ct.c_int()
    lib.n01_convert(op,x,ct.byref(y),ct.byref(st))
    return y.value,st.value
def point(lib,name,n,*args):
    a=np.zeros(n,dtype=np.float64);st=ct.c_int(-1)
    getattr(lib,name)(*args,a,ct.byref(st))
    assert st.value==0,(name,st.value)
    return a

# Independent decimal authority, not a round-trip-only test.
with localcontext() as ctx:
    ctx.prec=60
    D=Decimal;c=D("299792458");g=D("6.67430e-11");gm=D("1.3271244e20")
    pi=D("3.141592653589793238462643383279502884197169399375105820974944")
    FACTORS=[g/c**4*D(10)**6,g*D("1.602176634e32")/c**4*D(10)**6,g/c**2/D(1000),2*pi/(c/D(1000)),gm/g]
CASES=[("energy_density","Pa","geom_km^-2",1,FACTORS[0]),
       ("energy_density","MeV/fm^3","geom_km^-2",3,FACTORS[1]),
       ("gravitational_mass","kg","geom_km",5,FACTORS[2]),
       ("frequency","Hz","omega_over_c_km^-1",7,FACTORS[3]),
       ("gravitational_mass","M_sun_nominal","kg",9,FACTORS[4])]
@pytest.mark.parametrize("dimension,u,v,op,factor",CASES)
@pytest.mark.parametrize("x",[0.,-3.25,1.,1e-100,1e100])
def test_units(si_lib,dimension,u,v,op,factor,x):
    y=pc.convert(x,dimension,u,v); z,st=fconvert(si_lib,op,x); assert st==0
    with localcontext() as ctx:
        ctx.prec=60
        expected=float(Decimal(str(x))*factor)
    assert math.isclose(y,expected,rel_tol=5e-13,abs_tol=0)
    assert math.isclose(z,expected,rel_tol=5e-13,abs_tol=0)
    assert math.isclose(pc.convert(y,dimension,v,u),x,rel_tol=5e-13,abs_tol=0)
    back,st=fconvert(si_lib,op+1,z); assert st==0
    assert math.isclose(back,x,rel_tol=5e-13,abs_tol=0)
    if x==0: assert y==z==back==0
@pytest.mark.parametrize("op,x,dimension,u,v",[
    (1,float("nan"),"energy_density","Pa","geom_km^-2"),
    (3,float("inf"),"energy_density","MeV/fm^3","geom_km^-2"),
    (2,1e300,"energy_density","geom_km^-2","Pa"),
    (1,1e-300,"energy_density","Pa","geom_km^-2"),
    (1,5e-324,"energy_density","Pa","geom_km^-2"),
    (8,1e308,"frequency","omega_over_c_km^-1","Hz")])
def test_range(si_lib,op,x,dimension,u,v):
    with pytest.raises(pc.ContractError): pc.convert(x,dimension,u,v)
    y,st=fconvert(si_lib,op,x);assert st!=0 and math.isnan(y)
def test_cross_dimension_and_frequency():
    assert pc.convert(1,"frequency","Hz","rad/s")==pytest.approx(math.tau,rel=5e-13)
    assert pc.convert(1,"energy_density","MeV/fm^3","Pa")==pytest.approx(1.602176634e32,rel=5e-13)
    with pytest.raises(pc.ContractError):pc.convert(1,"energy_density","kg","Pa")
    with pytest.raises(pc.ContractError):pc.convert(True,"radius","m","km")
def test_valid_and_round_trip():
    a=request();b=result(a);assert pc.validate_request(a)==a and pc.validate_result(b,a)==b
    assert pc.validate_result(json.loads(json.dumps(b,allow_nan=False)),json.loads(json.dumps(a,allow_nan=False)))==b
    # EOS carries a jump, but the integrated star does not cross it (B07/B08).
    a["crossed_jump_count"]=0;a["conversion"]="not_applicable_no_jump_crossed";pc.validate_request(a)
@pytest.mark.parametrize("field,value", [("ell",1),("closure","frozen_composition"),("source_jump_count",2),
                                         ("conversion","finite_rate"),("ell",True)])
def test_scope(field,value):
    r=request();r[field]=value
    with pytest.raises(pc.ContractError,match="UNSUPPORTED_SCOPE"):pc.validate_request(r)
@pytest.mark.parametrize("field,value", [("source_sha256",""),("source_jump_count",0),("frequency_window",{"lower":1,"upper":2,"unit":"rad/s"}),
                                        ("central",{"kind":"pressure","quantity":q(-1,"Pa")})])
def test_invalid_request(field,value):
    r=request();r[field]=value
    with pytest.raises(pc.ContractError):pc.validate_request(r)
@pytest.mark.parametrize("mutate",[
    lambda b:b["background"]["mass"].update(value=float("nan")),
    lambda b:b["background"]["radius"].update(value=float("inf")),
    lambda b:b["modes"]["f"]["frequency"].pop("unit"),
    lambda b:b["modes"]["f"].update(root_status="not_found_in_window"),
    lambda b:b["modes"]["f"].update(identity_status="ambiguous"),
    lambda b:b["execution"].update(status="failed",exit_code=3,reason="compiler missing"),
    lambda b:b["modes"]["f"]["frequency"]["uncertainty"]["source_law"].update(value=0),
    lambda b:b["background"].update(compactness_GM_over_Rc2=b["background"]["two_GM_over_Rc2"]),
    lambda b:b["execution"].update(actual_backend="python"),
    lambda b:b["modes"]["p1"]["frequency"].update(value=1000),
    lambda b:b["modes"]["f"]["frequency"].update(value=7000),
    lambda b:b.update(closure="frozen"),
    lambda b:b.update(build_sha256=None),
    lambda b:b["execution"].update(exit_code=4),
])
def test_invalid_result(mutate):
    a=request();b=result(a);mutate(b)
    with pytest.raises(pc.ContractError):pc.validate_result(b,a)
def test_unresolved_not_absent():
    a=request();b=result(a)
    b["execution"]["exit_code"]=4
    b["modes"]["p1"].update(science_status="unresolved",root_status="not_found_in_window",
                           identity_status="not_evaluated",frequency=observable(None,"Hz"),reason="finite scan only")
    assert pc.validate_result(b,a)==b
    b["modes"]["p1"]["science_status"]="rejected"
    with pytest.raises(pc.ContractError):pc.validate_result(b,a)
def test_failed_environment_has_no_observables():
    a=request();b=result(a)
    b["execution"].update(status="failed",exit_code=3,actual_backend=None,reason="compiler missing")
    b["build_sha256"]=None;b["cache_identity"]=None
    b["background"].update(status="not_evaluated",mass=observable(None,"M_sun_nominal"),radius=observable(None,"km"),
                           compactness_GM_over_Rc2=None,two_GM_over_Rc2=None)
    for m in b["modes"].values():m.update(science_status="not_evaluated",root_status="not_evaluated",identity_status="not_evaluated",frequency=observable(None,"Hz"),reason="environment")
    assert pc.validate_result(b,a)==b
    b["check_status"]="PASS_SCOPED"
    with pytest.raises(pc.ContractError):pc.validate_result(b,a)

@pytest.mark.parametrize("r,m,p,f",[(12000.,1.4,5e33,1800.),(6000.,.2,1e34,5000.),(12000.,.00008,1e26,5.)])
def test_si_geom_rhs(si_lib,r,m,p,f):
    # Algebraic local analytic EOS states, not full stellar integrations.
    M=pc.convert(m,"gravitational_mass","M_sun_nominal","kg")
    rk=r/1000; mk=pc.convert(M,"gravitational_mass","kg","geom_km")
    C=mk/rk;phi=.5*math.log1p(-2*C);lam=-phi
    rho=math.sqrt(p/.01); e=rho*pc.C_SI**2+p
    pg=pc.convert(p,"energy_density","Pa","geom_km^-2"); eg=pc.convert(e,"energy_density","J/m^3","geom_km^-2")
    chi=2*p/(e+p);om=pc.convert(f,"frequency","Hz","omega_over_c_km^-1")
    w,v=.9,-.31
    si=point(si_lib,"n01_point",7,r,M,p,math.tau*f,phi,lam,w*r**3,v*r**2)
    dll=_native_library(); vals=np.empty((5,1),order="F");st=ct.c_int(-1)
    dll.tov_native_geometry(1,np.array([3e-8]),3e-8,mk,rk,np.asfortranarray([[rk],[mk]]),
                           np.array([pg]),np.array([chi]),vals,ct.byref(st))
    assert st.value==0
    rr,ph,la,gp,cs=vals[:,0]
    assert ph==pytest.approx(phi,rel=5e-13,abs=1e-15)
    assert la==pytest.approx(lam,rel=5e-13,abs=1e-15)
    assert gp==pytest.approx(si[2]*1000,rel=5e-13)
    assert 4*math.pi*rk**2*eg==pytest.approx(si[0]*pc.G_SI/pc.C_SI**2,rel=5e-13)
    assert -(eg+pg)*gp==pytest.approx(pc.convert(float(si[1]),"energy_density","Pa","geom_km^-2")*1000,rel=5e-13)
    state=dict(r_km=rr,Phi=ph,lambda_metric=la,dPhi_dr_km=gp,cs2_over_c2=cs)
    dr=scaled_rhs_radius(state,[w,v],om)
    expect=np.array([si[3]/r**3-3*w/r,si[4]/r**2-2*v/r])*1000
    np.testing.assert_allclose(dr,expect,rtol=5e-13,atol=1e-14)
    assert si[6]==pytest.approx(chi,rel=5e-13)
    # Finite-cutoff surface condition in both formulations.
    v_s=-gp/(om**2*math.exp(la-2*ph)*rk)
    sr=point(si_lib,"n01_surface",2,r,math.tau*f,phi,lam,gp/1000,r**3,v_s*r**2)
    assert abs(sr[0])<5e-13
    assert abs(sr[1])<5e-13*max(1,abs(rk*gp))
    # Time shift with compensating omega leaves the equations invariant.
    np.testing.assert_allclose(scaled_rhs_radius(dict(state,Phi=ph+.2),[w,v],om*math.exp(.2)),dr,rtol=5e-13,atol=1e-14)

def test_center(si_lib):
    r=1.;p=5e33;e=math.sqrt(p/.01)*pc.C_SI**2+p
    y=point(si_lib,"n01_center",5,p,r)
    a=4*math.pi*pc.G_SI*(e/3+p)/pc.C_SI**4
    assert y[0]==pytest.approx(4*math.pi*e*r**3/(3*pc.C_SI**2),rel=5e-13)
    assert y[1]==pytest.approx(p-(e+p)*a*r*r/2,rel=5e-13)
    assert y[3]/r**3==-2*y[4]/r**2
@pytest.mark.parametrize("law,op",[("slow",1),("rapid",2)])
def test_jump(si_lib,law,op):
    r=6000.;f=2000.;p=5e32;ei=2e34;eo=1e34;ph=-.2;la=.12;gp=2e-5;w=1.;v=-.2
    om=pc.convert(f,"frequency","Hz","omega_over_c_km^-1")
    geom=dict(r_km=r/1000,Phi=ph,lambda_metric=la,dPhi_dr_km=gp*1000,p=p/pc.MEV_FM3_TO_PA)
    source=dict(geom,epsilon=ei/pc.MEV_FM3_TO_PA);target=dict(geom,epsilon=eo/pc.MEV_FM3_TO_PA)
    si=point(si_lib,"n01_jump",4,op,r,math.tau*f,p,ei,eo,ph,la,gp,w*r**3,v*r**2)
    y=transfer_interface([w,v],source,target,om,law)
    np.testing.assert_allclose(y,[si[0]/r**3,si[1]/r**2],rtol=1e-11,atol=1e-13)
    assert math.isclose(si[2],si[3],rel_tol=1e-11)
    # C20 native caller must agree with reference, and reverse orientation is inverse.
    native=native_interface_transfer(np.array([w,v]),source,target,om,law)
    a,diag=native
    assert diag["traction_relative_residual"]<=1e-11 and diag["kinematic_relative_residual"]<=1e-11
    np.testing.assert_allclose(a,y,rtol=1e-11,atol=1e-13)
    np.testing.assert_allclose(transfer_interface(y,target,source,om,law),[w,v],rtol=1e-11,atol=1e-13)
def test_matrix_locked_and_sources():
    p=ROOT/"specs/production/benchmark_matrix.json"
    assert hashlib.sha256(p.read_bytes()).hexdigest()=="e61c2232824e5fa68d0a58d11dba67d52ac31e383ef6908bc2c251223262b971"
    a=json.loads(p.read_bytes());assert [x["id"] for x in a["cases"]]==[f"B{i:02d}" for i in range(1,17)]
    for row in a["cases"]:
        if "historical_record" not in row:continue
        h=row["historical_record"];src=ROOT/h["source_path"]
        assert hashlib.sha256(src.read_bytes()).hexdigest()==h["file_sha256"]
        d=json.loads(src.read_bytes()); z=next(x for x in d["densities"] if x["density_factor"]==row["parameters"]["density_factor"])
        assert z["n_c_fm3"]==row["parameters"]["n_c_fm3"] and z["local_branch_classification"]==h["classification"]
        for label in ("f","p1"):
            assert all(z["local_branches"][label][k]==v for k,v in h["modes"][label].items())
    # B07/B08 are below the low-density endpoint of the same source transition.
    import io,zipfile
    l=json.loads((ROOT/"specs/production/source_baseline_lock.json").read_text())["archive"]
    from compose_eos.whole_crust import WholeCrustBarotrope
    from compose_eos.stellar_sharp import SharpContractEnthalpyEOS
    with zipfile.ZipFile(ROOT/l["path"]) as z,zipfile.ZipFile(io.BytesIO(z.read(l["nested_member"]))) as nested:
        for row,c in zip(a["cases"][6:8],l["contracts"]):
            raw=nested.read(c["member"]);assert hashlib.sha256(raw).hexdigest()==c["sha256"]
            eos=SharpContractEnthalpyEOS(WholeCrustBarotrope.from_contract(json.loads(raw)))
            assert row["parameters"]["n_c_fm3"]==pytest.approx(.9*eos.transitions[0]["n_low"],rel=5e-13)
            assert eos.enthalpy_at_density(row["parameters"]["n_c_fm3"])<eos.transitions[0]["h"]

def test_measured_unit_error(si_lib):
    forward=roundtrip=0.
    for dimension,u,v,op,factor in CASES:
        for x in (-3.25,1.,1e-100,1e100):
            y,st=fconvert(si_lib,op,x); assert st==0
            z,st=fconvert(si_lib,op+1,y); assert st==0
            with localcontext() as ctx:
                ctx.prec=60; expected=float(Decimal(str(x))*factor)
            forward=max(forward,abs(y-expected)/abs(expected))
            roundtrip=max(roundtrip,abs(z-x)/abs(x))
    print("N01_FORTRAN_UNIT_MAX",forward,roundtrip)
    assert max(forward,roundtrip)<=5e-13

def test_pending_and_status_contradictions():
    a=request(); b=result(a)
    b["check_status"]="FAIL"
    with pytest.raises(pc.ContractError): pc.validate_result(b,a)
    b=result(a);b["execution"].update(status="pending",exit_code=None)
    b["receipt_artifact_sha256"]=None
    with pytest.raises(pc.ContractError): pc.validate_result(b,a)
    a["central"]["quantity"]["value"]=5e-324
    with pytest.raises(pc.ContractError,match="RANGE_ERROR"): pc.validate_request(a)

def test_numerical_failure_cannot_have_identity():
    a=request();b=result(a);b["execution"]["exit_code"]=4
    b["modes"]["f"].update(science_status="unresolved",root_status="numerical_failure",
        identity_status="ambiguous",frequency=observable(None,"Hz"),reason="failed shot")
    with pytest.raises(pc.ContractError):pc.validate_result(b,a)
    b["modes"]["f"]["identity_status"]="not_evaluated"
    assert pc.validate_result(b,a)==b

def test_known_zero_uncertainty_distinct_from_unknown():
    a=request();b=result(a)
    u=b["modes"]["f"]["frequency"]["uncertainty"]
    u["roundoff"].update(status="ESTIMATED",value=0.,method_or_reason="synthetic exact fixture only")
    u["source_law"].update(status="UNKNOWN",value=None,method_or_reason="not measured")
    assert pc.validate_result(b,a)==b
    u["source_law"]["value"]=0.
    with pytest.raises(pc.ContractError):pc.validate_result(b,a)
