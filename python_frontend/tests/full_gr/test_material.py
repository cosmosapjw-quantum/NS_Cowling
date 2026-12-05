"""G02: actual thermodynamic endpoint and source-local material checks."""
import pytest

def test_same_equilibrium_distinct_response():
    from compose_modes.material import MaterialModel
    m=MaterialModel.analytic(susceptibility_mev=300.)
    z=m.equilibrium_state(.32,entropy=0.)
    eq=m.perturbation_response(z,"equilibrated",0j)
    fr=m.perturbation_response(z,"frozen_composition",0j)
    assert eq.status==fr.status=="ACCEPTED"
    assert fr.chi>eq.chi>0.
    assert fr.bulk_modulus>eq.bulk_modulus
    assert fr.identity!=eq.identity

from dataclasses import replace
from pathlib import Path
import ctypes as ct
import hashlib, io, json, math, os, zipfile
import numpy as np
from compose_modes.material import (MaterialModel, MaterialError, UNITS, VERSION,
    schwarzschild_discriminant, endpoint_values, strict_json)
from compose_modes.conventions import CANONICAL
ROOT=Path(__file__).resolve().parents[3]

def source_bytes(name):
    lock=json.loads((ROOT/"specs/production/source_baseline_lock.json").read_text())["archive"]
    if name=="smooth":
        raw=(ROOT/"data/core_support_20261117/primary_v1/REPRESENTATION.json").read_bytes()
        h="591ac27aa99448512e291684c98f8273efc729d17c63be88e331c20e83bd2653"
    else:
        z=(ROOT/lock["path"]).read_bytes()
        assert hashlib.sha256(z).hexdigest()==lock["sha256"]
        s=lock["contracts"][0 if name=="M2" else 1]
        with zipfile.ZipFile(io.BytesIO(z)) as a,zipfile.ZipFile(io.BytesIO(a.read(lock["nested_member"]))) as b:
            raw=b.read(s["member"])
        h=s["sha256"]
    assert hashlib.sha256(raw).hexdigest()==h
    return raw,h

@pytest.fixture(scope="module",params=["smooth","M2","M3"])
def locked(request):
    return request.param,MaterialModel.from_locked_representation(*source_bytes(request.param))

def test_same_barotrope_not_same_frozen_response():
    a=MaterialModel.analytic(susceptibility_mev=100.)
    b=MaterialModel.analytic(susceptibility_mev=500.)
    for n in (.04,.16,.32,.64):
        x,y=(m.equilibrium_state(n,entropy=0.) for m in (a,b))
        assert (x.epsilon,x.pressure,x.chi_eq)==(y.epsilon,y.pressure,y.chi_eq)
        assert y.bulk_frozen>x.bulk_frozen and y.derivative_identity!=x.derivative_identity
    assert a.identity!=b.identity

@pytest.mark.parametrize("n",[.04,.08,.16,.32,.64])
def test_analytic_derivatives(n):
    m=MaterialModel.analytic()
    s=m.equilibrium_state(n,entropy=0.)
    j=s.jet;u=n/.16
    assert j.epsilon_n==pytest.approx((j.epsilon+j.pressure)/n,rel=2e-15)
    assert n*j.epsilon_n-j.epsilon==pytest.approx(j.pressure,rel=3e-14)
    assert j.epsilon_x==0 and j.epsilon_xx>0
    assert j.P_x==pytest.approx(n*j.epsilon_nx-j.epsilon_x)
    assert j.P_n==pytest.approx(n*j.epsilon_nn)
    expected_bulk=n*n*(j.epsilon_nn-j.epsilon_nx**2/j.epsilon_xx)
    assert s.bulk_eq==pytest.approx(expected_bulk,rel=3e-15)
    assert s.bulk_frozen==pytest.approx(n*n*j.epsilon_nn,rel=3e-15)
    assert j.dx_eq_dn==pytest.approx(-j.epsilon_nx/j.epsilon_xx)
    assert s.bulk_frozen-s.bulk_eq==pytest.approx(n*n*j.epsilon_nx**2/j.epsilon_xx,rel=2e-13)
    for x in (0.1,0.5,0.9):
        z=m.thermodynamic_jet(n,entropy=0.,composition=x)
        assert z.pressure==pytest.approx(n*z.epsilon_n-z.epsilon,rel=2e-13)
        assert z.P_n==pytest.approx(n*z.epsilon_nn)
        assert z.P_x==pytest.approx(n*z.epsilon_nx-z.epsilon_x)

def test_buoyancy_sign_and_barotropic_limit():
    m=MaterialModel.analytic();q=m.equilibrium_state(.32,entropy=0.)
    a=m.perturbation_response(q,"equilibrated",10+1j);b=m.perturbation_response(q,"frozen_composition",10+1j)
    dp=-.001
    assert schwarzschild_discriminant(q,a,pressure_gradient=dp)==0.
    A=schwarzschild_discriminant(q,b,pressure_gradient=dp)
    assert A<0
    assert A==pytest.approx(dp/(q.epsilon+q.pressure)*(1/q.chi_eq-1/b.chi),rel=5e-15)
    m=MaterialModel.analytic(x_slope=0.,x_curvature=0.)
    q=m.equilibrium_state(.32,entropy=0.)
    b=m.perturbation_response(q,"frozen_composition",0j)
    assert q.bulk_eq==q.bulk_frozen
    assert schwarzschild_discriminant(q,b,pressure_gradient=dp)==0.

@pytest.mark.parametrize("n,entropy,x,side",[(.001,0.,None,None),(1.,0.,None,None),(.16,1.,None,None),
    (.16,None,None,None),(.16,0.,.999,None),(.16,0.,None,"low"),(float("nan"),0.,None,None),
    (True,0.,None,None)])
def test_invalid_analytic_queries(n,entropy,x,side):
    m=MaterialModel.analytic()
    with pytest.raises(MaterialError):m.equilibrium_state(n,entropy,x,side)

def test_geometry_only_no_fake_infinite_speed():
    m=MaterialModel.geometry_only(100.,20.)
    q=m.state_at_pressure(0.)
    assert q.scope=="GEOMETRY_ONLY" and q.chi_eq is None and q.n is None
    r=m.perturbation_response(q,"equilibrated",0j)
    assert r.status=="INPUT_UNDERSPECIFIED" and r.chi is r.gamma is None
    assert m.validate_material_domain()["status"]=="GEOMETRY_ONLY"
    with pytest.raises(MaterialError):m.equilibrium_state(.1,0.)

def test_material_response_not_forgeable_by_state_mutation():
    m=MaterialModel.analytic();q=m.equilibrium_state(.16,0.)
    with pytest.raises(MaterialError,match="state differs"):
        m.perturbation_response(replace(q,bulk_frozen=q.bulk_eq),"frozen_composition",0.)
    with pytest.raises(MaterialError,match="identity"):
        MaterialModel.analytic(k_mev=90.).perturbation_response(q,"equilibrated",0.)
    a=m.perturbation_response(q,"finite_rate",0.)
    assert a.status=="INPUT_UNDERSPECIFIED" and a.chi is None and a.bulk_modulus is None
    assert "G28" in a.reason

def test_identity_and_strict_table_input():
    m=MaterialModel.analytic();raw=m.sampled_table_bytes(17);h=hashlib.sha256(raw).hexdigest()
    z=MaterialModel.tabulated(raw,h)
    n=.32;q=z.equilibrium_state(n,0.)
    a=z.perturbation_response(q,"equilibrated",1+2j)
    b=z.perturbation_response(q,"frozen_composition",1+2j)
    c=z.perturbation_response(q,"equilibrated",1-2j)
    assert len({a.identity,b.identity,c.identity})==3
    assert json.loads(json.dumps(a.to_dict(),allow_nan=False))["units"]==UNITS
    assert a.derivative_identity==z.derivative_identity and a.convention_identity==CANONICAL.fingerprint()
    assert z.identity!=m.identity
    assert z.validate_material_domain()["status"]=="PASS_SAMPLED"
    with pytest.raises(MaterialError,match="digest"):MaterialModel.tabulated(raw+b" ",h)
    d=json.loads(raw)
    for fault in ("units","duplicate","missing","nan","nonpositive","interleaved"):
        p=json.loads(raw)
        if fault=="units":p["units"]["F0"]="J/m^3"
        elif fault=="duplicate":p["rows"].insert(2,p["rows"][1])
        elif fault=="missing":p["rows"][1].pop()
        elif fault=="nan":p["rows"][1][1]=float("nan")
        elif fault=="nonpositive":p["rows"][1][2]=-1.
        elif fault=="interleaved":p["rows"][1],p["rows"][2]=p["rows"][2],p["rows"][1]
        braw=json.dumps(p).encode()
        with pytest.raises(MaterialError):MaterialModel.tabulated(braw,hashlib.sha256(braw).hexdigest())
    for raw in (b'{"x":NaN}',b'{"x":1,"x":2}',b'{"x":1e-999}'):
        with pytest.raises(MaterialError):strict_json(raw)

def test_noncausal_and_unstable_rejected():
    with pytest.raises(MaterialError,match="NONCAUSAL"):
        MaterialModel.analytic(susceptibility_mev=1e8).equilibrium_state(.32,0.)
    for chi in (-.1,0.,1.01,float("nan")):
        with pytest.raises(MaterialError):endpoint_values(100.,1.,chi)

def test_locked_source_old_bulk_closure_only(locked):
    name,m=locked
    assert len(m.source_sha256)==64 and len(m.derivative_identity)==64
    h=.5*m._native.h_max
    if m.transitions and m.transitions[0][1]<=h<=m.transitions[0][2]:h=.4*m._native.h_max
    q=m.state_at_enthalpy(h,entropy=0.)
    old=m._native.state_at_enthalpy(h,"low" if q.side=="low" else "high")
    assert (q.n,q.pressure,q.epsilon,q.chi_eq)==(old["n"],old["p"],old["epsilon"],old["cs2_over_c2"])
    a=m.perturbation_response(q,"equilibrated",1234.+1j)
    b=m.perturbation_response(q,"frozen_composition",1234.+1j)
    assert a.chi==old["cs2_over_c2"] and a.gamma==pytest.approx((old["epsilon"]+old["p"])*old["cs2_over_c2"]/old["p"])
    assert b.status=="INPUT_UNDERSPECIFIED" and b.chi is b.gamma is b.bulk_modulus is None
    assert schwarzschild_discriminant(q,a,pressure_gradient=-.02)==0.
    n=.54 if name=="smooth" else .30385128926615257 if name=="M2" else .192510767556007
    q=m.equilibrium_state(n,entropy=0.)
    assert q.n==pytest.approx(n,rel=2e-10)
    v=m.state_at_enthalpy(0.,entropy=0.)
    assert v.scope=="VACUUM" and v.pressure==v.epsilon==0.
    assert m.perturbation_response(v,"equilibrated",0.).status=="INPUT_UNDERSPECIFIED"
    assert m.validate_material_domain(17)["status"]=="PASS_SAMPLED"

def test_locked_one_sided_gap_and_no_jump_derivative(locked):
    name,m=locked
    if not m.transitions:
        with pytest.raises(MaterialError):m.state_at_enthalpy(.1*m._native.h_max,entropy=0.,side="low")
        return
    h,hl,hh,nl,nh,p=m.transitions[0]
    low=m.state_at_enthalpy(h,entropy=0.,side="low");high=m.state_at_enthalpy(h,entropy=0.,side="high")
    assert low.side=="low_trace" and high.side=="high_trace"
    assert low.n<high.n and low.epsilon<high.epsilon and low.pressure==pytest.approx(high.pressure,rel=2e-12)
    assert (low.epsilon+low.pressure)/low.n==pytest.approx((high.epsilon+high.pressure)/high.n,rel=2e-12)
    for n,side,q in ((nl,"low",low),(nh,"high",high)):
        state=m.equilibrium_state(n,0.,side=side)
        assert state==replace(q,query_kind="density",query_value=n)
        assert state.identity!=q.identity
        assert m.perturbation_response(state,"equilibrated",0.).status=="ACCEPTED"
        with pytest.raises(MaterialError,match="INTERFACE_REQUIRED"):m.equilibrium_state(n,0.)
        with pytest.raises(MaterialError,match="INTERFACE_REQUIRED"):m.equilibrium_state(n,0.,side="high" if side=="low" else "low")
    with pytest.raises(MaterialError,match="INTERFACE_REQUIRED"):m.state_at_enthalpy(h,entropy=0.)
    with pytest.raises(MaterialError,match="gap"):m.equilibrium_state((nl+nh)/2,0.)
    with pytest.raises(MaterialError,match="conflicts"):m.state_at_enthalpy(h/2,entropy=0.,side="high")
    a=m.perturbation_response(low,"equilibrated",0.)
    b=m.perturbation_response(high,"equilibrated",0.)
    assert a.identity!=b.identity
    with pytest.raises(MaterialError,match="INTERFACE_REQUIRED"):schwarzschild_discriminant(low,a,pressure_gradient=-1.)

def native_call(lib,e,p,ce,bf,has,closure,scope):
    a,b,c=ct.c_double(),ct.c_double(),ct.c_double();g,st=ct.c_int(),ct.c_int()
    lib.material_response_point(e,p,ce,bf,has,closure,scope,ct.byref(a),ct.byref(b),ct.byref(c),ct.byref(g),ct.byref(st))
    return st.value,a.value,b.value,c.value if g.value else None

@pytest.fixture(scope="module")
def native_kernel():
    # Test artifact built using the exact new Fortran source, never used as
    # silent fallback by MaterialModel. G17 owns installed native build.
    path=os.environ.get("G02_NATIVE_KERNEL")
    if not path:pytest.fail("G02_NATIVE_KERNEL exact compiled test library required")
    lib=ct.CDLL(path)
    lib.material_response_point.argtypes=[ct.c_double]*4+[ct.c_int]*3+[ct.POINTER(ct.c_double)]*3+[ct.POINTER(ct.c_int)]*2
    lib.material_response_point.restype=None
    return lib

def test_actual_native_material_endpoint(native_kernel,locked):
    name,m=locked;q=m.state_at_enthalpy(.6*m._native.h_max,entropy=0.)
    a=m.perturbation_response(q,"equilibrated",0.)
    r=native_call(native_kernel,q.epsilon,q.pressure,q.chi_eq,0.,0,1,0)
    assert r[0]==0 and r[1:]==pytest.approx((a.chi,a.bulk_modulus,a.gamma),rel=2e-15)
    assert native_call(native_kernel,q.epsilon,q.pressure,q.chi_eq,0.,0,2,0)[0]==2

def test_native_analytic_and_negative(native_kernel):
    m=MaterialModel.analytic()
    for n in np.linspace(.04,.64,25):
        q=m.equilibrium_state(float(n),0.)
        for i,c in enumerate(("equilibrated","frozen_composition"),1):
            a=m.perturbation_response(q,c,0.)
            r=native_call(native_kernel,q.epsilon,q.pressure,q.chi_eq,q.bulk_frozen,1,i,0)
            assert r[0]==0 and r[1:]==pytest.approx((a.chi,a.bulk_modulus,a.gamma),rel=2e-15)
    for e,p,ce,bf,has,c,scope,expected in [
        (100.,10.,.5,0.,0,2,0,2),(100.,10.,.5,10.,1,3,0,2),
        (100.,10.,1.1,10.,1,1,0,3),(100.,10.,.5,111.,1,2,0,3),
        (100.,10.,.5,0.,0,1,1,4),(100.,-1.,.5,0.,0,1,0,1),
        (float("nan"),10.,.5,0.,0,1,0,1),(100.,10.,.5,0.,0,0,0,1),
    ]:assert native_call(native_kernel,e,p,ce,bf,has,c,scope)[0]==expected
    assert native_call(native_kernel,100.,0.,.5,0.,0,1,0)==(0,.5,50.,None)

def test_barotropic_limit_exact_for_entire_fixture_grid():
    m=MaterialModel.analytic(x_slope=0.,x_curvature=0.)
    for n in np.linspace(.04,.64,65):
        q=m.equilibrium_state(float(n),0.)
        r=m.perturbation_response(q,"frozen_composition",0j)
        assert q.bulk_eq==q.bulk_frozen
        assert schwarzschild_discriminant(q,r,pressure_gradient=-.01)==0.

def test_material_schema_and_manifest_identity():
    from jsonschema import Draft202012Validator
    schema=json.loads((ROOT/"specs/full_gr/material.schema.json").read_text())
    Draft202012Validator.check_schema(schema)
    validate=Draft202012Validator(schema).validate
    a=MaterialModel.analytic()
    raw=a.sampled_table_bytes(17)
    t=MaterialModel.tabulated(raw,hashlib.sha256(raw).hexdigest())
    g=MaterialModel.geometry_only(100.,10.)
    for m in (a,t,g):
        validate(json.loads(m.payload))
        validate(json.loads(json.dumps(m.manifest(),allow_nan=False)))
        state=m.state_at_pressure(0.) if m.kind=="geometry" else m.equilibrium_state(.32,0.)
        for closure in ("equilibrated","frozen_composition","finite_rate"):
            r=m.perturbation_response(state,closure,1234.-.2j)
            doc=json.loads(json.dumps(r.to_dict(),allow_nan=False))
            validate(doc)
            assert doc["model_identity"]==m.manifest()["model_identity"]
            assert doc["state_identity"]==state.identity

def test_exact_table_knot_right_trace():
    a=MaterialModel.analytic()
    raw=a.sampled_table_bytes(17)
    m=MaterialModel.tabulated(raw,hashlib.sha256(raw).hexdigest())
    for i in range(1,len(m._rows)-1):
        row=m._rows[i];n=m._params[0]*row[0]
        nn,u=m._u(n)
        assert nn==n and u==row[0]
        base=m._base(u)
        assert base[:3]==m._hermite(u,row,m._rows[i+1],1,2)

def test_unresolved_weak_nonzero_composition_gap_not_neutral():
    m=MaterialModel.analytic(x_slope=1e-10,x_curvature=0.)
    with pytest.raises(MaterialError,match="NUMERICAL_UNRESOLVED"):
        m.equilibrium_state(.32,0.)
