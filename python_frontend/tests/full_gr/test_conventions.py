"""G01 independent fixtures, real phase equivalence and fail-closed routing."""
import importlib.util
import pytest

def test_first_complex_dimensionless_conversion():
    assert importlib.util.find_spec("compose_modes.conventions") is not None, "G01 conventions module missing"
    from compose_modes.conventions import to_dimensionless_omega,from_dimensionless_omega
    z=2*3.141592653589793*2000-0.0125j
    mass=1.4*1.3271244e20/6.67430e-11
    expected=(1.4*1.3271244e20/299792458**3)*z
    w=to_dimensionless_omega(z,mass)
    assert w.real==pytest.approx(expected.real,rel=5e-14,abs=0)
    assert w.imag==pytest.approx(expected.imag,rel=5e-14,abs=0)
    zz=from_dimensionless_omega(w,mass)
    assert zz.real==pytest.approx(z.real,rel=5e-14,abs=0)
    assert zz.imag==pytest.approx(z.imag,rel=5e-14,abs=0)

from dataclasses import replace
import json, math, sys
import numpy as np
from scipy.special import sph_harm_y
from compose_modes.conventions import (CANONICAL as S, ConventionSpec, ModePhase,
    ConventionError, TimePhase, Frame, HarmonicNormalization, Execution, RateEvidence,
    Gauge, DensityKind, Signature, TimeNormalization, FrequencyUnit,
    convert, energy_density_to_mass_equivalent, mass_equivalent_to_energy_density,
    convert_mode_convention, wave_log_derivatives, observables, route_sector,
    harmonic_norms, mode_to_json, mode_from_json, to_dimensionless_omega,
    from_dimensionless_omega)

def mode(**kw):
    return ModePhase(**(dict(ell=2,m=1,omega_real=1234.,omega_imag=-.125,
                rate_evidence="ESTIMATED",imag_uncertainty=.001,amplitude=1.+2j)|kw))

@pytest.mark.parametrize("dim,a,b,x,ref",[
    ("length","km","m",12.,12000.),
    ("time","s","geom_km",.004,1199.169832),
    ("time","ms","s",2.5,.0025),
    ("energy_density","MeV/fm^3","J/m^3",100.,1.602176634e34),
    ("energy_density","J/m^3","geom_km^-2",1e35,6.67430e-11*1e41/299792458.**4),
    ("pressure","Pa","geom_m^-2",1e34,6.67430e-11*1e34/299792458.**4),
    ("gravitational_mass","M_sun_nominal","geom_km",1.4,1.4*1.3271244e20/299792458.**2/1000),
    ("mass_equivalent_density","g/cm^3","kg/m^3",1e15,1e18),
    ("rest_mass_density","kg/m^3","geom_km^-2",1e17,6.67430e-11*1e23/299792458.**2),
    ("baryon_number_density","fm^-3","m^-3",.16,1.6e44),
    ("frequency","Hz","rad/s",-123.,-246.*math.pi),
    ("frequency","rad/s","omega_over_c_km^-1",123.,123000./299792458.),
])
def test_hand_conversion_and_reverse(dim,a,b,x,ref):
    got=convert(x,dim,a,b)
    assert got==pytest.approx(ref,rel=5e-14,abs=0)
    assert convert(got,dim,b,a)==pytest.approx(x,rel=5e-14,abs=0)

def test_density_referent_and_legacy_constants():
    from compose_eos.production_contract import convert as old
    assert convert(100.,"energy_density","MeV/fm^3","geom_km^-2")==pytest.approx(old(100.,"energy_density","MeV/fm^3","geom_km^-2"),rel=5e-14,abs=0)
    e=2e35;rho=energy_density_to_mass_equivalent(e)
    assert rho==pytest.approx(e/299792458.**2,rel=5e-14)
    assert mass_equivalent_to_energy_density(rho)==pytest.approx(e,rel=5e-14)
    with pytest.raises(ConventionError):convert(e,"rest_mass_density","J/m^3","kg/m^3")
    with pytest.raises(ConventionError):convert(.16,"energy_density","fm^-3","J/m^3")

def field(m,s,t,theta,phi_inertial):
    """Independent SciPy CS harmonic at physical azimuth coordinate."""
    from cmath import exp
    a=s.azimuth_sign*m.m
    coeff=m.amplitude
    if s.harmonic_normalization is HarmonicNormalization.NO_CS:coeff*=(-1)**a
    omega=m.omega*({"rad/s":1.,"Hz":2*math.pi,
                      "omega_over_c_km^-1":299792.458,
                      "omega_over_c_m^-1":299792458.}[s.frequency_unit.value])
    ph=phi_inertial-s.rotation_rad_s*t
    ts=-1 if s.time_phase is TimePhase.MINUS_I else 1
    return coeff*sph_harm_y(m.ell,a,theta,ph)*exp(1j*ts*omega*t)

@pytest.mark.parametrize("src_sign",[-1,1])
@pytest.mark.parametrize("dst_sign",[-1,1])
@pytest.mark.parametrize("azimuth",[-1,1])
@pytest.mark.parametrize("conj",[False,True])
@pytest.mark.parametrize("m_index",[-2,-1,0,1,2])
def test_actual_phase_fields(src_sign,dst_sign,azimuth,conj,m_index):
    phase=lambda n:TimePhase.MINUS_I if n==-1 else TimePhase.PLUS_I
    a=replace(S,time_phase=phase(src_sign),azimuth_sign=azimuth,
              frequency_unit=FrequencyUnit.HZ,harmonic_normalization=HarmonicNormalization.NO_CS,
              frame=Frame.COROTATING,rotation_rad_s=700.)
    b=replace(S,time_phase=phase(dst_sign),azimuth_sign=-azimuth,
              frequency_unit=FrequencyUnit.PER_KM)
    x=mode(m=m_index,omega_real=-1000.,omega_imag=-src_sign*.001)
    y=convert_mode_convention(x,a,b,conjugate=conj)
    for t,th,ph in ((0.,.7,1.2),(.0002,1.1,2.3),(.01,2.3,-.5)):
        p=field(x,a,t,th,ph);q=field(y,b,t,th,ph)
        assert q==pytest.approx(p.conjugate() if conj else p,rel=3e-13,abs=3e-15)
    z=convert_mode_convention(y,b,a,conjugate=conj)
    assert z.m==x.m and z.amplitude==x.amplitude
    assert z.omega.real==pytest.approx(x.omega.real,rel=5e-14)
    assert z.omega.imag==pytest.approx(x.omega.imag,rel=5e-14,abs=0)
    assert z.imag_uncertainty==pytest.approx(x.imag_uncertainty,rel=5e-14,abs=0)
    oa,ob=observables(x,a),observables(y,b)
    assert oa["rate_status"]==ob["rate_status"]
    ta,tb=oa["amplitude_time_s"],ob["amplitude_time_s"]
    if ta is None or tb is None:
        assert ta is None and tb is None
    else:
        assert math.isfinite(ta) and math.isfinite(tb)
        assert ta==pytest.approx(tb,rel=5e-14)

def test_positive_time_source_and_outgoing():
    x=mode(omega_real=300.,omega_imag=.25,imag_uncertainty=.001)
    a=replace(S,time_phase=TimePhase.PLUS_I)
    y=convert_mode_convention(x,a,S)
    assert y.omega==complex(-300,-.25) and y.m==1
    z=convert_mode_convention(x,a,S,conjugate=True)
    assert z.omega==complex(300,-.25) and z.m==-1 and z.amplitude==-x.amplitude.conjugate()
    dt,dr=wave_log_derivatives(y.omega,S)
    assert dt.real<0 and dr.real>0
    assert dt==-299792458*dr
    assert (-299792458.**2*(dt.conjugate()*dr).real)>0
    _,di=wave_log_derivatives(y.omega,S,outgoing=False)
    assert (-299792458.**2*(dt.conjugate()*di).real)<0
    dts,drs=wave_log_derivatives(x.omega,a)
    assert dts==dt and drs==dr
    # Mutation wrong spatial sign gives inward scalar flux, not outgoing.
    assert (-299792458.**2*(dt.conjugate()*(-dr)).real)<0

def test_corotating_pattern_and_corotation():
    x=mode(m=2,omega_real=-200.)
    c=replace(S,frame=Frame.COROTATING,rotation_rad_s=100.)
    y=convert_mode_convention(x,c,S)
    assert y.omega_real==0 and y.omega_imag==x.omega_imag
    assert observables(x,c)["pattern_frequency_hz"]==0
    y=convert_mode_convention(mode(m=2,omega_real=-300.),c,S)
    assert y.omega_real==-100
    assert observables(y,S)["pattern_frequency_hz"]==pytest.approx(-100/(4*math.pi))

@pytest.mark.parametrize("kw,status",[
    (dict(omega_imag=-.125,imag_uncertainty=.001),"DAMPED"),
    (dict(omega_imag=.125,imag_uncertainty=.001),"GROWING"),
    (dict(omega_real=0.,omega_imag=0.,imag_uncertainty=0.,rate_evidence="EXACT",reason="analytic translation toy"),"NEUTRAL"),
    (dict(omega_imag=0.,imag_uncertainty=.001),"DAMPING_UNRESOLVED"),
    (dict(omega_imag=-.005,imag_uncertainty=.001),"DAMPING_UNRESOLVED"),
    (dict(omega_imag=None,imag_uncertainty=None,rate_evidence="UNKNOWN",reason="imaginary component unavailable"),"DAMPING_UNRESOLVED"),
    (dict(omega_imag=-.125,imag_uncertainty=None,rate_evidence="UNKNOWN",reason="no error budget"),"DAMPING_UNRESOLVED"),
    (dict(omega_real=None,omega_imag=None,rate_evidence="NOT_RUN",imag_uncertainty=None,execution="NOT_RUN",reason="no run",amplitude=None),"NOT_RUN"),
    (dict(execution="UNRESOLVED",reason="root not admitted"),"EXECUTION_UNRESOLVED"),
])
def test_nullable_rate_json(kw,status):
    x=mode(**kw)
    y,s=mode_from_json(mode_to_json(x,S));assert x==y and s==S
    assert s.fingerprint()==S.fingerprint()
    o=observables(y,s);assert o["rate_status"]==status
    if status in ("GROWING","DAMPED"):
        assert o["amplitude_time_s"]==8 and o["energy_time_s"]==4
    else:assert o["amplitude_time_s"] is None and o["energy_time_s"] is None
    assert observables(mode(m=0),S)["pattern_frequency_hz"] is None

@pytest.mark.parametrize("geo,l,m,p,kw,sector,owner",[
    ("spherical",0,0,"polar",{},"radial_l0","G05"),
    ("spherical",1,-1,"polar",{},"dipole_polar_l1","G06"),
    ("spherical",1,1,"axial",{},"dipole_axial_l1","G06"),
    ("spherical",2,-2,"polar",{},"polar_l_ge_2","G07"),
    ("spherical",9,8,"axial",{},"axial_l_ge_2","G08"),
    ("slow_uniform_rotation",None,-2,"coupled",dict(ell_max=6,rotation_order=1),"slow_rotation_m_coupled","G21"),
    ("rapid_uniform_rotation",None,0,"coupled",dict(ell_max=6),"rapid_rotation_m_coupled","G23"),
])
def test_sector_routes(geo,l,m,p,kw,sector,owner):
    r=route_sector(geo,l,m,p,**kw)
    assert r.sector.value==sector and r.owner==owner and not r.operator_implemented

@pytest.mark.parametrize("args,kw",[
    (("spherical",0,0,"axial"),{}),
    (("spherical",1,2,"polar"),{}),
    (("spherical",True,0,"polar"),{}),
    (("spherical",2,0,"coupled"),{}),
    (("spherical",None,0,"polar"),{}),
    (("rapid_uniform_rotation",2,0,"polar"),dict(ell_max=6)),
    (("slow_uniform_rotation",None,2,"coupled"),dict(ell_max=1,rotation_order=2)),
    (("slow_uniform_rotation",None,2,"coupled"),dict(ell_max=6,rotation_order=0)),
    (("rapid_uniform_rotation",None,2,"coupled"),dict(ell_max=6,rotation_order=1)),
])
def test_invalid_sector(args,kw):
    with pytest.raises(ConventionError):route_sector(*args,**kw)

def test_low_multipole_basis():
    assert harmonic_norms(0,0)["vector"]==harmonic_norms(0,0)["stf_tensor"]==0
    assert harmonic_norms(1,1)["vector"]==2 and harmonic_norms(1,1)["stf_tensor"]==0
    assert harmonic_norms(2,-1)["stf_tensor"]==12
    assert harmonic_norms(3,0)["polar_parity"]==-1
    assert harmonic_norms(3,0)["axial_parity"]==1

@pytest.mark.parametrize("kw",[
    dict(signature=Signature.PLUS_MINUS),dict(gauge=Gauge.HILBERT),
    dict(density_kind=DensityKind.REST_MASS),dict(time_normalization=TimeNormalization.CUTOFF),
])
def test_no_unproved_physical_conversion(kw):
    with pytest.raises(ConventionError):convert_mode_convention(mode(),S,replace(S,**kw))

@pytest.mark.parametrize("bad",[float("nan"),float("inf"),-float("inf"),True,1e-320])
def test_nonfinite_and_range(bad):
    with pytest.raises(ConventionError):convert(bad,"frequency","Hz","rad/s")
    with pytest.raises(ConventionError):mode(omega_imag=bad)

def test_range_and_exact_zero():
    with pytest.raises(ConventionError):convert(sys.float_info.max,"frequency","Hz","rad/s")
    with pytest.raises(ConventionError):to_dimensionless_omega(1e-307j,1.)
    with pytest.raises(ConventionError):to_dimensionless_omega(1.,0.)
    with pytest.raises(ConventionError):mode(rate_evidence="EXACT",imag_uncertainty=0.)
    with pytest.raises(ConventionError):mode(rate_evidence="ESTIMATED",imag_uncertainty=0.)
    o=observables(mode(omega_imag=-sys.float_info.max,rate_evidence="EXACT",imag_uncertainty=0.,reason="analytic scale fixture"),S)
    assert o["rate_status"]=="DAMPED" and o["time_status"]=="RANGE_UNRESOLVED"
    assert o["amplitude_time_s"] is None
    a=mode(omega_real=1e100,omega_imag=-1e-100,imag_uncertainty=1e-102)
    b=convert_mode_convention(a,S,replace(S,frequency_unit=FrequencyUnit.HZ))
    assert b.omega.imag!=0 and b.omega.real!=0
    assert convert_mode_convention(b,replace(S,frequency_unit=FrequencyUnit.HZ),S).omega.imag==pytest.approx(a.omega.imag,rel=5e-14,abs=0)

def test_wire_rejects_identity_nonfinite_and_wrong_null():
    d=json.loads(mode_to_json(mode(),S))
    d["convention"]["frame"]="uniform_corotating"
    with pytest.raises(ConventionError,match="identity"):mode_from_json(json.dumps(d))
    raw=mode_to_json(mode(),S)
    with pytest.raises(ConventionError,match="duplicate"):mode_from_json(raw.replace('"m":1','"m":1,"m":1'))
    with pytest.raises(ConventionError):mode_from_json(raw.replace('"imag":-0.125','"imag":1e999'))
    with pytest.raises(ConventionError):mode_from_json(raw.replace('"imag":-0.125','"imag":NaN'))
    with pytest.raises(ConventionError):mode_from_json(raw.replace('"imag":-0.125','"imag":null'))

def test_corotation_rounded_product_does_not_create_false_zero():
    # In exact binary64-input arithmetic, 3*(1+2^-52) - (3+2^-50)
    # is -2^-52, not zero. Multiplying 3*Omega first rounds to 3+2^-50.
    a=replace(S,frame=Frame.COROTATING,rotation_rad_s=1+2**-52)
    x=mode(ell=3,m=3,omega_real=-(3+2**-50))
    y=convert_mode_convention(x,a,S)
    assert y.omega_real==-2**-52
    assert observables(y,S)["pattern_frequency_hz"]<0

def test_json_tiny_literal_not_silently_zero():
    raw=mode_to_json(mode(),S)
    with pytest.raises(ConventionError,match="underflow"):
        mode_from_json(raw.replace('"real":1234.0','"real":1e-999'))

def test_actual_amplitude_and_energy_envelope():
    from cmath import exp
    for g in (-.125,.125):
        x=mode(omega_imag=g)
        o=observables(x,S)
        amplitude=abs(exp(-1j*x.omega*o["amplitude_time_s"]))
        square=abs(exp(-1j*x.omega*o["energy_time_s"]))**2
        expected=math.exp(-1 if g<0 else 1)
        assert amplitude==pytest.approx(expected,rel=5e-14)
        assert square==pytest.approx(expected,rel=5e-14)

def test_convention_spec_matches_executable_and_epoch():
    from pathlib import Path
    from compose_modes import conventions as c
    root=Path(__file__).resolve().parents[3]
    d=json.loads((root/"specs/full_gr/conventions.json").read_text())
    assert d["schema"]==c.VERSION and d["canonical"]==S.to_dict()
    assert d["canonical_sha256"]==S.fingerprint()
    assert d["unit_groups"]=={k:list(v) for k,v in c.UNITS.items()}
    for k,values in d["accepted_enums"].items():
        assert values==[v.value for v in getattr(c,k)]
    assert d["constants"]["c_m_s"]=="299792458"
    assert all(not x["operator_implemented"] for x in d["equation_routes"])

def test_g01_exact_overlay_and_no_scientific_promotion():
    from pathlib import Path
    import runpy
    root=Path(__file__).resolve().parents[3]
    m=runpy.run_path(str(root/"scripts/validate_full_gr_epoch.py"))
    d=m["read"](root/"specs/full_gr/dag_lock.json")
    for passed in (False,True):
        state=m["g01_overlay"](d,passed)
        assert m["verify_current_overlay"](d,state)==state
        assert state["next_node"]==("G02" if passed else "G01")
        assert state["scientific_solver_execution"]=="NOT_RUN"
        assert state["scientific_acceptance_pass_count"]==0
    state["nodes"]["G04"]="READY"
    with pytest.raises(ValueError,match="dependency readiness"):m["verify_current_overlay"](d,state)
    state=m["g01_overlay"](d,True);state["scientific_acceptance_pass_count"]=8
    with pytest.raises(ValueError,match="claim"):m["verify_current_overlay"](d,state)
    live=m["read"](root/"specs/full_gr/dag_status.json")
    assert m["verify_current_overlay"](d,live)==live

@pytest.mark.parametrize("g,status", [(-.125,"DAMPED"),(.125,"GROWING"),(0.,"NEUTRAL")])
def test_wire_retains_signed_pattern_and_explicit_growth_damping(g,status):
    x=mode(m=-1,omega_real=1234.,omega_imag=g,rate_evidence="EXACT",
           imag_uncertainty=0.,reason="analytic oscillator")
    raw=mode_to_json(x,S);d=json.loads(raw);o=d["observables"]
    assert o["rate_status"]==status
    assert o["pattern_frequency_hz"]==-1234./(2*math.pi)
    assert o["amplitude_damping_time_s"]==(8 if g<0 else None)
    assert o["energy_damping_time_s"]==(4 if g<0 else None)
    assert o["amplitude_growth_time_s"]==(8 if g>0 else None)
    assert o["energy_growth_time_s"]==(4 if g>0 else None)
    assert mode_from_json(raw)==(x,S)
    d["observables"]["pattern_frequency_hz"]=0.
    with pytest.raises(ConventionError,match="observable"):mode_from_json(json.dumps(d))

def test_wire_does_not_claim_asymptotic_time_for_cutoff():
    spec=replace(S,time_normalization=TimeNormalization.CUTOFF)
    x=mode()
    d=json.loads(mode_to_json(x,spec))
    assert d["observables"] is None
    assert d["observables_reason"]=="asymptotic time normalization unavailable"
    assert mode_from_json(json.dumps(d))==(x,spec)
