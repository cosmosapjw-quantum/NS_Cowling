"""G01 full-GR convention arithmetic, not a stellar spectral solver.

Canonical: (-,+,+,+), exp(-i omega t + i m phi), asymptotic t in seconds.
A ModePhase is a coefficient in a declared harmonic basis, NOT a generic
metric/displacement eigenvector. Source-specific tensor/component factors and
gauge/coordinate/time-normalization transformations must be done separately.
"""
from __future__ import annotations
from dataclasses import asdict, dataclass, replace
from enum import Enum
from decimal import Decimal
from fractions import Fraction
import hashlib
import json
import math
import sys

# Reuse frozen N01 constants, without widening the old request contract.
from compose_eos.stellar_background import C_SI, G_SI, GM_SUN_NOMINAL, MEV_FM3_TO_PA

VERSION = "ns_cowling.full_gr.conventions.v1"
TINY = sys.float_info.min
HUGE = sys.float_info.max
M_SUN_KG = GM_SUN_NOMINAL / G_SI

class ConventionError(ValueError):
    pass

def need(test, message):
    if not test:
        raise ConventionError(message)

def real(x, name):
    need(type(x) in (int, float), name + ": real scalar required")
    try:
        y = float(x)
    except OverflowError as exc:
        raise ConventionError(name + ": binary64 overflow") from exc
    need(math.isfinite(y) and (y == 0 or abs(y) >= TINY),
         name + ": finite normal binary64 or zero required")
    return y

def scalar_scale(x, factor):
    x = real(x, "conversion component")
    factor = real(factor, "conversion factor")
    need(factor > 0, "positive factor required")
    y = real(x * factor, "conversion result")
    need(x == 0 or y != 0, "conversion underflow")
    return y

def complex_value(z, name="complex value"):
    need(type(z) in (int, float, complex), name + ": numeric scalar required")
    if type(z) is complex:
        return complex(real(z.real, name+".real"), real(z.imag, name+".imag"))
    return complex(real(z, name), 0.)

def scale_complex(z, factor):
    z = complex_value(z)
    return complex(scalar_scale(z.real, factor), scalar_scale(z.imag, factor))

# Each factor maps the indicated unit into the SI unit of its own dimension.
# Pressure and total energy density have equal dimensions but different
# referents; rest-mass density is not total energy density divided by c^2.
_C = C_SI
_G = G_SI
_E = _C**4/_G
_RHO = _C**2/_G
UNITS = {
    "length": {"m":1., "km":1e3},
    "time": {"s":1., "ms":1e-3, "geom_m":1/_C, "geom_km":1e3/_C},
    "gravitational_mass": {"kg":1., "M_sun_nominal":M_SUN_KG,
                           "geom_m":_RHO, "geom_km":1e3*_RHO},
    "energy_density": {"J/m^3":1., "Pa":1., "MeV/fm^3":MEV_FM3_TO_PA,
                       "geom_m^-2":_E, "geom_km^-2":1e-6*_E},
    "pressure": {"Pa":1., "MeV/fm^3":MEV_FM3_TO_PA,
                 "geom_m^-2":_E, "geom_km^-2":1e-6*_E},
    "mass_equivalent_density": {"kg/m^3":1., "g/cm^3":1e3,
                                "geom_m^-2":_RHO,"geom_km^-2":1e-6*_RHO},
    "rest_mass_density": {"kg/m^3":1., "g/cm^3":1e3,
                          "geom_m^-2":_RHO,"geom_km^-2":1e-6*_RHO},
    "baryon_number_density": {"m^-3":1., "fm^-3":1e45},
    "frequency": {"rad/s":1., "Hz":math.tau,
                  "omega_over_c_m^-1":_C, "omega_over_c_km^-1":_C/1e3},
    "dimensionless": {"1":1.},
}

def convert(value, dimension, source_unit, target_unit):
    need(type(dimension) is str and dimension in UNITS, "unknown dimension")
    u = UNITS[dimension]
    need(type(source_unit) is str and type(target_unit) is str
         and source_unit in u and target_unit in u, "unit/referent mismatch")
    f = u[source_unit]/u[target_unit]
    return scale_complex(value, f) if dimension == "frequency" and type(value) is complex else scalar_scale(value, f)

def energy_density_to_mass_equivalent(epsilon_j_m3):
    return scalar_scale(epsilon_j_m3, 1/_C**2)

def mass_equivalent_to_energy_density(rho_kg_m3):
    return scalar_scale(rho_kg_m3, _C**2)

def mass_time_scale(mass_kg):
    mass = real(mass_kg, "gravitational mass kg")
    need(mass > 0, "positive gravitational mass required")
    return scalar_scale(mass, _G/_C**3)

def to_dimensionless_omega(omega_rad_s, mass_kg):
    return scale_complex(omega_rad_s, mass_time_scale(mass_kg))

def from_dimensionless_omega(eta, mass_kg):
    return scale_complex(eta, real(1/mass_time_scale(mass_kg), "inverse mass time"))

class TimePhase(str, Enum):
    MINUS_I = "exp(-i omega t)"
    PLUS_I = "exp(+i omega t)"

class FrequencyUnit(str, Enum):
    RAD_S = "rad/s"
    HZ = "Hz"
    PER_M = "omega_over_c_m^-1"
    PER_KM = "omega_over_c_km^-1"

class Frame(str, Enum):
    INERTIAL = "inertial"
    COROTATING = "uniform_corotating"

class HarmonicNormalization(str, Enum):
    CS = "orthonormal_condon_shortley"
    NO_CS = "orthonormal_no_cs_phase"

class DensityKind(str, Enum):
    ENERGY = "total_energy_density"
    MASS_EQUIVALENT = "mass_equivalent_density"
    REST_MASS = "rest_mass_density"
    BARYON = "baryon_number_density"

class Gauge(str, Enum):
    RW = "regge_wheeler"
    HILBERT = "hilbert"
    RADIAL = "radial_areal"
    DIPOLE = "dipole_com"
    ROTATION = "stationary_angular_momentum"
    INVARIANT = "gauge_invariant"
    UNSPECIFIED = "unspecified"

class TimeNormalization(str, Enum):
    INFINITY = "infinity_normalized"
    CUTOFF = "finite_cutoff_schwarzschild_time"

class Signature(str, Enum):
    MINUS_PLUS = "-+++"
    PLUS_MINUS = "+---"

def enum(cls, x, name):
    try:
        return cls(x)
    except (ValueError, TypeError) as exc:
        raise ConventionError(name + ": unsupported value") from exc

def integer(x, name, low, high):
    need(type(x) is int and low <= x <= high, name+": integer outside representable index range")
    return x

# Index storage limit, not a claim of numerical support at arbitrarily high l.
INDEX_MAX = 2**31-1
def lm(ell, m):
    integer(m,"m",-INDEX_MAX,INDEX_MAX)
    if ell is not None:
        integer(ell,"ell",0,INDEX_MAX)
        need(abs(m)<=ell, "|m| > ell")

@dataclass(frozen=True)
class ConventionSpec:
    signature: Signature = Signature.MINUS_PLUS
    time_phase: TimePhase = TimePhase.MINUS_I
    azimuth_sign: int = 1
    frequency_unit: FrequencyUnit = FrequencyUnit.RAD_S
    frame: Frame = Frame.INERTIAL
    rotation_rad_s: float = 0.
    harmonic_normalization: HarmonicNormalization = HarmonicNormalization.CS
    density_kind: DensityKind = DensityKind.ENERGY
    gauge: Gauge = Gauge.RW
    time_normalization: TimeNormalization = TimeNormalization.INFINITY

    def __post_init__(self):
        for name,cls in (("signature",Signature),("time_phase",TimePhase),
                         ("frequency_unit",FrequencyUnit),("frame",Frame),
                         ("harmonic_normalization",HarmonicNormalization),
                         ("density_kind",DensityKind),("gauge",Gauge),
                         ("time_normalization",TimeNormalization)):
            object.__setattr__(self,name,enum(cls,getattr(self,name),name))
        need(type(self.azimuth_sign) is int and self.azimuth_sign in (-1,1),"azimuth sign")
        o=real(self.rotation_rad_s,"rotation rad/s")
        need(self.frame is Frame.COROTATING or o==0,"inertial convention cannot carry a frame shift")
        object.__setattr__(self,"rotation_rad_s",o)

    @property
    def time_sign(self):
        return -1 if self.time_phase is TimePhase.MINUS_I else 1

    def to_dict(self):
        return {k:(v.value if isinstance(v,Enum) else v) for k,v in asdict(self).items()}

    def fingerprint(self):
        return hashlib.sha256(json.dumps({"version":VERSION,**self.to_dict()},
          sort_keys=True,separators=(",",":"),allow_nan=False).encode()).hexdigest()

CANONICAL = ConventionSpec()

class Execution(str, Enum):
    COMPUTED = "COMPUTED"
    UNRESOLVED = "UNRESOLVED"
    NOT_RUN = "NOT_RUN"

class RateEvidence(str, Enum):
    EXACT = "EXACT"
    ESTIMATED = "ESTIMATED"
    UNKNOWN = "UNKNOWN"
    NOT_RUN = "NOT_RUN"

@dataclass(frozen=True)
class ModePhase:
    """Nullable components in spec.frequency_unit, not an admitted eigenmode.

    EXACT requires an explicit physical/analytic reason; caller remains
    responsible for that evidence. ESTIMATED is an actual positive error.
    The optional coefficient multiplies the declared scalar harmonic (or
    real-linear harmonic derivative basis), never arbitrary source variables.
    """
    ell: int | None
    m: int
    omega_real: float | None
    omega_imag: float | None
    rate_evidence: RateEvidence
    imag_uncertainty: float | None
    execution: Execution = Execution.COMPUTED
    reason: str | None = None
    amplitude: complex | None = None

    def __post_init__(self):
        lm(self.ell,self.m)
        ev=enum(RateEvidence,self.rate_evidence,"rate evidence")
        ex=enum(Execution,self.execution,"execution")
        object.__setattr__(self,"rate_evidence",ev)
        object.__setattr__(self,"execution",ex)
        for key in ("omega_real","omega_imag","imag_uncertainty"):
            x=getattr(self,key)
            if x is not None:object.__setattr__(self,key,real(x,key))
        if self.amplitude is not None:
            need(self.ell is not None,"scalar harmonic coefficient requires ell")
            object.__setattr__(self,"amplitude",complex_value(self.amplitude,"amplitude"))
        need(self.reason is None or (type(self.reason) is str and bool(self.reason.strip())),"reason must be nonempty text")
        if ex is Execution.NOT_RUN:
            need(ev is RateEvidence.NOT_RUN and self.omega_real is None and self.omega_imag is None
                 and self.amplitude is None and self.reason is not None,"not-run mode must not contain a computed value")
        elif ex is Execution.COMPUTED:
            need(self.omega_real is not None or self.omega_imag is not None,"computed mode requires at least one component")
            need(ev is not RateEvidence.NOT_RUN,"computed mode cannot use not-run rate")
        else:need(self.reason is not None,"unresolved execution requires reason")
        if ev is RateEvidence.EXACT:
            need(self.omega_imag is not None and self.imag_uncertainty==0 and self.reason is not None,"exact rate requires value, zero uncertainty and reason")
        elif ev is RateEvidence.ESTIMATED:
            need(self.omega_imag is not None and self.imag_uncertainty is not None and self.imag_uncertainty>0,"estimated rate requires positive uncertainty")
        else:
            need(self.imag_uncertainty is None and self.reason is not None,"unknown/not-run rate requires null uncertainty and reason")
            if ev is RateEvidence.NOT_RUN:need(self.omega_imag is None,"not-run rate has no imaginary estimate")

    @property
    def omega(self):
        return None if self.omega_real is None or self.omega_imag is None else complex(self.omega_real,self.omega_imag)

def _phase(m, spec):
    return -1 if spec.harmonic_normalization is HarmonicNormalization.NO_CS and m%2 else 1

def convert_mode_convention(mode, source_spec, target_spec, *, conjugate=False):
    """Transform phase/frequency and optional scalar harmonic coefficient.

    Default preserves the complex field. conjugate=True preserves its real
    part by conjugating the whole field, including m and coefficient.
    Gauge, metric signature, density referent, or time-normalization changes
    are not a frequency conversion and are deliberately rejected.
    """
    need(isinstance(mode,ModePhase) and isinstance(source_spec,ConventionSpec) and isinstance(target_spec,ConventionSpec),"typed mode/spec required")
    need(type(conjugate) is bool,"conjugate flag")
    a,b=source_spec,target_spec
    for k in ("signature","gauge","density_kind","time_normalization"):
        need(getattr(a,k)==getattr(b,k),k+": explicit physical/basis map required")
    need(a.time_normalization is TimeNormalization.INFINITY or a.frame==b.frame and a.rotation_rad_s==b.rotation_rad_s,
         "frame change requires infinity-normalized coordinate time")
    need(mode.amplitude is None or a.gauge is not Gauge.UNSPECIFIED,
         "unknown source gauge: coefficient conversion not established")
    m=a.azimuth_sign*mode.m
    q=-1 if conjugate else 1
    target_m=q*m*b.azimuth_sign
    if a==b and not conjugate:return mode
    units=UNITS["frequency"]
    fa,fb=units[a.frequency_unit.value],units[b.frequency_unit.value]
    def out(x):
        return scalar_scale(x,fa/fb)
    wr=None
    if mode.omega_real is not None:
        if a.rotation_rad_s==b.rotation_rad_s:
            wr=out(b.time_sign*a.time_sign*q*mode.omega_real)
        else:
            # Exact rational arithmetic on the binary64 input coefficients:
            # rounding m*Omega before cancellation can fabricate a zero.
            # This does not resolve physical input/2pi uncertainty.
            w=-a.time_sign*Fraction(mode.omega_real)*Fraction(fa)
            shift=m*(Fraction(a.rotation_rad_s)-Fraction(b.rotation_rad_s))
            target=-b.time_sign*q*(w+shift)/Fraction(fb)
            try: wr=real(float(target),"transformed real frequency")
            except OverflowError as exc:raise ConventionError("frame frequency overflow") from exc
            need(target==0 or wr!=0,"frame frequency underflow")
    wi=None if mode.omega_imag is None else out(b.time_sign*a.time_sign*mode.omega_imag)
    u=None if mode.imag_uncertainty is None else out(mode.imag_uncertainty)
    amp=mode.amplitude
    if amp is not None:
        # Y_l,m* = (-1)^m Y_l,-m in CS basis; all normalization
        # scales here are real signs. Derivative tensor bases must be real-linear.
        amp=amp.conjugate()*(-1 if m%2 else 1) if conjugate else amp
        amp=amp*_phase(m,a)*_phase(q*m,b)
    return replace(mode,m=target_m,omega_real=wr,omega_imag=wi,imag_uncertainty=u,amplitude=amp)

def wave_log_derivatives(omega_rad_s, spec, *, outgoing=True):
    """Flat asymptotic phase only. No curved-space flux normalization."""
    need(isinstance(spec,ConventionSpec) and spec.frame is Frame.INERTIAL
         and spec.time_normalization is TimeNormalization.INFINITY
         and spec.frequency_unit is FrequencyUnit.RAD_S,"asymptotic inertial rad/s wave required")
    need(type(outgoing) is bool,"wave direction")
    dt=spec.time_sign*1j*complex_value(omega_rad_s)
    dr=scale_complex(dt,1/_C)*(-1 if outgoing else 1)
    return dt,dr

def observables(mode, spec):
    """Coordinate-time signed frequencies and amplitude/energy e-fold times.

    Neutral requires an exact zero imaginary rate; small or unknown errors
    never turn a numerical zero into a neutral-mode claim. A rate sign is
    not proof of dynamical eigenmode identity or energetic instability.
    """
    target=replace(spec,time_phase=TimePhase.MINUS_I,azimuth_sign=1,
                   frequency_unit=FrequencyUnit.RAD_S,frame=Frame.INERTIAL,rotation_rad_s=0.)
    need(target.time_normalization is TimeNormalization.INFINITY,"asymptotic observables require infinity-normalized time")
    # Observable extraction concerns frequency metadata, not the source
    # coefficient's gauge-dependent tensor basis.
    a=convert_mode_convention(replace(mode,amplitude=None),spec,target)
    f=None if a.omega_real is None else convert(a.omega_real,"frequency","rad/s","Hz")
    pattern=None if f is None or a.m==0 else real(f/a.m,"pattern frequency")
    if f not in (None,0) and a.m!=0:need(pattern!=0,"pattern frequency underflow")
    out=dict(frequency_hz=f,pattern_frequency_hz=pattern,
        pattern_reason="axisymmetric m=0" if a.m==0 else "real part unavailable" if f is None else None,
        omega_imag_rad_s=a.omega_imag,imag_uncertainty_rad_s=a.imag_uncertainty,
        rate_status="DAMPING_UNRESOLVED",amplitude_time_s=None,energy_time_s=None,
        amplitude_damping_time_s=None,energy_damping_time_s=None,
        amplitude_growth_time_s=None,energy_growth_time_s=None,time_status="NOT_RESOLVED")
    if a.execution is Execution.NOT_RUN:
        out["rate_status"]="NOT_RUN";return out
    if a.execution is Execution.UNRESOLVED:
        out["rate_status"]="EXECUTION_UNRESOLVED";return out
    g=a.omega_imag
    if a.rate_evidence is RateEvidence.EXACT and g==0:
        out.update(rate_status="NEUTRAL",time_status="NOT_APPLICABLE");return out
    if (g is None or a.rate_evidence in (RateEvidence.UNKNOWN,RateEvidence.NOT_RUN)
        or a.rate_evidence is RateEvidence.ESTIMATED and abs(g)/a.imag_uncertainty<=5):
        return out
    out["rate_status"]="DAMPED" if g<0 else "GROWING"
    try:
        out.update(amplitude_time_s=real(1/abs(g),"amplitude time"),
                   energy_time_s=real(.5/abs(g),"energy time"),time_status="RESOLVED")
    except ConventionError:
        out.update(amplitude_time_s=None,energy_time_s=None,time_status="RANGE_UNRESOLVED")
    if out["time_status"]=="RESOLVED":
        kind="damping" if g<0 else "growth"
        out["amplitude_"+kind+"_time_s"]=out["amplitude_time_s"]
        out["energy_"+kind+"_time_s"]=out["energy_time_s"]
    return out

class Geometry(str, Enum):
    SPHERICAL="spherical"
    SLOW_ROTATION="slow_uniform_rotation"
    RAPID_ROTATION="rapid_uniform_rotation"
class Parity(str, Enum):
    POLAR="polar"
    AXIAL="axial"
    COUPLED="coupled"
class Sector(str, Enum):
    RADIAL="radial_l0"
    DIPOLE_POLAR="dipole_polar_l1"
    DIPOLE_AXIAL="dipole_axial_l1"
    POLAR="polar_l_ge_2"
    AXIAL="axial_l_ge_2"
    SLOW="slow_rotation_m_coupled"
    RAPID="rapid_rotation_m_coupled"

@dataclass(frozen=True)
class SectorRoute:
    sector: Sector
    owner: str
    radiative_multipoles_possible: bool
    operator_implemented: bool = False

def route_sector(geometry, ell, m, parity, *, ell_max=None, rotation_order=None):
    """Typed equation-family routing for perfect/stratified fluid scope only.

    Later nodes implement operators. No route asserts an eigenmode, physical
    zero sector dimension, or radiative spectrum in the supplied model.
    """
    geo=enum(Geometry,geometry,"geometry");p=enum(Parity,parity,"parity")
    lm(ell,m)
    if geo is Geometry.SPHERICAL:
        need(ell is not None and ell_max is None and rotation_order is None,"spherical harmonic required, no rotation controls")
        need(p is not Parity.COUPLED,"spherical sectors uncoupled")
        if ell==0:
            need(p is Parity.POLAR,"axial monopole absent")
            return SectorRoute(Sector.RADIAL,"G05",False)
        if ell==1:
            return SectorRoute(Sector.DIPOLE_POLAR if p is Parity.POLAR else Sector.DIPOLE_AXIAL,"G06",False)
        return SectorRoute(Sector.POLAR if p is Parity.POLAR else Sector.AXIAL,
                           "G07" if p is Parity.POLAR else "G08",True)
    need(ell is None and p is Parity.COUPLED,"rotation requires fixed-m coupled sector, not a pure ell")
    integer(ell_max,"ell_max",max(abs(m),1),INDEX_MAX)
    if geo is Geometry.SLOW_ROTATION:
        need(type(rotation_order) is int and rotation_order in (1,2),"explicit slow rotation order 1 or 2")
        return SectorRoute(Sector.SLOW,"G21",ell_max>=2)
    need(rotation_order is None,"rapid rotation does not use perturbative order")
    return SectorRoute(Sector.RAPID,"G23",ell_max>=2)

def harmonic_norms(ell,m):
    """Unit scalar Y, D_A Y and STF Hessian norms on unit S2."""
    need(ell is not None,"single harmonic required")
    lm(ell,m)
    L=ell*(ell+1)
    return dict(scalar=1,vector=L,stf_tensor=L*(L-2)//2,
                polar_parity=(-1 if ell%2 else 1),axial_parity=(1 if ell%2 else -1))

def mode_to_json(mode,spec):
    need(isinstance(mode,ModePhase) and isinstance(spec,ConventionSpec),"typed mode/spec required")
    a=mode.amplitude
    data=dict(schema=VERSION,convention=spec.to_dict(),convention_sha256=spec.fingerprint(),
        mode=dict(ell=mode.ell,m=mode.m,omega=dict(real=mode.omega_real,imag=mode.omega_imag),
            rate_evidence=mode.rate_evidence.value,imag_uncertainty=mode.imag_uncertainty,
            execution=mode.execution.value,reason=mode.reason,
            amplitude=None if a is None else dict(real=a.real,imag=a.imag)))
    data["observables"],data["observables_reason"]=_wire_observables(mode,spec)
    return json.dumps(data,sort_keys=True,separators=(",",":"),allow_nan=False)

def _wire_observables(mode,spec):
    if spec.time_normalization is not TimeNormalization.INFINITY:
        return None,"asymptotic time normalization unavailable"
    return observables(mode,spec),None

def _keys(x,keys):
    need(type(x) is dict and set(x)==set(keys),"missing/unexpected wire fields")

def mode_from_json(raw):
    def unique(pairs):
        d={}
        for k,v in pairs:
            need(k not in d,"duplicate JSON key")
            d[k]=v
        return d
    def bad(x):raise ConventionError("nonfinite JSON constant "+x)
    def parse_float(token):
        value=float(token)
        need(value!=0 or Decimal(token)==0,"JSON number underflow")
        return real(value,"JSON number")
    d=json.loads(raw,object_pairs_hook=unique,parse_constant=bad,parse_float=parse_float)
    _keys(d,("schema","convention","convention_sha256","mode","observables","observables_reason"))
    need(d["schema"]==VERSION,"wrong schema")
    _keys(d["convention"],CANONICAL.to_dict())
    spec=ConventionSpec(**d["convention"])
    need(d["convention_sha256"]==spec.fingerprint(),"convention identity mismatch")
    m=d["mode"]
    _keys(m,("ell","m","omega","rate_evidence","imag_uncertainty","execution","reason","amplitude"))
    _keys(m["omega"],("real","imag"))
    a=m["amplitude"]
    if a is not None:
        _keys(a,("real","imag"))
        a=complex(real(a["real"],"amplitude real"),real(a["imag"],"amplitude imag"))
    mode=ModePhase(m["ell"],m["m"],m["omega"]["real"],m["omega"]["imag"],
                   m["rate_evidence"],m["imag_uncertainty"],m["execution"],m["reason"],a)
    expected,reason=_wire_observables(mode,spec)
    canonical=lambda x:json.dumps(x,sort_keys=True,separators=(",",":"),allow_nan=False)
    need(canonical(d["observables"])==canonical(expected) and d["observables_reason"]==reason,
         "derived observable fields disagree with the declared frequency/convention")
    return mode,spec
