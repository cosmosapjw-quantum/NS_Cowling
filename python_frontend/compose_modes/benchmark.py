"""Typed comparisons: numerical agreement does not confer family identity."""
from dataclasses import dataclass
import hashlib
import json
import math

def digest(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()

def canonical_frequency(value, unit, *, time_sign=-1, mass_km=None):
    """Canonical rad/s, exp(-i omega t). Input unit and convention explicit."""
    z=complex(value)
    if time_sign not in (-1,1) or not all(map(math.isfinite,(z.real,z.imag))):
        raise ValueError("invalid frequency/time convention")
    if time_sign==1:z=z.conjugate()
    if unit=="rad/s":return z
    if unit=="Hz":return 2*math.pi*z
    if unit=="kHz":return 2000*math.pi*z
    if unit=="Momega":
        if mass_km is None or not math.isfinite(mass_km) or mass_km<=0:
            raise ValueError("Momega requires geometric mass")
        return z*299792.458/mass_km
    raise ValueError("unknown frequency unit")

@dataclass(frozen=True)
class BenchmarkCase:
    source_version:str
    input_identity:str
    expected_kind:str
    tolerance:dict
    source_digest:str

@dataclass(frozen=True)
class ReferenceResult:
    method:str
    implementation_digest:str
    source_digest:str
    input_identity:str
    kind:str
    unit:str
    value:tuple
    error:tuple
    status:str="READY"

def compare_benchmark(case,candidate,reference):
    """Require identity and explicit units; compare components independently."""
    for r in (candidate,reference):
        if r.status!="READY":
            return dict(status=r.status)
        if r.input_identity!=case.input_identity:
            return dict(status="BLOCKED_INPUT",reason="input identity mismatch")
        if r.source_digest!=case.source_digest:
            return dict(status="BLOCKED_VALIDATION",reason="source digest mismatch")
        if r.kind!=case.expected_kind or r.kind=="empirical_fit":
            return dict(status="BLOCKED_VALIDATION",reason="incompatible evidence kind")
    if candidate.method==reference.method or candidate.implementation_digest==reference.implementation_digest:
        return dict(status="BLOCKED_VALIDATION",reason="shared implementation")
    if candidate.unit!=reference.unit:
        return dict(status="BLOCKED_INPUT",reason="unit mismatch")
    if not (len(candidate.value)==len(reference.value)==len(candidate.error)==len(reference.error)>0):
        raise ValueError("component shape mismatch")
    if not all(math.isfinite(v) for r in (candidate,reference) for v in (*r.value,*r.error)) or any(v<0 for r in (candidate,reference) for v in r.error):
        raise ValueError("invalid values/errors")
    rel,ab=case.tolerance["relative"],case.tolerance["absolute"]
    delta=[abs(a-b) for a,b in zip(candidate.value,reference.value)]
    limits=[max(ab,rel*abs(b)) for b in reference.value]
    return dict(status="PASS_SCOPED" if all(d<=t and e<=t for d,t,e in zip(delta,limits,reference.error)) else "BLOCKED_VALIDATION",
                errors=delta,limits=limits,reference_refinement=list(reference.error),candidate_error=list(candidate.error))
