"""N01: explicit physical units and fail-closed semantic contracts.
Not a solver dispatcher; N11 will bind actual runs and publish JSON Schema.
No change to C20 arithmetic, EOS, root or admission gates.
"""
from __future__ import annotations
import math
import re
import sys
from copy import deepcopy
from .stellar_background import C_SI, G_SI, GM_SUN_NOMINAL, M_SUN_KG, MEV_FM3_TO_PA, MEV_FM3_TO_GEOM_KM2, MSUN_GEOM_KM

CONSTANTS_ID = "SI2019_CODATA2022_IAU2015_v1"
# Each factor maps a unit to its dimension group's canonical unit.
UNIT_GROUPS = {
    "energy_density": {"Pa": G_SI/C_SI**4*1e6, "J/m^3": G_SI/C_SI**4*1e6,
                       "MeV/fm^3": MEV_FM3_TO_GEOM_KM2, "geom_km^-2": 1.0},
    "gravitational_mass": {"kg": G_SI/C_SI**2/1000, "M_sun_nominal": MSUN_GEOM_KM, "geom_km": 1.0},
    "radius": {"m": .001, "km": 1.0},
    "frequency": {"Hz": math.tau/(C_SI/1000), "rad/s": 1/(C_SI/1000), "omega_over_c_km^-1": 1.0},
    "baryon_number_density": {"m^-3": 1e-45, "fm^-3": 1.0},
    "dimensionless": {"1": 1.0},
}
UNCERTAINTY_COMPONENTS = ("source_law", "representation", "center_start", "tov_integration",
    "geometry_interpolation", "mode_integration", "root_polishing", "roundoff",
    "surface_model", "cowling_model", "closure_model", "reference")
class ContractError(ValueError):
    def __init__(self, code, detail):
        self.code = code
        super().__init__(f"{code}: {detail}")

def _require(condition, detail, code="INVALID_CONTRACT"):
    if not condition:
        raise ContractError(code, detail)

def _finite(x, name):
    _require(type(x) in (int, float), f"{name}: real scalar required")
    try:
        y = float(x)
    except (OverflowError, ValueError):
        raise ContractError("RANGE_ERROR", f"{name}: outside real64 range") from None
    _require(math.isfinite(y), f"{name}: nonfinite value", "NONFINITE_INPUT")
    _require(y==0 or abs(y)>=sys.float_info.min,f"{name}: subnormal scalar","RANGE_ERROR")
    return y

def _scale(x, factor):
    x = _finite(x, "conversion input")
    # Normal real64 only (and zero), because subnormal rounding need not meet the
    # fixed relative-roundtrip contract. The signed conversion is not EOS admission.
    tiny, huge = sys.float_info.min, sys.float_info.max
    if x != 0:
        _require(abs(x) >= tiny, "subnormal input", "RANGE_ERROR")
        if factor > 1:
            _require(abs(x) <= huge/factor, "conversion overflow", "RANGE_ERROR")
        if factor < 1:
            _require(abs(x) >= tiny/factor, "conversion subnormal or underflow", "RANGE_ERROR")
    y = x*factor
    _require(math.isfinite(y) and (x == 0 or abs(y) >= tiny), "conversion result out of range", "RANGE_ERROR")
    return y

def convert(value, dimension, source_unit, target_unit):
    _require(isinstance(dimension,str) and dimension in UNIT_GROUPS, "unknown dimension")
    group = UNIT_GROUPS[dimension]
    _require(isinstance(source_unit,str) and isinstance(target_unit,str) and source_unit in group and target_unit in group,
             "unit does not belong to dimension")
    return _scale(value, group[source_unit]/group[target_unit])

def _keys(x, keys, name):
    _require(type(x) is dict and set(x)==set(keys), f"{name}: missing or unexpected fields")

def _enum(x, choices, name, code="INVALID_CONTRACT"):
    _require(type(x) is str and x in choices, f"{name}: unsupported value", code)

def _str(x, name):
    _require(type(x) is str and bool(x.strip()), f"{name}: nonempty string required")

def _digest(x, n, name):
    _require(type(x) is str and re.fullmatch("[0-9a-f]{"+str(n)+"}", x) is not None, f"{name}: invalid digest")

def _qty(q, unit, name, *, positive=False, nonnegative=False):
    _keys(q, ("value","unit"), name)
    _require(q["unit"]==unit, f"{name}: expected {unit}")
    y=_finite(q["value"],name)
    if positive: _require(y>0,f"{name}: must be positive")
    if nonnegative: _require(y>=0,f"{name}: must be nonnegative")
    return y

def _surface(s):
    _keys(s,("policy","cutoff","time_normalization"),"surface")
    _enum(s["policy"],("finite_enthalpy_cutoff","finite_pressure_cutoff"),"surface policy","UNSUPPORTED_SCOPE")
    _qty(s["cutoff"],"1" if s["policy"]=="finite_enthalpy_cutoff" else "Pa","surface cutoff",positive=True)
    _require(s["time_normalization"]=="finite_cutoff_schwarzschild_time","time convention","UNSUPPORTED_SCOPE")

def validate_request(r):
    _keys(r,("schema","source_sha256","central","ell","closure","source_jump_count","crossed_jump_count",
             "conversion","surface","frequency_window","controls"),"request")
    _require(r["schema"]=="ns_cowling.production.request.v1","request schema")
    _digest(r["source_sha256"],64,"source_sha256")
    _require(type(r["ell"]) is int and r["ell"]==2,"only ell=2 qualified","UNSUPPORTED_SCOPE")
    _require(r["closure"]=="Gamma1=Gamma_eq","only equilibrium barotrope qualified","UNSUPPORTED_SCOPE")
    for k in ("source_jump_count","crossed_jump_count"):
        _require(type(r[k]) is int and r[k] in (0,1),f"{k}: only zero/one jump qualified","UNSUPPORTED_SCOPE")
    _require(r["crossed_jump_count"]<=r["source_jump_count"],"crossed jump not in source")
    _enum(r["conversion"],("slow","rapid") if r["crossed_jump_count"] else ("not_applicable_no_jump_crossed",),
          "conversion law","UNSUPPORTED_SCOPE")
    central=r["central"]; _keys(central,("kind","quantity"),"central")
    units={"baryon_density":"fm^-3","pressure":"Pa","enthalpy":"1","total_energy_density":"J/m^3"}
    _enum(central["kind"],tuple(units),"central kind")
    cv=_qty(central["quantity"],units[central["kind"]],"central",positive=True)
    _surface(r["surface"])
    cutoff=r["surface"]["cutoff"]
    if central["kind"]=="enthalpy" and r["surface"]["policy"]=="finite_enthalpy_cutoff":
        _require(cv>cutoff["value"],"central h must exceed cutoff")
    if central["kind"]=="pressure" and r["surface"]["policy"]=="finite_pressure_cutoff":
        _require(cv>cutoff["value"],"central P must exceed cutoff")
    f=r["frequency_window"]; _keys(f,("lower","upper","unit"),"frequency_window")
    _require(f["unit"]=="Hz","frequency window must be cyclic Hz")
    lo,hi=(_finite(f[k],k) for k in ("lower","upper"))
    _require(0<lo<hi,"invalid positive frequency window")
    c=r["controls"]; _keys(c,("tov_rtol","tov_atol","mode_rtol","mode_atol","root_xtol_hz",
                               "center_radius_km","tov_max_step_h","mode_max_step_h","geometry_samples","source_samples",
                               "match_h_fraction","source_restart_relative_jump","compiler_profile",
                               "arithmetic_profile","requested_backend"),"controls")
    for k in ("tov_rtol","tov_atol","mode_rtol","mode_atol","root_xtol_hz","center_radius_km","tov_max_step_h","mode_max_step_h","source_restart_relative_jump"):
        _require(_finite(c[k],k)>0,f"{k}: positive required")
    _require(0<_finite(c["match_h_fraction"],"match_h_fraction")<1,"match fraction must lie in (0,1)")
    _str(c["compiler_profile"],"compiler_profile")
    for k in ("geometry_samples","source_samples"):
        _require(type(c[k]) is int and c[k]>=2,f"{k}: integer >=2")
    _enum(c["arithmetic_profile"],("binary64",),"arithmetic profile","UNSUPPORTED_SCOPE")
    _enum(c["requested_backend"],("fortran_native",),"production backend","UNSUPPORTED_SCOPE")
    return deepcopy(r)

def _uncertainty(x,unit):
    _keys(x,UNCERTAINTY_COMPONENTS,"uncertainty")
    for k,v in x.items():
        _keys(v,("status","value","unit","method_or_reason"),k)
        _enum(v["status"],("ESTIMATED","UNKNOWN","NOT_EVALUATED","NOT_APPLICABLE"),k)
        _str(v["method_or_reason"],k)
        _require(v["unit"]==unit,f"{k}: wrong uncertainty unit")
        if v["status"]=="ESTIMATED":
            _require(_finite(v["value"],k)>=0,f"{k}: negative uncertainty")
        else:
            _require(v["value"] is None,f"{k}: unavailable estimate must be null, not zero")

def _observable(x,unit,name,available):
    _keys(x,("value","unit","reason","uncertainty"),name)
    _require(x["unit"]==unit,f"{name}: wrong unit")
    _uncertainty(x["uncertainty"],unit)
    if available:
        _require(_finite(x["value"],name)>0,f"{name}: positive value required")
        _require(x["reason"] is None,f"{name}: successful quantity has no failure reason")
    else:
        _require(x["value"] is None,f"{name}: nonadmitted value must be null")
        _str(x["reason"],name)
        _require(all(v["status"]!="ESTIMATED" for v in x["uncertainty"].values()),f"{name}: no estimate on undefined value")

def validate_result(r, request):
    req=validate_request(request)
    _keys(r,("schema","source_sha256","solver_commit","solver_tree","input_sha256","config_sha256",
             "build_sha256","environment_sha256","cache_identity","execution","ell","closure","conversion",
             "source_jump_count","crossed_jump_count","surface","frequency_window","background","modes",
             "profile_normalization","check_status","receipt_artifact_sha256"),"result")
    _require(r["schema"]=="ns_cowling.production.result.v1","result schema")
    physical_keys=("source_sha256","ell","closure","conversion","source_jump_count","crossed_jump_count","surface","frequency_window")
    validate_request(dict(req,**{k:r[k] for k in physical_keys}))
    for k in physical_keys:
        _require(type(r[k]) is type(req[k]) and r[k]==req[k],f"request/result mismatch: {k}")
    for k in ("solver_commit","solver_tree"): _digest(r[k],40,k)
    for k in ("source_sha256","input_sha256","config_sha256","environment_sha256"): _digest(r[k],64,k)
    e=r["execution"]; _keys(e,("status","exit_code","actual_backend","command","stdout","stderr","reason"),"execution")
    _enum(e["status"],("pending","running","completed","failed"),"execution status")
    terminal=e["status"] in ("completed","failed")
    if terminal:
        _require(type(e["exit_code"]) is int,"terminal exit code required")
        for k in ("command","stdout","stderr"): _require(type(e[k]) is str,f"execution {k} missing")
        _str(e["command"],"command")
        _digest(r["receipt_artifact_sha256"],64,"receipt_artifact_sha256")
    else:
        _require(e["exit_code"] is None and r["receipt_artifact_sha256"] is None,"nonterminal receipt/exit code")
        _require(r["check_status"]=="NOT_EVALUATED","nonterminal check must not be evaluated")
    if e["reason"] is not None: _str(e["reason"],"execution reason")
    if e["status"]=="completed":
        _require(e["exit_code"] in (0,4),"completed execution exit code must be 0 or 4")
        if e["exit_code"]==0: _require(e["reason"] is None,"successful execution cannot carry failure reason")
        _require(e["actual_backend"]=="fortran_native","silent backend substitution","UNSUPPORTED_SCOPE")
        _digest(r["build_sha256"],64,"build_sha256")
        _str(r["cache_identity"],"cache_identity")
    else:
        if e["status"]=="failed":
            _require(e["exit_code"] in (2,3,4),"failed execution exit code")
            _str(e["reason"],"execution failure reason")
        _require(e["actual_backend"] in (None,"fortran_native"),"invalid backend")
        if r["build_sha256"] is not None: _digest(r["build_sha256"],64,"build_sha256")
        if r["cache_identity"] is not None: _str(r["cache_identity"],"cache_identity")
    bg=r["background"]; _keys(bg,("status","mass","radius","compactness_GM_over_Rc2","two_GM_over_Rc2"),"background")
    _enum(bg["status"],("accepted","unresolved","rejected","not_evaluated"),"background status")
    ok=bg["status"]=="accepted"
    _require(not ok or e["status"]=="completed","failed/nonterminal execution cannot admit background")
    _observable(bg["mass"],"M_sun_nominal","mass",ok)
    _observable(bg["radius"],"km","radius",ok)
    if ok:
        C=convert(bg["mass"]["value"],"gravitational_mass","M_sun_nominal","geom_km")/bg["radius"]["value"]
        _require(0<C<.5,"background compactness out of domain")
        for k,v in (("compactness_GM_over_Rc2",C),("two_GM_over_Rc2",2*C)):
            _require(math.isclose(_finite(bg[k],k),v,rel_tol=5e-13,abs_tol=0),"compactness convention mismatch")
    else:
        _require(bg["compactness_GM_over_Rc2"] is None and bg["two_GM_over_Rc2"] is None,"invalid background compactness")
    _keys(r["modes"],("f","p1"),"modes")
    _require(r["profile_normalization"]=="W/max_abs_W;V/max_abs_W[km^-1]","profile normalization convention")
    _enum(r["check_status"],("PASS_SCOPED","FAIL","NOT_EVALUATED"),"check status")
    accepted=[]
    for label,m in r["modes"].items():
        _keys(m,("science_status","root_status","identity_status","frequency","reason"),label)
        _enum(m["science_status"],("accepted","unresolved","rejected","not_applicable","not_evaluated"),label)
        _enum(m["root_status"],("found","not_found_in_window","numerical_failure","not_evaluated","not_applicable"),label)
        _enum(m["identity_status"],("identified","ambiguous","rejected","not_evaluated","not_applicable"),label)
        admit=m["science_status"]=="accepted"
        _observable(m["frequency"],"Hz",label,admit)
        if admit:
            _require(ok and e["status"]=="completed" and m["root_status"]=="found" and m["identity_status"]=="identified",
                     f"{label}: accepted result lacks root or identity evidence")
            _require(r["frequency_window"]["lower"]<=m["frequency"]["value"]<=r["frequency_window"]["upper"],
                     f"{label}: frequency outside finite window")
            _require(m["reason"] is None,"accepted mode must not carry failure reason")
        else:
            _str(m["reason"],label)
            _require(m["identity_status"] not in ("identified","ambiguous","rejected") or m["root_status"]=="found","identity without root")
            if m["science_status"]=="not_evaluated":
                _require(m["root_status"]=="not_evaluated" and m["identity_status"]=="not_evaluated","unevaluated mode has evaluated root or identity")
            if m["root_status"]=="numerical_failure":
                _require(m["science_status"] in ("unresolved","rejected") and m["identity_status"]=="not_evaluated","numerical failure is not a mode identity")
            _require(m["root_status"]!="not_found_in_window" or m["science_status"]=="unresolved","finite-window miss is unresolved")
            _require(e["status"]=="completed" or (m["root_status"]=="not_evaluated" and m["identity_status"]=="not_evaluated"),
                     "failed execution cannot report mode success")
        accepted.append(admit)
    if all(accepted):
        _require(r["modes"]["f"]["frequency"]["value"]<r["modes"]["p1"]["frequency"]["value"],"mode ordering conflict")
    if e["status"]=="completed":
        _require((e["exit_code"]==0)==(ok and all(accepted)),"exit code/science mismatch")
    if r["check_status"]=="FAIL":
        _require(e["status"] in ("completed","failed"),"check FAIL requires terminal execution")
        _require(e["exit_code"]!=0,"failed check cannot report success exit")
    if r["check_status"]=="PASS_SCOPED":
        _require(e["status"]=="completed" and ok and all(accepted),"PASS without completed accepted results")
    return deepcopy(r)
