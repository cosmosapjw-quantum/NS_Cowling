"""Generate the structural wire schemas; semantic validation remains N01/N11."""
import json
from pathlib import Path
from compose_eos.production_contract import UNCERTAINTY_COMPONENTS
ROOT=Path(__file__).resolve().parents[3]
def obj(p,**kw):return dict(type="object",properties=p,required=list(p),additionalProperties=False,**kw)
def enum(*v):return {"enum":list(v)}
def ref(x):return {"$ref":"#/$defs/"+x}
def arr(x,lo=0,hi=None):
    a={"type":"array","items":x,"minItems":lo}
    if hi is not None:a["maxItems"]=hi
    return a
def const(x):return {"const":x}
def nullable(x):return {"anyOf":[x,{"type":"null"}]}
def cond(field,value,then):return {"if":{"properties":{field:const(value)},"required":[field]},"then":then}
string={"type":"string","minLength":1};txt={"type":"string"};number={"type":"number"};pos={"type":"number","exclusiveMinimum":0};nn={"type":"number","minimum":0};integer={"type":"integer"};count={"type":"integer","minimum":0}
sha={"type":"string","pattern":"^[0-9a-f]{64}$"};gitsha={"type":"string","pattern":"^[0-9a-f]{40}$"}
caseid={"type":"string","pattern":"^[A-Za-z0-9_-]{1,64}$"}
units={"baryon_density":"fm^-3","pressure":"Pa","enthalpy":"1","total_energy_density":"J/m^3"}
def qty(u):return obj({"value":pos,"unit":const(u)})
central=obj({"kind":enum(*units),"quantity":obj({"value":pos,"unit":enum(*units.values())})},
    allOf=[cond("kind",k,{"properties":{"quantity":qty(u)}}) for k,u in units.items()])
surface=obj({"policy":enum("finite_enthalpy_cutoff","finite_pressure_cutoff"),"cutoff":obj({"value":pos,"unit":enum("1","Pa")}),"time_normalization":const("finite_cutoff_schwarzschild_time")},
    allOf=[cond("policy","finite_enthalpy_cutoff",{"properties":{"cutoff":qty("1")}}),cond("policy","finite_pressure_cutoff",{"properties":{"cutoff":qty("Pa")}})])
window=obj({"lower":pos,"upper":pos,"unit":const("Hz")})
controls=obj({**{k:pos for k in ("tov_rtol","tov_atol","mode_rtol","mode_atol","root_xtol_hz","center_radius_km","tov_max_step_h","mode_max_step_h","source_restart_relative_jump")},
    "geometry_samples":{"type":"integer","minimum":129,"maximum":1000000},"source_samples":{"type":"integer","minimum":129,"maximum":1000000},
    "match_h_fraction":{"type":"number","exclusiveMinimum":0,"exclusiveMaximum":1},
    "compiler_profile":enum("gfortran/O2","gfortran/checked-O0"),"arithmetic_profile":const("binary64"),"requested_backend":const("fortran_native")})
physical={"source_sha256":sha,"ell":const(2),"closure":const("Gamma1=Gamma_eq"),"source_jump_count":enum(0,1),"crossed_jump_count":enum(0,1),
          "conversion":enum("slow","rapid","not_applicable_no_jump_crossed"),"surface":surface,"frequency_window":window}
request=obj({"schema":const("ns_cowling.production.request.v1"),"central":central,"controls":controls,**physical},
 allOf=[cond("source_jump_count",0,{"properties":{"crossed_jump_count":const(0)}}),
        cond("crossed_jump_count",0,{"properties":{"conversion":const("not_applicable_no_jump_crossed")}}),
        cond("crossed_jump_count",1,{"properties":{"conversion":enum("slow","rapid")}})])
locator=obj({"kind":enum("representation","analytic_fixture"),"path":string,"members":arr(string,0,2),"fixture_id":nullable(enum("B03_cut","B04_cut","B05","B06"))},
 allOf=[cond("kind","representation",{"properties":{"fixture_id":{"type":"null"}}}),cond("kind","analytic_fixture",{"properties":{"fixture_id":enum("B03_cut","B04_cut","B05","B06"),"members":{"maxItems":0}}})])
case=obj({"case_id":caseid,"source":locator,"request":ref("request")})
run=obj({"schema":const("ns_cowling.production.run.v1"),"cases":arr(ref("case"),1,128)})
meta={"$schema":"https://json-schema.org/draft/2020-12/schema"}
def write(p,x):p.write_text(json.dumps(x,indent=2)+"\n")
write(ROOT/"schemas/cowling_request.v1.schema.json",dict(meta,title="NS Cowling versioned run request",description="Structural contract. Semantic validation checks finite ordered quantities, actual topology/source identity, supported controls and unique case IDs.",**run,**{"$defs":{"request":request,"case":case}}))
def uncertainty(unit):
    u=obj({"status":enum("ESTIMATED","UNKNOWN","NOT_EVALUATED","NOT_APPLICABLE"),"value":nullable(nn),"unit":const(unit),"method_or_reason":string},
      allOf=[cond("status","ESTIMATED",{"properties":{"value":nn}}),{"if":{"properties":{"status":enum("UNKNOWN","NOT_EVALUATED","NOT_APPLICABLE")}},"then":{"properties":{"value":{"type":"null"}}}}])
    return obj({k:u for k in UNCERTAINTY_COMPONENTS})
def obs(unit):
    return obj({"value":nullable(pos),"unit":const(unit),"reason":nullable(string),"uncertainty":uncertainty(unit)},
       oneOf=[{"properties":{"value":pos,"reason":{"type":"null"}}},{"properties":{"value":{"type":"null"},"reason":string}}])
bg=obj({"status":enum("accepted","unresolved","rejected","not_evaluated"),"mass":obs("M_sun_nominal"),"radius":obs("km"),"compactness_GM_over_Rc2":nullable(pos),"two_GM_over_Rc2":nullable(pos)},
       allOf=[cond("status","accepted",{"properties":{"mass":{"properties":{"value":pos}},"radius":{"properties":{"value":pos}},"compactness_GM_over_Rc2":{"type":"number","exclusiveMinimum":0,"exclusiveMaximum":.5},"two_GM_over_Rc2":{"type":"number","exclusiveMinimum":0,"exclusiveMaximum":1}}}),
       {"if":{"properties":{"status":enum("unresolved","rejected","not_evaluated")}},"then":{"properties":{"mass":{"properties":{"value":{"type":"null"}}},"radius":{"properties":{"value":{"type":"null"}}},"compactness_GM_over_Rc2":{"type":"null"},"two_GM_over_Rc2":{"type":"null"}}}}])
mode=obj({"science_status":enum("accepted","unresolved","rejected","not_applicable","not_evaluated"),"root_status":enum("found","not_found_in_window","numerical_failure","not_evaluated","not_applicable"),"identity_status":enum("identified","ambiguous","rejected","not_evaluated","not_applicable"),"frequency":obs("Hz"),"reason":nullable(string)},
       allOf=[cond("science_status","accepted",{"properties":{"root_status":const("found"),"identity_status":const("identified"),"frequency":{"properties":{"value":pos}},"reason":{"type":"null"}}}),
       {"if":{"properties":{"science_status":enum("unresolved","rejected","not_applicable","not_evaluated")}},"then":{"properties":{"frequency":{"properties":{"value":{"type":"null"}}},"reason":string}}}])
execution=obj({"status":enum("completed","failed"),"exit_code":enum(0,2,3,4),"actual_backend":nullable(const("fortran_native")),
  "command":string,"stdout":txt,"stderr":txt,"reason":nullable(string)},
  allOf=[cond("status","completed",{"properties":{"exit_code":enum(0,4),"actual_backend":const("fortran_native")}}),
         cond("status","failed",{"properties":{"exit_code":enum(2,3,4),"reason":string}})])
result=obj({"schema":const("ns_cowling.production.result.v1"),**physical,
    "solver_commit":gitsha,"solver_tree":gitsha,"input_sha256":sha,"config_sha256":sha,"build_sha256":nullable(sha),"environment_sha256":sha,
    "cache_identity":nullable(sha),"execution":execution,"background":bg,"modes":obj({"f":mode,"p1":mode}),
    "profile_normalization":const("W/max_abs_W;V/max_abs_W[km^-1]"),"check_status":enum("PASS_SCOPED","FAIL","NOT_EVALUATED"),"receipt_artifact_sha256":sha})
row=obj({"case_id":caseid,"action":enum("executed","reused"),"attempt":string,"exit_code":enum(0,2,3,4),"result":nullable(ref("result")),
         "reason":nullable(string),"stale":{"type":"boolean"},"interrupted":{"type":"boolean"}},
         allOf=[cond("exit_code",0,{"properties":{"result":ref("result"),"reason":{"type":"null"}}})])
batch=obj({"schema":const("ns_cowling.production.batch_result.v1"),"generation":{"type":"string","pattern":"^g[0-9]{6}$"},
           "exit_code":enum(0,2,3,4),"counts":obj({k:count for k in ("executed","reused","stale","interrupted","accepted","unresolved","failed")}),
           "case_results":arr(ref("row"),0,128),"config_error":nullable(string)})
write(ROOT/"schemas/cowling_result.v1.schema.json",dict(meta,title="NS Cowling terminal result and batch summary",description="Structural only; accepted values require N01 semantic validation and N11 actual receipt/evidence identity. Duplicate keys and nonfinite JSON are rejected by strict parser.",
  **{"oneOf":[ref("result"),ref("batch")],"$defs":{"result":result,"batch":batch,"row":row}}))
