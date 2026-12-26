"""Versioned G17 public wire contract. No implicit Cowling aliases."""
from dataclasses import dataclass,asdict
import math,re,json
from compose_cowling._run_io import canonical as canonical_bytes,strict_json,digest_obj

REQUEST_SCHEMA="ns_cowling.full_gr.run.v1"
RESULT_SCHEMA="ns_cowling.full_gr.result.v1"
MAX_BYTES=2*1024*1024
ID=re.compile(r"[A-Za-z0-9_-]{1,64}\Z")
class ContractError(ValueError):pass
def need(ok,msg):
    if not ok:raise ContractError(msg)
def fields(x,required,optional=()):
    need(type(x) is dict and set(required)<=set(x)<=set(required)|set(optional),"unexpected or missing fields")
def number(v,lo=-math.inf,hi=math.inf):
    need(type(v) in (float,int) and abs(v)<=1e300 and math.isfinite(v) and lo<=v<=hi,"finite numeric bound")
    return float(v)
def integer(v,lo,hi):
    need(type(v) is int and lo<=v<=hi,"bounded integer")
    return v
def finite_tree(v,depth=0):
    need(depth<=24,"JSON depth")
    if v is None or type(v) is bool:return
    if type(v) in (int,float):number(v);return
    if type(v) is str:need(len(v)<=MAX_BYTES,"string limit");return
    if type(v) is list:
        need(len(v)<=100000,"array bound")
        for a in v:finite_tree(a,depth+1)
        return
    if type(v) is dict:
        for k,a in v.items():need(type(k) is str,"string key");finite_tree(a,depth+1)
        return
    raise ContractError("not strict JSON")
def load_json(raw):
    need(isinstance(raw,(str,bytes)) and len(raw)<=MAX_BYTES,"input size")
    try:q=strict_json(raw)
    except (ValueError,TypeError,RecursionError) as e:raise ContractError(str(e)) from e
    finite_tree(q);return q
def quantity(real,imag,unit):
    q=dict(real=real,imag=imag,unit=unit);check_quantity(q,unit);return q
def check_quantity(q,unit):
    fields(q,("real","imag","unit"));need(q["unit"]==unit,"unit mismatch")
    for k in ("real","imag"):
        if q[k] is not None:number(q[k])
    return q
def complex_of(q,unit):
    check_quantity(q,unit);need(q["real"] is not None and q["imag"] is not None,"complex value missing")
    return complex(q["real"],q["imag"])
def validate_config(config):
    finite_tree(config);need(len(canonical_bytes(config))<=MAX_BYTES,"input byte cap")
    fields(config,("schema","cases"));need(config["schema"]==REQUEST_SCHEMA,"unsupported schema")
    need(type(config["cases"]) is list and 1<=len(config["cases"])<=16,"case limit")
    ids=[]
    for c in config["cases"]:
        validate_case(c);ids.append(c["case_id"])
    need(len(ids)==len(set(ids)),"duplicate case IDs")
    need(sum(c["accuracy"]["operator_budget"] for c in config["cases"])<=200000,"batch operator cap")
    return config
def validate_case(c):
    fields(c,("case_id","operation","background","perturbation","spectral_domain","accuracy"))
    need(type(c["case_id"]) is str and ID.fullmatch(c["case_id"]),"case ID")
    need(c["operation"] in ("spectrum","response","track"),"operation")
    b,p,s,a=(c[k] for k in ("background","perturbation","spectral_domain","accuracy"))
    need(type(b) is dict,"background object")
    css_fields=("surface_energy","surface_density","transition_h","energy_jumps","sound_speeds","h_max") if b.get("kind")=="css" else ()
    fields(b,("kind",),css_fields+("K_km2","index","rho_c_1e15","central_h","quartic_mev","susceptibility_mev","source_sha256","rtol","max_step_h"))
    need(isinstance(b["kind"],str),"model selector")
    if b["kind"]=="kr_polytrope":
        fields(b,("kind","K_km2","index","rho_c_1e15"),("rtol","max_step_h"))
        number(b["K_km2"],1e-12,1e12);number(b["index"],.1,10.);number(b["rho_c_1e15"],1e-6,100.)
    elif b["kind"]=="analytic":
        fields(b,("kind","central_h","quartic_mev","susceptibility_mev"),("rtol","max_step_h"))
        number(b["central_h"],1e-6,2.);number(b["quartic_mev"],0.,1e4);number(b["susceptibility_mev"],1e-9,1e5)
    elif b["kind"]=="css":
        fields(b,("kind","central_h"),css_fields+("rtol","max_step_h"))
        number(b["central_h"],1e-6,2.)
        if set(css_fields) & set(b):
            need(all(k in b for k in css_fields),"complete CSS EOS parameters required")
            number(b["surface_energy"],1e-12);number(b["surface_density"],1e-12);number(b["h_max"],1e-6,2.)
            for key,n in (("transition_h",2),("energy_jumps",2),("sound_speeds",3)):
                need(type(b[key]) is list and len(b[key])==n,"two-jump CSS parameter count")
                for v in b[key]:number(v,1e-15,1. if key=="sound_speeds" else 1e300)
            need(0<b["transition_h"][0]<b["transition_h"][1]<b["central_h"]<=b["h_max"],"both transitions must be crossed")
    if "rtol" in b:number(b["rtol"],5e-14,1e-4)
    if "max_step_h" in b:number(b["max_step_h"],1e-5,.02)
    fields(p,("sector","ell","m","closure","boundary"),("rotation","coupling","conversion"))
    if "conversion" in p:
        need(b["kind"]=="css" and type(p["conversion"]) is list and len(p["conversion"])==2 and
             all(v in ("slow","rapid") for v in p["conversion"]),"two CSS conversion laws in radial order")
    need(all(type(p[k]) is str and p[k] for k in ("sector","closure","boundary")),"perturbation strings")
    integer(p["ell"],0,20);integer(p["m"],-p["ell"],p["ell"])
    fields(a,("backend","precision_digits","operator_budget","frequency_budget","timeout_seconds","rtol","mesh"),
           ("profile","kernel_sha256","center","surface","method","chart","count_n","match","step","collocation_points","angle"))
    need(a["backend"] in ("python_reference","fortran_native"),"explicit backend")
    integer(a["precision_digits"],16,200);integer(a["operator_budget"],1,200000)
    integer(a["frequency_budget"],1,512);integer(a["mesh"],16,512)
    number(a["timeout_seconds"],.001,7200);number(a["rtol"],1e-12,1e-4)
    if "profile" in a:need(a["profile"] in ("gfortran/O2","gfortran/checked-O0"),"compiler profile")
    if "kernel_sha256" in a:need(type(a["kernel_sha256"]) is str and re.fullmatch("[0-9a-f]{64}",a["kernel_sha256"]),"kernel digest")
    if a["backend"]=="python_reference":need("profile" not in a and "kernel_sha256" not in a,"unused native controls")
    for k,l,h in (("center",1e-5,.02),("surface",1e-7,.005),("match",.2,.8),("step",.001,.1),("angle",0.,2.7)):
        if k in a:number(a[k],l,h)
    if "collocation_points" in a:integer(a["collocation_points"],16,256)
    if "count_n" in a:need(a["count_n"] in (4,8,16,32,64),"dyadic count resolution")
    if "method" in a:need(a["method"] in ("compactified_collocation","complex_contour"),"exterior method")
    if "chart" in a:need(a["chart"] in ("LD","allV"),"polar chart")
    need(type(s) is dict and type(s.get("kind")) is str,"domain")
    kind=s["kind"]
    if kind=="radial_interval":
        fields(s,("kind","lower","upper","unit","n_max"),("n_min",));need(s["unit"]=="rad2/s2","signed omega squared units")
        need(number(s["lower"])<number(s["upper"]),"ordered interval");integer(s["n_max"],0,20)
        integer(s.get("n_min",0),0,s["n_max"])
    elif kind=="interface_radial_bracket":
        fields(s,("kind","lower","upper","unit"))
        need(s["unit"]=="omegaR_over_c_squared" and 0<number(s["lower"])<number(s["upper"]),"positive CSS radial bracket")
    elif kind=="dipole_bracket":
        fields(s, ("kind","lower","upper","unit"))
        need(s["unit"]=="kHz" and 0<number(s["lower"])<number(s["upper"]),
             "positive dipole bracket in kHz")
    elif kind=="complex_disk":
        fields(s,("kind","center","radius","sheet","seeds"));complex_of(s["center"],"Momega")
        number(s["radius"],1e-8,1.);need(type(s["sheet"]) is str,"sheet")
        need(type(s["seeds"]) is list and len(s["seeds"])<=16,"seed cap")
        for q in s["seeds"]:complex_of(q,"Momega")
    elif kind=="response_points":
        fields(s,("kind","frequencies","sheet","source"));need(type(s["sheet"]) is str,"sheet")
        need(type(s["frequencies"]) is list and 1<=len(s["frequencies"])<=16,"frequency points")
        for q in s["frequencies"]:complex_of(q,"Momega")
        fields(s["source"],("kind","jump"));need(type(s["source"]["kind"]) is str,"source kind")
        complex_of(s["source"]["jump"],"1")
    elif kind=="zero_sector":
        fields(s,("kind",))
    elif kind=="branch_samples":
        fields(s,("kind","previous","current"))
        for group in ("previous","current"):
            need(type(s[group]) is list and 1<=len(s[group])<=16,"sample cap")
            for x in s[group]:
                fields(x,("id","omega","error","profile","comparison_space","root_status","multiplicity"),("local_rank_one_indicator",))
                need(type(x["id"]) is str and ID.fullmatch(x["id"]),"sample ID")
                complex_of(x["omega"],"rad/s");number(x["error"],0.)
                if x["multiplicity"] is not None:integer(x["multiplicity"],1,16)
                if "local_rank_one_indicator" in x:need(type(x["local_rank_one_indicator"]) is bool,"rank-one evidence type")
                need(type(x["comparison_space"]) is str and bool(x["comparison_space"]),"profile space")
                need(type(x["profile"]) is list and 1<=len(x["profile"])<=4096,"profile size")
                for q in x["profile"]:complex_of(q,"1")
            need(len({x["id"] for x in s[group]})==len(s[group]),"duplicate root IDs")
    else:raise ContractError("unknown spectral domain kind")
    need((c["operation"]=="response")==(kind=="response_points") and (c["operation"]=="track")==(kind=="branch_samples"),"operation/domain mismatch")
    return c

ROOTS={"LOCAL_ROOT_VALIDATED","COUNT_MATCHED_NUMERICALLY","SIGNED_RADIAL_ROOT_VALIDATED","NEUTRAL_UNRESOLVED","NUMERICALLY_UNRESOLVED"}
RATES={"DAMPING_UNRESOLVED","DAMPING_RESOLVED_EMPIRICAL","GROWTH_RESOLVED_EMPIRICAL","ABSENT_BY_MODEL","NEUTRAL_UNRESOLVED"}
def derived(omega,rate,error):
    r,i=omega["real"],omega["imag"]
    f=None if r is None else r/(2*math.pi)
    tau=None
    if rate in ("DAMPING_RESOLVED_EMPIRICAL","GROWTH_RESOLVED_EMPIRICAL"):
        need(i is not None and error is not None and error>0 and abs(i)>5*error and ((i<0)==(rate=="DAMPING_RESOLVED_EMPIRICAL")),"unresolved rate sign")
        tau=1/abs(i);number(tau,0.)
    if rate=="ABSENT_BY_MODEL":need(i==0 and error==0,"model absence requires exact zero")
    if rate in ("DAMPING_UNRESOLVED","NEUTRAL_UNRESOLVED"):need(error is None or error>=0,"uncertain rate")
    return dict(frequency_hz=f,amplitude_rate_per_s=None if i is None else -i,amplitude_time_s=tau,
                energy_time_s=None if tau is None else tau/2,
                damping_time_s=tau if rate=="DAMPING_RESOLVED_EMPIRICAL" else None,
                growth_time_s=tau if rate=="GROWTH_RESOLVED_EMPIRICAL" else None)
def make_mode(mode_id,sector,ell,m,omega,*,root_status,identity_status="AMBIGUOUS_IDENTITY",
              accuracy_status="NUMERICALLY_UNRESOLVED",rate_status="DAMPING_UNRESOLVED",imag_error=None,
              multiplicity=None,family=None,overtone=None,signed_omega2=None,evidence=None):
    if root_status=="NEUTRAL_UNRESOLVED" and rate_status=="DAMPING_UNRESOLVED":rate_status="NEUTRAL_UNRESOLVED"
    v=dict(mode_id=mode_id,sector=sector,ell=ell,m=m,omega=omega,root_status=root_status,
      identity_status=identity_status,accuracy_status=accuracy_status,rate_status=rate_status,
      imag_error_rad_s=imag_error,multiplicity=multiplicity,family=family,overtone=overtone,
      signed_omega2=signed_omega2,evidence={} if evidence is None else evidence,
      observables=derived(omega,rate_status,imag_error))
    validate_mode(v);return v
def validate_mode(v):
    fields(v,("mode_id","sector","ell","m","omega","root_status","identity_status","accuracy_status","rate_status","imag_error_rad_s",
              "multiplicity","family","overtone","signed_omega2","evidence","observables"))
    need(type(v["mode_id"]) is str and ID.fullmatch(v["mode_id"]),"mode ID")
    need(v["sector"] in ("radial","polar","axial","dipole"),"mode sector")
    integer(v["ell"],0,20);integer(v["m"],-v["ell"],v["ell"])
    check_quantity(v["omega"],"rad/s")
    need(v["root_status"] in ROOTS and v["rate_status"] in RATES,"root/rate status")
    need(v["identity_status"] in ("AMBIGUOUS_IDENTITY","IDENTIFIED_SCOPED","CONTINUOUS_LOCAL_BRANCH"),"identity status")
    need(v["accuracy_status"] in ("NUMERICALLY_UNRESOLVED","RESOLVED_EMPIRICALLY","TARGET_MISSED"),"accuracy status")
    if v["imag_error_rad_s"] is not None:number(v["imag_error_rad_s"],0.)
    if v["multiplicity"] is not None:integer(v["multiplicity"],1,64)
    if v["overtone"] is not None:integer(v["overtone"],0,64)
    need(v["family"] is None or (type(v["family"]) is str and v["identity_status"]!="AMBIGUOUS_IDENTITY"),"unadmitted family")
    if v["signed_omega2"] is not None:
        check_quantity(v["signed_omega2"],"rad2/s2");need(v["sector"]=="radial" and v["signed_omega2"]["real"] is not None and v["signed_omega2"]["imag"] is None,"signed radial coordinate")
    if v["root_status"]=="NEUTRAL_UNRESOLVED":need(v["omega"]["real"] is v["omega"]["imag"] is None and v["signed_omega2"] is not None and v["rate_status"]=="NEUTRAL_UNRESOLVED","neutral uncertainty must not manufacture zero")
    if v["rate_status"]=="ABSENT_BY_MODEL":need(v["sector"] in ("radial","dipole"),"exact model absence not radiative")
    need(v["observables"]==derived(v["omega"],v["rate_status"],v["imag_error_rad_s"]),"derived observables mismatch")
    return v
@dataclass(frozen=True)
class SpectralResult:
    modes:list
    regions:list
    zero_subspaces:list
    continua:list
    response:list
    execution:dict
    provenance:dict
    def as_dict(self):return dict(schema=RESULT_SCHEMA,**asdict(self))
    def __post_init__(self):
        finite_tree(self.as_dict())
        need(all(type(getattr(self,k)) is list for k in ("modes","regions","zero_subspaces","continua","response")),"separate collections")
        for v in self.modes:validate_mode(v)
        need(len({v["mode_id"] for v in self.modes})==len(self.modes),"duplicate modes")
        for v in self.regions:
            fields(v,("id","status","count","recovered","reason"),("domain","evidence"))
            need(v["status"] in ("COUNT_MATCHED_NUMERICALLY","INCOMPLETE_WINDOW","ORDERED_RADIAL_SUBSET","NOT_EVALUATED"),"region status")
            integer(v["recovered"],0,64)
            if v["count"] is not None:integer(v["count"],0,64)
            if v["status"]=="COUNT_MATCHED_NUMERICALLY":need(v["count"]==v["recovered"],"count mismatch")
        need(len({v["id"] for v in self.regions})==len(self.regions),"duplicate region IDs")
        fields(self.execution,("status","reason","backend","evaluations"))
        need(self.execution["status"] in ("COMPLETED","UNSUPPORTED_MODEL","REJECTED_INPUT","BLOCKED_ENV","WORKER_FAILED","NUMERICALLY_UNRESOLVED"),"execution status")
        if self.execution["evaluations"] is None:need(self.execution["status"]=="WORKER_FAILED","unknown evaluation count only for failed worker")
        else:integer(self.execution["evaluations"],0,400000)
        need(self.execution["status"]=="COMPLETED" or not self.modes,"failed execution cannot promote roots")
        need(type(self.provenance) is dict,"provenance")
def make_result(*,modes=None,regions=None,zero_subspaces=None,continua=None,response=None,execution=None,provenance=None):
    return SpectralResult(modes or [],regions or [],zero_subspaces or [],continua or [],response or [],
        execution or dict(status="COMPLETED",reason=None,backend="not_run_fixture",evaluations=0),provenance or {})
def read_result(raw):
    d=load_json(raw);fields(d,("schema","modes","regions","zero_subspaces","continua","response","execution","provenance"))
    need(d.pop("schema")==RESULT_SCHEMA,"result version");return SpectralResult(**d)
