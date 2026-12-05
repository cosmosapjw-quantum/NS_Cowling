"""G18 finite cohort accounting; not a replacement for the G16 error budget."""
from dataclasses import dataclass,asdict
import math
from .contracts import validate_case,ContractError,finite_tree
from compose_cowling._run_io import digest_obj

class CampaignError(ValueError):pass
def require(ok,msg):
    if not ok:raise CampaignError(msg)

@dataclass(frozen=True)
class CampaignCase:
    id:str
    benchmarks:list
    route:str
    source:dict
    request:dict
    accuracy:dict
    expected_disposition:list
    reserved:int

@dataclass(frozen=True)
class CampaignReport:
    science:dict
    coverage:dict
    cost:dict
    failures:list
    provenance:dict

def validate_matrix(m):
    finite_tree(m)
    require(m["schema"]=="ns_cowling.full_gr.G18.campaign.v1","matrix schema")
    obs=m["obligations"];require([o["id"] for o in obs]==[f"B{i:02d}" for i in range(32)],"all 32 obligations")
    cases=[CampaignCase(**c) for c in m["cases"]];ids=[c.id for c in cases]
    require(len(set(ids))==len(ids),"unique case identity")
    for c in cases:
        require(c.benchmarks and all(b in {x["id"] for x in obs} for b in c.benchmarks),"benchmark IDs")
        require(type(c.reserved) is int and 0<c.reserved<=200000,"budget")
        require(c.route in ("public","diagnostic","resume"),"route")
        if c.route!="diagnostic":
            validate_case(c.request)
            require(c.request["accuracy"]["operator_budget"]<=c.reserved,"public reservation")
        require(bool(c.expected_disposition),"expected disposition")
    planned=m["schedule"]
    require(len({s["id"] for s in planned})==len(planned),"unique schedule")
    require(all(s["workers"] in (1,2) and s["cases"] and len(set(s["cases"]))==len(s["cases"]) and set(s["cases"])<=set(ids) for s in planned),"schedule")
    lookup={c.id:c for c in cases}
    counts=[lookup[x].reserved for s in planned for x in s["cases"]]
    require(len(counts)<=64 and sum(counts)<=200000,"S profile case/evaluation reservation cap")
    require(set(x for s in planned for x in s["cases"])==set(ids),"every case scheduled")
    require(all(set(o["case_ids"])=={c.id for c in cases if o["id"] in c.benchmarks} for o in obs),"obligation mapping")
    return m

def score_frequency(value,ref,model):
    """Finite reference discrepancy, NOT a bound on the candidate's error."""
    if model!=ref["model"]:return dict(status="MODEL_MISMATCH",errors=None)
    errors={};status={}
    for part in ("real","imag"):
        x=value.get(part);r=ref.get(part);t=ref.get(part+"_target");u=ref.get(part+"_ref_error")
        if any(v is None for v in (x,r,t,u)):errors[part]=None;status[part]="UNKNOWN";continue
        require(all(math.isfinite(v) for v in (x,r,t,u)) and t>=0 and u>=0,"finite targets")
        d=abs(x-r);errors[part]=d
        status[part]="TARGET_MISSED" if d>max(t,u) else "LOW_RESOLUTION" if u>t else "MATCHED"
    ss=set(status.values())
    label="TARGET_MISSED" if "TARGET_MISSED" in ss else "REFERENCE_PARTIAL" if "UNKNOWN" in ss else "REFERENCE_LOW_RESOLUTION" if "LOW_RESOLUTION" in ss else "REFERENCE_TARGET_MATCHED"
    return dict(status=label,errors=errors,components=status,target={k:ref[k] for k in ("real_target","imag_target")},scope="finite same-model reference comparison only; integrated candidate accuracy not inferred")

def equivalent(a,b):
    """Preserve count, multiplicity, label and null semantics, match actual values."""
    reasons=[]
    for k in ("status","regions","zero_subspaces","continua","response","target","physics_key","source_sha256","build_sha256"):
        if a.get(k)!=b.get(k):reasons.append(k)
    ma,mb=a.get("modes",[]),b.get("modes",[])
    if len(ma)!=len(mb):reasons.append("mode population")
    else:
        for i,(x,y) in enumerate(zip(ma,mb)):
            for k in ("sector","ell","m","multiplicity","family","overtone","root_status","identity_status","accuracy_status","rate_status"):
                if x.get(k)!=y.get(k):reasons.append(f"mode{i}:{k}")
            for k in ("real","imag"):
                u,v=x["omega"].get(k),y["omega"].get(k)
                t=a.get("target",{}).get(k+"_target")
                if u is None or v is None:
                    if u is not v:reasons.append(f"mode{i}:{k}:null")
                elif not math.isfinite(u) or not math.isfinite(v) or abs(u-v)>min(t if t is not None else math.inf,max(1e-12*max(abs(u),abs(v)),1e-14)):
                    reasons.append(f"mode{i}:{k}")
            if x.get("observables")!=y.get("observables"):reasons.append(f"mode{i}:derived")
            if x.get("evidence")!=y.get("evidence"):reasons.append(f"mode{i}:raw constraint/residual evidence")
    return dict(equal=not reasons,differences=reasons,scope="same source/build/physics/targets; ordered root records, raw evidence, count and labels; null not zero")
def summarize(rows):
    require(len({r["id"] for r in rows})==len(rows),"duplicate attempt")
    known=charged=attempted=matched=0;disp={}
    for r in rows:
        s=r["disposition"];disp[s]=disp.get(s,0)+1
        if s.startswith("NOT_RUN"):continue
        attempted+=1
        n=r["evaluation_count"];reserve=r["reserved"]
        require(type(reserve) is int and reserve>=0,"reservation")
        if n is None:charged+=reserve
        else:
            require(type(n) is int and 0<=n<=reserve,"reported evaluations exceed reservation")
            known+=n;charged+=n
        matched+=s=="REFERENCE_TARGET_MATCHED"
    return dict(planned_attempts=len(rows),attempted=attempted,reference_matched=matched,
        known_evaluations=known,charged_upper_evaluations=charged,
        reference_matched_per_planned=matched/len(rows) if rows else None,dispositions=disp,
        scope="unknown attempted evaluations charged full reservation; NOT_RUN kept in denominator")
