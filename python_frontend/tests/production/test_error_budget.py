"""N09 integrated accuracy contract and independent source checks."""
import ast,copy,json,math,sys
from pathlib import Path
import numpy as np
import pytest
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"validation/reference"))
from independent_source_cowling import Source
from test_native_source_state import load
from compose_eos.native_source_state import NativeSourceEOS
from compose_eos.stellar_background import MEV_FM3_TO_GEOM_KM2

def test_budget_module_exists():
    assert (ROOT/"validation/reference/accuracy_budget.py").is_file()

@pytest.mark.parametrize("model",["M2","M3"])
def test_independent_source_piece_states(model):
    e=Source(model);p,d=load(model);native=NativeSourceEOS(p)
    assert e.digest==d
    h=.5*(e.knots[:-1]+e.knots[1:])
    h=np.unique(np.r_[np.geomspace(3e-9,e.hs*(1-1e-8),12),e.hs*(1+1e-8),h[::max(1,len(h)//120)]])
    s,_=native.evaluate_many(h)
    P,E,n,q=e.state(h)
    for a,b in [(P,s[1]*MEV_FM3_TO_GEOM_KM2),(E,s[2]*MEV_FM3_TO_GEOM_KM2),(n,s[0]),(1/q,s[4])]:
        assert np.max(abs(a/b-1))<2e-10
    for side in ("low","high"):
        P,E,n,q=e.state(e.ht,side);s=native.state_at_enthalpy(e.ht,side)
        assert P==pytest.approx(s["p"]*MEV_FM3_TO_GEOM_KM2,rel=2e-10)
        assert E==pytest.approx(s["epsilon"]*MEV_FM3_TO_GEOM_KM2,rel=2e-10)
        assert n==pytest.approx(s["n"],rel=2e-10)
        assert 1/q==pytest.approx(s["cs2_over_c2"],rel=2e-10)

def test_reference_import_boundary():
    for name in ("independent_source_cowling.py","run_source_reference.py"):
        m=ast.parse((ROOT/"validation/reference"/name).read_text())
        for x in ast.walk(m):
            if isinstance(x,ast.Import):assert all(not a.name.startswith("compose") for a in x.names)
            if isinstance(x,ast.ImportFrom):assert x.level==0 and not x.module.startswith("compose")

from accuracy_budget import design,validate_population,validate_case_matrix,sampled_budget,disposition

def synthetic_rows():
    m=json.loads((ROOT/"specs/production/benchmark_matrix.json").read_text())
    controls=design(m)
    rows=[]
    sources={c:"a"*64 for c in m["cohorts"]["accuracy"]}
    builds={x["arithmetic_profile"]:"b"*64 for x in controls.values()}
    for c in sources:
        for tag,ctl in controls.items():
            q=lambda i:dict(status="evaluated",frequency_hz=1000.+i*1000,upstream_identity=True,reason=None,
                nodes=[i,i],det=1e-8,join=1e-8,surface=0.,interface=0.,derivative={"valid":True},
                local_root_estimate_hz=1e-5,shape_vs_N07=None)
            rows.append(dict(case=c,tag=tag,control=ctl,source_sha256=sources[c],build_sha256=builds[ctl["arithmetic_profile"]],
                             status="evaluated",M_geom_km=2.,R_km=12.,surface_h=1e-4,modes={"f":q(0),"p1":q(1)}))
    return m,rows,sources,builds

@pytest.mark.parametrize("fault",["missing","duplicate","source","build","nan","tolerance","false_success","failed_root"])
def test_budget_invalid_population(fault):
    m,r,s,b=synthetic_rows()
    assert len(validate_population(r,m,s,b))==96
    if fault=="missing":r.pop()
    elif fault=="duplicate":r.append(copy.deepcopy(r[0]))
    elif fault=="source":r[0]["source_sha256"]="c"*64
    elif fault=="build":r[0]["build_sha256"]="d"*64
    elif fault=="nan":r[0]["modes"]["f"]["frequency_hz"]=float("nan")
    elif fault=="tolerance":r[0]["control"]=dict(r[0]["control"],root_xtol_hz=0.)
    elif fault=="false_success":r[0]["modes"]["f"]["upstream_identity"]=False
    elif fault=="failed_root":r[0]["modes"]["f"]["join"]=2e-5
    with pytest.raises(ValueError):validate_population(r,m,s,b)

def test_budget_no_rss_no_silent_missing():
    m,_,_,_=synthetic_rows()
    v={k:1000. for k in design(m)}
    for k in v:
        if k.endswith(":2"):v[k]+=0.02
        if k.endswith(":0"):v[k]-=0.02
    v["combined_refined"]=1000.01
    q=sampled_budget(v)
    assert q["uncertainty"]==pytest.approx(.14)
    assert disposition(q,{"status":"matched","value":1000.,"uncertainty":.001},frequency=True)["status"]=="target_not_met"
    v["combined_refined"]=None
    assert sampled_budget(v)["uncertainty"] is None
    assert disposition(sampled_budget(v),None,frequency=True)["status"]=="unresolved"

def test_budget_negative_matrix():
    ids=["B01","B02"]
    a=[{"id":"B01","status":"target_met","observables":{"f":{"status":"unresolved"}}},
       {"id":"B02","status":"unsupported","observables":{}}]
    with pytest.raises(ValueError):validate_case_matrix(a,ids)
    a[0]["status"]="unresolved";validate_case_matrix(a,ids)
    with pytest.raises(ValueError):validate_case_matrix(a[:1],ids)
    with pytest.raises(ValueError):validate_case_matrix([a[0],a[0]],ids)
