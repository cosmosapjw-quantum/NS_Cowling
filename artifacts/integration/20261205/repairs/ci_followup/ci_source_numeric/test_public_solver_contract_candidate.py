"""N11 public API/CLI integration and semantic validation."""
from pathlib import Path
import pytest
import compose_cowling
ROOT=Path('/home/cosmosapjw/ns_cowling_wt/integration_main_20261205')

def test_versioned_public_entrypoint():
    assert callable(getattr(compose_cowling,"run_request",None)), "versioned native run API missing"


import copy,csv,json,os,subprocess,sys,math
import jsonschema
from compose_cowling import run_request
from compose_cowling.run_contract import validate_case,_science_check,_result
from compose_cowling._run_io import read_json,write_json,digest,strict_json
from compose_cowling._run_worker import plain,prepare_eos
from compose_eos.production_contract import validate_result,ContractError
from compose_eos.mode_identity import select_identity
EX=ROOT/"examples/production"
REQUEST_SCHEMA=read_json(ROOT/"schemas/cowling_request.v1.schema.json")
RESULT_SCHEMA=read_json(ROOT/"schemas/cowling_result.v1.schema.json")
def conf(name):
    return read_json(EX/(name+"_request.json"))
def absolute(d):
    d=copy.deepcopy(d)
    for c in d["cases"]:c["source"]["path"]=str((EX/c["source"]["path"]).resolve())
    return d
def cli(*args,env=None):
    r=subprocess.run([sys.executable,"-m","compose_cowling.cli",*map(str,args)],cwd=ROOT,
        env=dict(os.environ,**(env or {})),capture_output=True,text=True,timeout=240)
    return r.returncode,json.loads(r.stdout),r.stderr
def physical(r):
    return {k:r[k] for k in ("source_sha256","ell","closure","conversion","source_jump_count","crossed_jump_count","surface","frequency_window","background","modes","profile_normalization","check_status")}
def check_batch(d):
    jsonschema.Draft202012Validator(RESULT_SCHEMA).validate(d)
    assert d["exit_code"] in (0,2,3,4)
    assert sum(d["counts"][k] for k in ("executed","reused"))==len(d["case_results"])
def evidence(name,d):
    p=os.environ.get("N11_EVIDENCE")
    if p:write_json(Path(p)/(name+".json"),d)

@pytest.mark.parametrize("name",["smooth","sharp","slow"])
def test_actual_api_cli_parity(name,tmp_path):
    d=conf(name);jsonschema.Draft202012Validator(REQUEST_SCHEMA).validate(d)
    a=run_request(d,output_dir=tmp_path/"api",base_dir=EX)
    code,b,stderr=cli("run","--config",EX/(name+"_request.json"),"--output-dir",tmp_path/"cli")
    check_batch(a);check_batch(b)
    assert code==a["exit_code"]==b["exit_code"]==0,(a,b,stderr)
    x=a["case_results"][0];y=b["case_results"][0]
    assert physical(x["result"])==physical(y["result"])
    assert x["result"]["build_sha256"]==y["result"]["build_sha256"]
    assert x["result"]["config_sha256"]==y["result"]["config_sha256"]
    for root,q in ((tmp_path/"api",x),(tmp_path/"cli",y)):
        p=root/q["attempt"];w=read_json(p/"worker_result.json")
        assert w["evidence"]["actual_controls"]["source_evaluation"]=="fortran_state"
        assert w["evidence"]["loaded_sha256"]==q["result"]["build_sha256"]
        assert all(m["science_status"]=="accepted" for m in w["modes"].values())
        _science_check(w,d["cases"][0],read_json(p/"build_selection.json"))
        assert read_json(p/"commit.json")["files"]["result.json"]==digest(p/"result.json")
    evidence("parity_"+name,dict(api=a,cli=b,api_dir=str(tmp_path/"api"),cli_dir=str(tmp_path/"cli"),science_exact=True))
    print("N11_PARITY",name,[(l,m["frequency"]["value"]) for l,m in x["result"]["modes"].items()],flush=True)

def test_analytic_fixture_native_adapter(tmp_path):
    d=conf("analytic");a=run_request(d,output_dir=tmp_path/"analytic",base_dir=EX)
    check_batch(a);assert a["exit_code"]==0,a
    w=read_json(tmp_path/"analytic"/a["case_results"][0]["attempt"]/"worker_result.json")
    assert w["evidence"]["actual_controls"]["source_evaluation"]=="analytic_fixture_algebraic"
    assert w["evidence"]["backend"]=="fortran_native"
    evidence("analytic",dict(summary=a,run_dir=str(tmp_path/"analytic")))

def test_real_partial_success_no_promoted_B13(tmp_path):
    d=conf("mixed");code,a,_=cli("run","--config",EX/"mixed_request.json","--output-dir",tmp_path/"mixed")
    check_batch(a);assert code==a["exit_code"]==4 and a["counts"]["accepted"]==2
    z=next(q for q in a["case_results"] if q["case_id"]=="B13")
    assert z["result"]["modes"]["f"]["science_status"]=="accepted"
    assert z["result"]["modes"]["p1"]["frequency"]["value"] is None
    assert z["result"]["modes"]["p1"]["reason"]=="NO_IDENTIFIED_PREDECESSOR"
    w=read_json(tmp_path/"mixed"/z["attempt"]/"worker_result.json")
    # N06 root_contract R10 records this candidate crossing local admission
    # under control variation; N07 forbids promoting it to an identified p1.
    # Preserve the attempted root and its actual disposition, including rejection.
    diagnostics = w["evidence"]["candidates"]
    q = next(q for q in diagnostics if q["bracket_hz"][0] < 2314 < q["bracket_hz"][1])
    root = q["root_evidence"]
    assert root["mode_identity"] == "NOT_EVALUATED_N07"
    assert q["numerical_status"] == root["status"]
    assert root["trial_frequency_hz"] is not None and abs(root["trial_frequency_hz"]-2314)<1
    if q["numerical_status"] == "LOCAL_ROOT_DIAGNOSTIC_ADMITTED":
        assert q["frequency_hz"] == root["frequency_hz"] == root["trial_frequency_hz"]
    else:
        assert q["numerical_status"] == "NUMERICALLY_UNRESOLVED"
        assert q["frequency_hz"] is root["frequency_hz"] is None
        assert root["reason"]
    evidence("mixed",dict(summary=a,run_dir=str(tmp_path/"mixed")))

def test_finite_window_miss(tmp_path):
    d=absolute(conf("smooth"));d["cases"][0]["request"]["frequency_window"]=dict(lower=100.,upper=110.,unit="Hz")
    p=tmp_path/"config.json";write_json(p,d);code,a,_=cli("run","--config",p,"--output-dir",tmp_path/"run")
    check_batch(a);assert code==4
    x=a["case_results"][0]["result"]
    assert x["background"]["status"]=="accepted"
    for m in x["modes"].values():
        assert m["root_status"]=="not_found_in_window" and m["frequency"]["value"] is None
    evidence("no_root",dict(summary=a,run_dir=str(tmp_path/"run")))

@pytest.mark.parametrize("fault",["unit","closure","request_version","batch_version","duplicate_key","nan","inf","exponent","source_digest","duplicate_case"])
def test_invalid_request_exit2(fault,tmp_path):
    d=absolute(conf("smooth"));r=d["cases"][0]["request"]
    if fault=="unit":r["central"]["quantity"]["unit"]="kg"
    elif fault=="closure":r["closure"]="frozen"
    elif fault=="request_version":r["schema"]="v99"
    elif fault=="batch_version":d["schema"]="v99"
    elif fault=="source_digest":r["source_sha256"]="0"*64
    elif fault=="duplicate_case":d["cases"].append(copy.deepcopy(d["cases"][0]))
    raw=json.dumps(d)
    if fault=="duplicate_key":raw=raw.replace('"cases":','"schema":"duplicate","cases":',1)
    elif fault in ("nan","inf","exponent"):raw=raw.replace(str(r["controls"]["tov_rtol"]),{"nan":"NaN","inf":"Infinity","exponent":"1e999"}[fault],1)
    p=tmp_path/"config.json";p.write_text(raw)
    code,a,_=cli("run","--config",p,"--output-dir",tmp_path/"run")
    check_batch(a);assert code==a["exit_code"]==2,a
    assert not a["counts"]["accepted"]
    assert (tmp_path/"run/generations/g000001/config.original.json").read_text()==raw
    evidence("invalid_"+fault,dict(summary=a,run_dir=str(tmp_path/"run")))

def test_actual_missing_compiler_exit3(tmp_path):
    p=tmp_path/"config.json";write_json(p,absolute(conf("smooth")))
    code,a,_=cli("run","--config",p,"--output-dir",tmp_path/"run",env={"FC":str(tmp_path/"nonexistent-gfortran")})
    check_batch(a);assert code==3,a
    q=a["case_results"][0];assert q["result"]["execution"]["status"]=="failed"
    assert q["result"]["build_sha256"] is None and q["result"]["background"]["mass"]["value"] is None
    assert "compiler failure" in q["reason"]
    assert (tmp_path/"run"/q["attempt"]/"build.stderr.txt").stat().st_size>0
    evidence("environment_failure",dict(summary=a,run_dir=str(tmp_path/"run")))

def test_actual_source_rejection(tmp_path):
    d=absolute(conf("sharp"));d["cases"][0]["request"]["central"]["quantity"]["value"]=100.
    a=run_request(d,output_dir=tmp_path/"run");check_batch(a)
    assert a["exit_code"]==4,a
    r=a["case_results"][0]["result"];assert r["background"]["status"]=="rejected" and all(x["frequency"]["value"] is None for x in r["modes"].values())
    evidence("source_rejection",dict(summary=a,run_dir=str(tmp_path/"run")))

def test_ambiguous_and_nonfinite_not_serialized_as_accepted():
    sig=dict(W_total=0,V_total=0,W_by_phase=[0],V_by_phase=[0],phase_order=["smooth"])
    cs=[dict(candidate_id=str(i),frequency_hz=f,numerical_status="LOCAL_ROOT_DIAGNOSTIC_ADMITTED",signature=sig) for i,f in enumerate((1800.,1801.))]
    q=select_identity(dict(candidate_id="seed",frequency_hz=1800.),cs,0,anchor=True)
    assert q["status"]=="identity_unresolved",q
    assert q["candidate_id"] is None and q["frequency_hz"] is None
    for v in (float("nan"),float("inf")):
        with pytest.raises(ValueError):plain({"frequency_hz":v})
    # N01 valid request + synthetic worker ambiguity tests serialization only.
    c=conf("smooth")["cases"][0];src=dict(solver_commit="1"*40,solver_tree="2"*40)
    ident={k:"3"*64 for k in ("input_sha256","config_sha256","environment_sha256")}
    b=dict(key="4"*64,sha256="5"*64)
    e=dict(status="completed",exit_code=4,actual_backend="fortran_native",command="synthetic serialization test",stdout="",stderr="",reason="ambiguous")
    modes={l:dict(science_status="unresolved",root_status="found",identity_status="ambiguous",frequency_hz=None,reason=q["reason"]) for l in ("f","p1")}
    w=dict(kind="science",background=dict(status="accepted",mass=1.4,radius=12.),modes=modes)
    r=_result(c,ident,src,b,w,e,"6"*64)
    jsonschema.Draft202012Validator(RESULT_SCHEMA).validate(r)
    assert r["modes"]["f"]["frequency"]["value"] is None
    tampered=copy.deepcopy(r);tampered["modes"]["f"]["science_status"]="accepted";tampered["modes"]["f"]["frequency"]["value"]=1800.
    with pytest.raises(ContractError):validate_result(tampered,c["request"])
    bad=copy.deepcopy(w);bad["modes"]["f"]["science_status"]="accepted";bad["modes"]["f"]["frequency_hz"]=1800.
    with pytest.raises((ContractError,KeyError)):_science_check(bad,c,b)

def test_source_central_alternatives_native():
    from compose_eos.native_source_state import NativeSourceEOS
    from compose_eos.stellar_background import MEV_FM3_TO_PA
    d=absolute(conf("smooth"));c=d["cases"][0];p=Path(c["source"]["path"])
    e,nc,_=prepare_eos(c,p);hc=e.enthalpy_at_density(nc);state=e.state_at_enthalpy(hc)
    for kind,value,unit in (("enthalpy",hc,"1"),("pressure",state["p"]*MEV_FM3_TO_PA,"Pa"),("total_energy_density",state["epsilon"]*MEV_FM3_TO_PA,"J/m^3")):
        z=copy.deepcopy(c);z["request"]["central"]=dict(kind=kind,quantity=dict(value=value,unit=unit))
        _,actual,_=prepare_eos(z,p);assert actual==pytest.approx(nc,rel=2e-10)

def test_legacy_verify_existing_no_new_integration(tmp_path):
    # Synthetic 234-row *metadata* control only: original release layout is
    # not staged here. Legacy verifier must never call a native solver.
    p=tmp_path/"release/data";p.mkdir(parents=True)
    fields=["name","core","mode_status","projected_native_cell_audit","f_inner_W_nodes","f_inner_V_nodes","p1_inner_W_nodes","p1_inner_V_nodes","f_hz","p1_hz"]
    with (p/"spectrum_summary_234.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for core in ("BBB_BHF2","RG_SLY4","GM_GM1"):
            for j in range(78):w.writerow(dict(zip(fields,[core+str(j),core,"VALID","PASS",0,0,1,1,1.,2.])))
    code,d,_=cli("verify-existing","--release",p.parent,env={"FC":str(tmp_path/"absent")})
    assert code==0 and d["recomputed_modes"]==0 and d["rows"]==234
    for name in ("prepare","build-adapters","audit-direct","verify-existing","run","resume"):
        r=subprocess.run([sys.executable,"-m","compose_cowling.cli",name,"--help"],capture_output=True,text=True,check=True)
        assert "usage:" in r.stdout
