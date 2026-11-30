"""N12 exact campaign population and timing eligibility, not a physics oracle."""
import importlib.util
from pathlib import Path
import pytest
ROOT=Path(__file__).resolve().parents[3]
def module():
    p=ROOT/"scripts/benchmark_production_solver.py"
    assert p.is_file(),"campaign runner missing"
    spec=importlib.util.spec_from_file_location("n12_bench",p)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    return m

def test_accounting_keeps_every_requested_case():
    m=module()
    rows=[dict(case_id="a",status="accepted",exit_code=0,action="executed"),
          dict(case_id="b",status="unresolved",exit_code=4,action="reused"),
          dict(case_id="c",status="rejected",exit_code=4,action="executed"),
          dict(case_id="d",status="failed",exit_code=3,action="executed")]
    out=m.account(["a","b","c","d"],rows)
    assert out==dict(accepted=1,unresolved=1,rejected=1,failed=1,executed=3,reused=1)
    with pytest.raises(ValueError):m.account(["a","b","c","d"],rows[:-1])
    with pytest.raises(ValueError):m.account(["a","b","c","d"],rows+[rows[0]])

def test_accounting_rejects_inconsistent_and_duplicate_request():
    m=module()
    row=dict(case_id="a",status="accepted",exit_code=4,action="executed")
    with pytest.raises(ValueError,match="status/exit"):m.account(["a"],[row])
    with pytest.raises(ValueError,match="duplicate requested"):m.account(["a","a"],[row,row])

def test_exact_science_rejects_changed_candidate_or_build():
    m=module()
    a={"rows":[dict(case_id="a",science_hash="x",request_hash="q",status="unresolved",exit_code=4,coverage={"candidates":2},source_sha256="s",input_sha256="i",cache_identity="b",build_sha256="z")]}
    import copy
    b=copy.deepcopy(a);assert m.exact(a,b)
    b["rows"][0]["coverage"]["candidates"]=1;assert not m.exact(a,b)
    b=copy.deepcopy(a);b["rows"][0]["build_sha256"]="other";assert not m.exact(a,b)
    b=copy.deepcopy(a);b["rows"][0]["science_hash"]=None;assert not m.exact(a,b)

def test_timing_statistics_require_all_seven():
    m=module()
    assert m.stats([1.,2.,3.,4.,5.,6.,7.])["iqr"]==3.
    for a in ([1.]*6,[1.]*6+[float("nan")],[1.]*6+[0.]):
        with pytest.raises(ValueError):m.stats(a)

def test_actual_campaign_failure_and_interrupted_restart(tmp_path,monkeypatch):
    import os
    m=module()
    from compose_cowling import export_source_identity
    # Local test-specific cache. No touching the system compiler or user data.
    case=next(c for c in m.config_for(m.read(ROOT/"examples/production/benchmark_campaign.json")["cases"],ROOT/"examples/production") if c["case_id"]=="B05")
    cache=Path(os.environ["N12_TEST_CACHE"]) if "N12_TEST_CACHE" in os.environ else tmp_path/"cache"
    receipt=tmp_path/"source_identity.json";m.write(receipt,export_source_identity())
    with monkeypatch.context() as p:
        p.setenv("FC",str(tmp_path/"missing-gfortran"))
        failed=m.campaign([case],tmp_path/"failure",1,cache,receipt)
    assert failed["counts"]["failed"]==1 and not failed["timing_eligible"]
    assert failed["rows"][0]["exit_code"]==3
    assert "compiler" in failed["rows"][0]["reason"].lower()
    failed_dir=tmp_path/"failure/B05/run/cases/B05/g000001"
    old_failure=m.sha(failed_dir/"worker_result.json")
    recovered=m.campaign([case],tmp_path/"failure",1,cache,receipt,resume=True)
    assert recovered["counts"]["accepted"]==1 and recovered["counts"]["executed"]==1 and recovered["counts"]["reused"]==0
    assert m.sha(failed_dir/"worker_result.json")==old_failure
    a=m.campaign([case],tmp_path/"run",1,cache,receipt)
    assert a["counts"]["accepted"]==1
    folder=tmp_path/"run"/case["case_id"]
    first=folder/"run/cases/B05/g000001"
    old=m.sha(first/"worker_result.json")
    # Incomplete writer: remove commit marker from authoritative location.
    (first/"commit.json").rename(first/"test_withheld_marker.json")
    b=m.campaign([case],tmp_path/"run",2,cache,receipt,resume=True)
    assert b["counts"]["executed"]==1 and b["counts"]["reused"]==0
    assert m.sha(first/"worker_result.json")==old
    assert (first/"test_withheld_marker.json").is_file()
    c=m.campaign([case],tmp_path/"run",2,cache,receipt,resume=True)
    assert c["counts"]["executed"]==0 and c["counts"]["reused"]==1
    assert m.exact(a,b) and m.exact(b,c)
    print("N12_NEGATIVE_RESTART",failed["counts"],b["counts"],c["counts"],flush=True)

def test_actual_child_nonzero_not_counted_as_fast_success(tmp_path,monkeypatch):
    import subprocess
    m=module()
    real=subprocess.run
    # The time prefix ends before the original Python executable.
    def fail(argv,**kwargs):
        i=argv.index(m.sys.executable)
        return real([*argv[:i],m.sys.executable,"-c","raise SystemExit(17)"],**kwargs)
    monkeypatch.setattr(m.subprocess,"run",fail)
    c={"case_id":"B05"}
    q=m.run_case(c,tmp_path/"child",tmp_path/"cache",tmp_path/"receipt")
    assert q["status"]=="failed" and q["exit_code"]==3
    assert q["resource"]["process_exit"]==17
    assert (tmp_path/"child/run.stdout").is_file() and (tmp_path/"child/run.stderr").is_file()
    assert "worker process failure" in q["reason"]
