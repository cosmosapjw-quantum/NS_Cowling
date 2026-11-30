"""N13 release logic: false PASS is not a successful release."""
import importlib.util
from pathlib import Path
import pytest
ROOT=Path(__file__).resolve().parents[3]
def mod():
    p=ROOT/"artifacts/production/N13/release_gate.py"
    assert p.is_file(),"release gate absent"
    s=importlib.util.spec_from_file_location("release_gate",p)
    m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
    return m

def rows(m):
    return [dict(id=k,status="PASS_SCOPED",mandatory=True,evidence_verified=True) for k in m.EXPECTED]
@pytest.mark.parametrize("state",["NOT_RUN","FAILED","BLOCKED","BLOCKED_ENV"])
def test_no_false_ready(state):
    m=mod();a=rows(m);a[0]["status"]=state
    assert m.decide(a,{"smooth":True,"rapid":True,"slow":True})=="BLOCKED"

def test_exact_population_and_evidence():
    m=mod();a=rows(m);claims={"smooth":True,"rapid":True,"slow":True}
    assert m.decide(a,claims)=="PRODUCTION_READY_SCOPED"
    assert m.decide(a[:-1],claims)=="BLOCKED"
    assert m.decide(a+[a[0]],claims)=="BLOCKED"
    a[1]["evidence_verified"]=False
    assert m.decide(a,claims)=="BLOCKED"

def test_mandatory_claims_and_historical_scope():
    m=mod();a=rows(m)
    assert m.decide(a,{"smooth":True,"rapid":True,"slow":False})=="BLOCKED"
    assert m.decide(a,{"smooth":True,"rapid":True})=="BLOCKED"
