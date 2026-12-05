"""G00: original plan structure, baseline identity and non-promotion only."""
from pathlib import Path
import importlib.util
import pytest
ROOT=Path(__file__).resolve().parents[3]

def module():
    p=ROOT/"scripts/validate_full_gr_epoch.py"
    assert p.is_file(),"G00 repository-aware plan/epoch validator missing"
    spec=importlib.util.spec_from_file_location("full_gr_epoch",p)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    return m

def test_actual_locked_plan_and_baseline():
    m=module()
    p=m.verify_plan(ROOT)
    # G00 binds the historical solver revision. Main also contains later EOS
    # integration changes, whose current bytes have a separate runtime receipt.
    b=m.verify_baseline(ROOT,live=False)
    assert b["live_source_checked"] is False
    for path,expected in b["prior_receipt_sha256"].items():
        assert m.sha(ROOT/path)==expected, "historical receipt changed: "+path
    assert p["nodes"]==32 and p["edges"]==95 and p["acceptance"]==128
    assert p["scientific_solver_execution"]=="NOT_RUN"
    assert b["planned_source_files_verified"]==10 and b["runtime_files_verified"]==98
    assert b["previous_epoch"]["historical_compatibility"]=="FAILED_STRICT_MIGRATION"
    assert b["previous_epoch"]["redistribution"]=="BLOCKED_LICENSE_CLEARANCE"

def test_strict_live_baseline_still_rejects_runtime_mutation(monkeypatch):
    import json
    m=module()
    locked=json.loads(m.blob(ROOT,m.PARENT,"artifacts/production/N13/source_identity.json"))["files"]
    actual_sha=m.sha
    def frozen_runtime_sha(path):
        relative=Path(path).resolve().relative_to(ROOT).as_posix()
        return locked[relative] if relative in locked else actual_sha(path)
    # Simulate an unchanged historical checkout only for this unit control.
    # Historical Git-object reads and the actual receipt bytes remain real.
    monkeypatch.setattr(m,"sha",frozen_runtime_sha)
    assert m.verify_baseline(ROOT,live=True)["live_source_checked"] is True
    changed="python_frontend/compose_eos/api.py"
    def mutated_runtime_sha(path):
        relative=Path(path).resolve().relative_to(ROOT).as_posix()
        return "0"*64 if relative==changed else frozen_runtime_sha(path)
    monkeypatch.setattr(m,"sha",mutated_runtime_sha)
    with pytest.raises(ValueError,match="live runtime differs: "+changed):
        m.verify_baseline(ROOT,live=True)


def test_execution_overlay_is_separate_from_proposal():
    m=module();d=m.read(ROOT/"specs/full_gr/dag_lock.json")
    # Historical G00 receipt, not the live overlay after a successor runs.
    # Original G00 predicate and expected states are unchanged.
    s=m.verify_g00_overlay(d,m.read(ROOT/"artifacts/full_gr/G00/final_validation.json")["overlay"])
    assert s["scientific_solver_execution"]=="NOT_RUN" and s["scientific_acceptance_pass_count"]==0
    assert s["release"]=="NOT_CERTIFIED"
    assert m.initial_overlay(d,False)["next_node"]=="G00"
    assert m.initial_overlay(d,True)["next_node"]=="G01"
    for initial in (False,True):
        x=m.initial_overlay(d,initial);m.verify_g00_overlay(d,x)
        x["nodes"]["G02"]="READY"
        with pytest.raises(ValueError,match="dependency readiness"):m.verify_g00_overlay(d,x)
    x=m.initial_overlay(d,True);x["scientific_acceptance_pass_count"]=59
    with pytest.raises(ValueError,match="status"):m.verify_g00_overlay(d,x)
    x=m.initial_overlay(d,True);x["release"]="PRODUCTION_READY_SCOPED"
    with pytest.raises(ValueError,match="claim"):m.verify_g00_overlay(d,x)

@pytest.mark.parametrize("fault,reason",[
    ("missing_dependency","invalid dependency"),("duplicate_dependency","duplicate dependency"),
    ("cycle","cycle detected"),("duplicate_ac",None),("missing_R",None),("missing_C",None),
    ("auto_node",None),("added_node","fixed node IDs"),("false_execution","fabricated execution status"),
    ("false_capability",None),("bad_benchmark_owner",None),("nonfinite","non-finite number"),
])
def test_original_structure_rejects_real_mutations(fault,reason,tmp_path):
    import json,copy
    m=module();m.stage_plan(ROOT,tmp_path)
    assert m.validate_original(tmp_path)["status"]=="PASS_PLAN_STRUCTURE"
    p=tmp_path/"dag_lock.json";d=m.read(p)
    if fault=="missing_dependency":d["nodes"][1]["depends_on"]=["G99"]
    elif fault=="duplicate_dependency":d["nodes"][1]["depends_on"].append("G00")
    elif fault=="cycle":d["nodes"][0]["depends_on"]=["G01"]
    elif fault=="duplicate_ac":d["nodes"][0]["acceptance"][1]["id"]="AC-G00-01"
    elif fault=="missing_R":d["nodes"][0]["R"].pop()
    elif fault=="missing_C":d["nodes"][0]["C"].pop()
    elif fault=="auto_node":d["automatic_node_creation"]=True
    elif fault=="added_node":d["nodes"].append(copy.deepcopy(d["nodes"][0]))
    elif fault=="false_execution":d["nodes"][0]["execution_status"]="PASS_SCOPED"
    elif fault=="false_capability":
        p=tmp_path/"mode_support_matrix.json";d=m.read(p);d["combinations"][0]["current_status"]="SUPPORTED"
    elif fault=="bad_benchmark_owner":
        p=tmp_path/"benchmark_matrix.json";d=m.read(p);d["cases"][0]["owners"]=["G99"]
    elif fault=="nonfinite":d["resource_profiles"]["L"]["memory_gib"]=1e999
    raw=json.dumps(d,ensure_ascii=False)
    if fault=="nonfinite":raw=raw.replace("Infinity","1e999")
    p.write_text(raw)
    with pytest.raises(AssertionError,match=reason):m.validate_original(tmp_path)

@pytest.mark.parametrize("fault",["ell0","ell3","closure","two_jumps","vacuum_surface","zero_cutoff","signed_frequency","full_gr_backend","new_schema"])
def test_old_public_contract_cannot_claim_new_gr_capability(fault):
    from compose_eos.production_contract import validate_request,ContractError
    m=module();q=m.read(ROOT/"examples/production/sharp_request.json")["cases"][0]["request"]
    assert validate_request(q)==q
    if fault=="ell0":q["ell"]=0
    elif fault=="ell3":q["ell"]=3
    elif fault=="closure":q["closure"]="frozen_composition"
    elif fault=="two_jumps":q["source_jump_count"]=q["crossed_jump_count"]=2
    elif fault=="vacuum_surface":q["surface"]["policy"]="vacuum"
    elif fault=="zero_cutoff":q["surface"]["cutoff"]["value"]=0
    elif fault=="signed_frequency":q["frequency_window"]["lower"]=-1.
    elif fault=="full_gr_backend":q["controls"]["requested_backend"]="full_gr"
    elif fault=="new_schema":q["schema"]="ns_cowling.full_gr.request.v1"
    with pytest.raises(ContractError):validate_request(q)

def test_historical_mode_identity_and_cutoff_do_not_promote():
    from compose_eos.mode_identity import select_identity
    from compose_eos.stellar_cowling_tov_native import _surface_definition
    with pytest.raises(ValueError,match="only f/p1"):select_identity({"frequency_hz":1000.},[],2)
    class EOSProbe:
        def state_at_enthalpy(self,h):
            return {"p":0.00001}
    x=_surface_definition(EOSProbe(),3e-8,"finite_enthalpy_cutoff",3e-8)
    assert x["actual_pressure_pa"]>0 and x["vacuum_matching"] is False
    assert x["time_normalization"]=="finite_cutoff_schwarzschild_time"

def test_exact_lock_detects_same_topology_edit(tmp_path):
    m=module()
    for p in m.PLAN_MEMBERS:
        q=tmp_path/p;q.parent.mkdir(parents=True,exist_ok=True);q.write_bytes((ROOT/p).read_bytes())
    assert m.verify_plan(tmp_path)["status"]=="PASS_PLAN_STRUCTURE"
    p=tmp_path/"specs/full_gr/dag_lock.json";d=m.read(p)
    d["nodes"][0]["acceptance"][0]["criterion"]+=" altered"
    import json
    p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+"\n")
    # The topology alone would be identical; exact bytes reject the edit.
    with pytest.raises(ValueError,match="locked planning member differs"):m.verify_plan(tmp_path)
