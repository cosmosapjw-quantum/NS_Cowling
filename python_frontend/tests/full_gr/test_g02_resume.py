"""G02 execution allocation and finite closure-state checks."""
from pathlib import Path
import json,runpy
import pytest
ROOT=Path(__file__).resolve().parents[3]
GIB=2**30

def test_g02_smaller_allocation_preserves_budget_and_headroom():
    m=runpy.run_path(str(ROOT/"artifacts/full_gr/G02/run_material_validation.py"))
    dag=json.loads((ROOT/"specs/full_gr/dag_lock.json").read_text())
    assert "allocation_preflight" in m,"explicit effective allocation missing"
    f=m["allocation_preflight"]
    default=f(dag,"S",11*GIB)
    assert default["preflight"]=="BLOCKED_RESOURCE"
    a=f(dag,"S",11*GIB,2)
    assert a["preflight"]=="PASS" and a["profile_limits"]["memory_gib"]==8
    assert a["effective_limits"]["memory_gib"]==2
    assert a["required_half_available_bytes"]==4*GIB
    assert a["effective_limits"]["wall_seconds"]<=a["profile_limits"]["wall_seconds"]
    assert a["effective_limits"]["operator_evaluations"]==a["profile_limits"]["operator_evaluations"]
    assert f(dag,"S",4*GIB-1,2)["preflight"]=="BLOCKED_RESOURCE"
    assert f(dag,"S",4*GIB,2)["preflight"]=="PASS"
    assert f(dag,"S",16*GIB)["preflight"]=="PASS"

@pytest.mark.parametrize("profile,allocation", [("S",0),("S",1),("S",3),("S",9),("S",True),("S",2.0),("L",2)])
def test_reject_unapproved_allocation(profile,allocation):
    m=runpy.run_path(str(ROOT/"artifacts/full_gr/G02/run_material_validation.py"))
    dag=json.loads((ROOT/"specs/full_gr/dag_lock.json").read_text())
    with pytest.raises(ValueError):m["allocation_preflight"](dag,profile,32*GIB,allocation)

def test_g02_completed_overlay_and_previous_block_are_distinct():
    m=runpy.run_path(str(ROOT/"scripts/validate_full_gr_epoch.py"))
    d=m["read"](ROOT/"specs/full_gr/dag_lock.json")
    old=m["g02_resource_blocked_overlay"](d)
    assert old["nodes"]["G02"]=="BLOCKED_RESOURCE" and old["next_node"]=="G02"
    assert m["verify_current_overlay"](d,old)==old
    s=m["g02_completed_overlay"](d)
    assert m["verify_current_overlay"](d,s)==s
    assert s["next_node"]=="G03"
    assert s["acceptance_counts"]=={"PASS_SCOPED":12,"NOT_RUN":116}
    assert s["scientific_solver_execution"]=="NOT_RUN" and s["scientific_acceptance_pass_count"]==0
    assert s["release"]=="NOT_CERTIFIED"
    assert s["nodes"]["G04"]=="BLOCKED_DEPENDENCY"
    s["nodes"]["G04"]="READY"
    with pytest.raises(ValueError,match="dependency readiness"):m["verify_current_overlay"](d,s)
    s=m["g02_completed_overlay"](d)
    s["scientific_acceptance_pass_count"]=12
    with pytest.raises(ValueError,match="claim"):m["verify_current_overlay"](d,s)

def test_material_resume_identity_component_sensitivity():
    from compose_modes.material import MaterialModel
    import hashlib
    a=MaterialModel.analytic()
    q=a.equilibrium_state(.32,entropy=0.)
    e=a.perturbation_response(q,"equilibrated",10.-.2j)
    f=a.perturbation_response(q,"frozen_composition",10.-.2j)
    u=a.perturbation_response(q,"finite_rate",10.-.2j)
    assert u.status=="INPUT_UNDERSPECIFIED" and u.chi is None
    assert len({e.identity,f.identity,u.identity})==3
    assert a.perturbation_response(q,"equilibrated",10.-.2j).identity==e.identity
    raw=a.sampled_table_bytes(17)
    t=MaterialModel.tabulated(raw,hashlib.sha256(raw).hexdigest())
    raw2=raw+b" "
    t2=MaterialModel.tabulated(raw2,hashlib.sha256(raw2).hexdigest())
    r=[m.perturbation_response(m.equilibrium_state(.32,0.),"equilibrated",10.-.2j) for m in (t,t2)]
    assert r[0].chi==r[1].chi and r[0].bulk_modulus==r[1].bulk_modulus
    assert r[0].identity!=r[1].identity and r[0].derivative_identity!=r[1].derivative_identity
    # This identity is a material key component. G17 owns full run resume.
