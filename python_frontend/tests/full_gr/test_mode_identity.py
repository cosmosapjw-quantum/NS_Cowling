"""G13 identity is not frequency sorting or root existence."""
import numpy as np
import pytest
from compose_modes.mode_identity import ModeIdentity, ModeSample, compare_subspaces, profile_overlap, radial_nodes, IdentityError
from compose_modes.continuation import continue_branch, assign_step

def sample(i,k,v,err=1e-8,m=1,sector="polar"):
    return ModeSample(i,sector,2,complex(k),err,"LOCAL_ROOT_VALIDATED",np.array(v,complex),m,{"source":"test"})

def test_phase_scale_and_reversed_sort():
    a=sample("a",1,[1,0]);b=sample("b",2,[0,1])
    c=sample("c",.9,[0,1e120j]);d=sample("d",2.1,[-1e-130,0])
    r=assign_step([a,b],[c,d],max_relative_step=2)
    assert {x["previous"]:x["current"] for x in r.assignments}=={"a":"d","b":"c"}
    assert profile_overlap(a.profile,d.profile)==pytest.approx(1)
    assert all(x["family"] is None for x in r.assignments)

def test_subspace_and_degenerate_identity():
    a=np.eye(4)[:,:2];b=a@np.array([[1,2j],[.2j,1]])
    z=compare_subspaces(a,b,np.array([1.,2.,3.,4.]))
    assert z["status"]=="SUBSPACE_MATCH" and min(z["principal_cosines"])>1-1e-12
    z=compare_subspaces(a,np.column_stack([a[:,0],a[:,0]]))
    assert z["status"]=="AMBIGUOUS_IDENTITY"
    r=assign_step([sample("a",1,[1,0]),sample("b",1,[0,1])],
                  [sample("c",1,[1,1]),sample("d",1,[1,-1])])
    assert not r.assignments and r.ambiguities[0]["kind"]=="DEGENERATE_SUBSPACE"
    assert r.ambiguities[0]["subspace"]["status"]=="SUBSPACE_MATCH"

def test_no_radial_node_transfer_and_missing():
    x=np.linspace(0,1,129)
    assert radial_nodes(np.sin(3*np.pi*x),sector="radial",self_adjoint=True)==2
    with pytest.raises(IdentityError,match="radial"):
        radial_nodes(np.sin(3*np.pi*x),sector="polar",self_adjoint=True)
    a=sample("a",1,[1,0]);r=assign_step([a],[])
    assert not r.assignments and r.ambiguities
    r=assign_step([], [a])
    assert r.ambiguities and not r.assignments

def test_budget_and_duplicate():
    a=sample("a",1,[1,0])
    r=assign_step([a],[a,a])
    assert not r.assignments and r.ambiguities[0]["kind"]=="DUPLICATE_ROOT_ID"
    with pytest.raises(IdentityError,match="budget"):
        continue_branch([0,1,2],lambda t,prev:[a],budget=1)

def test_full_rank_is_not_adjoint_root_and_no_bridge():
    from compose_modes.mode_identity import local_adjoint_condition
    z=local_adjoint_condition(np.eye(2),np.eye(2))
    assert z["status"]=="AMBIGUOUS_IDENTITY"
    def solve(t,prev):
        if t==1:return []
        return [sample(str(t),1,[1,0])]
    a=continue_branch([0,1,2,3],solve,budget=4)
    assert a["rows"][0]["branch_ids"]=={"0":"branch:0"}
    assert a["rows"][2]["branch_ids"]=={} and a["rows"][3]["branch_ids"]=={}

def test_degenerate_anchor_and_complex_nodes():
    from compose_modes.mode_identity import near_real_profile_diagnostic
    a=continue_branch([0,1],lambda t,p:[sample("a"+str(t),1,[1,0]),sample("b"+str(t),1,[0,1])])
    assert a["rows"][0]["branch_ids"]=={}
    assert a["rows"][1]["branch_ids"]=={}
    assert near_real_profile_diagnostic([1,1j,-1])["sign_changes"] is None

def test_comparison_space_guard():
    from dataclasses import replace
    a=replace(sample("a",1,[1,0]),provenance={"comparison_space":"x_grid_A"})
    b=replace(sample("b",1,[1,0]),provenance={"comparison_space":"x_grid_B"})
    r=assign_step([a],[b])
    assert not r.assignments and r.ambiguities[0]["kind"]=="PROFILE_SPACE_MISMATCH"

def test_uncounted_local_rank_line_not_multiplicity():
    from dataclasses import replace
    a=replace(sample("a",1,[1,0]),multiplicity=None)
    b=replace(sample("b",1.01,[1,0]),multiplicity=None)
    assert not assign_step([a],[b]).assignments
    a=replace(a,provenance={"local_rank_one_indicator":True})
    b=replace(b,provenance={"local_rank_one_indicator":True})
    assert assign_step([a],[b]).assignments
    assert a.multiplicity is None and b.multiplicity is None
