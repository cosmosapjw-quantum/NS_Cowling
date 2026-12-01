import copy
import pytest
from compose_modes.campaign import score_frequency, equivalent, summarize, CampaignError, validate_matrix

def test_missing_and_different_accuracy():
    ref=dict(real=100.,imag=-1.,real_target=.01,imag_target=.01,real_ref_error=0.,imag_ref_error=0.,model="a")
    assert score_frequency(dict(real=100.,imag=-1.),ref,"a")["status"]=="REFERENCE_TARGET_MATCHED"
    assert score_frequency(dict(real=100.,imag=None),ref,"a")["status"]=="REFERENCE_PARTIAL"
    assert score_frequency(dict(real=100.,imag=-1.),ref,"b")["status"]=="MODEL_MISMATCH"
    assert score_frequency(dict(real=100.,imag=-1.2),ref,"a")["status"]=="TARGET_MISSED"
    q=dict(ref,imag_ref_error=.02)
    assert score_frequency(dict(real=100.,imag=-1.),q,"a")["status"]=="REFERENCE_LOW_RESOLUTION"

def test_equivalence_checks_count_label_null_and_accuracy():
    r=dict(status="COMPLETED",modes=[dict(omega=dict(real=100.,imag=-1.),sector="axial",ell=2,m=-1,
      multiplicity=1,family=None,overtone=None,root_status="COUNT_MATCHED_NUMERICALLY",identity_status="AMBIGUOUS_IDENTITY",
      accuracy_status="NUMERICALLY_UNRESOLVED",rate_status="DAMPING_UNRESOLVED")],
      regions=[dict(status="COUNT_MATCHED_NUMERICALLY",count=1,recovered=1)],zero_subspaces=[],continua=[],response=[],
      target=dict(real_target=.01,imag_target=.001),physics_key="p",source_sha256="s",build_sha256="b")
    assert equivalent(r,copy.deepcopy(r))["equal"]
    for field,value in [("family","w"),("identity_status","IDENTIFIED_SCOPED"),("multiplicity",2)]:
        q=copy.deepcopy(r);q["modes"][0][field]=value;assert not equivalent(r,q)["equal"]
    q=copy.deepcopy(r);q["modes"][0]["omega"]["imag"]=None;assert not equivalent(r,q)["equal"]
    q=copy.deepcopy(r);q["regions"][0]["count"]=0;assert not equivalent(r,q)["equal"]
    q=copy.deepcopy(r);q["target"]["imag_target"]*=2;assert not equivalent(r,q)["equal"]

def test_all_attempts_including_missing_count():
    rows=[dict(id="a",disposition="REFERENCE_TARGET_MATCHED",evaluation_count=7,reserved=10,wall_seconds=.2),
          dict(id="b",disposition="WORKER_FAILED",evaluation_count=None,reserved=8,wall_seconds=.1),
          dict(id="c",disposition="NOT_RUN_RESOURCE",evaluation_count=None,reserved=4,wall_seconds=0.)]
    q=summarize(rows)
    assert q["planned_attempts"]==3 and q["attempted"]==2 and q["reference_matched"]==1
    assert q["known_evaluations"]==7 and q["charged_upper_evaluations"]==15
    assert q["reference_matched_per_planned"]==1/3
    with pytest.raises(CampaignError):summarize(rows+rows[:1])

def test_frozen_population():
    from pathlib import Path
    import json
    root=Path(__file__).resolve().parents[3]
    q=json.loads((root/"specs/full_gr/campaign_matrix.json").read_text())
    validate_matrix(q)
    q["obligations"].pop()
    with pytest.raises(CampaignError):validate_matrix(q)

def test_actual_background_summary_reference_score():
    from pathlib import Path
    import json,importlib.util
    root=Path(__file__).resolve().parents[3]
    sp=importlib.util.spec_from_file_location("g18_runner",root/"scripts/full_gr/run_campaign.py")
    m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
    c=next(x for x in json.loads((root/"specs/full_gr/campaign_matrix.json").read_text())["cases"] if x["id"]=="radial_F")
    g=next(x["result"] for x in json.loads((root/"artifacts/full_gr/G17/campaign_result.json").read_text())["results"] if x["case_id"]=="radial_stable")
    bg=g["provenance"]["background"]
    assert m.reference_score(c,g["modes"][0]["omega"],bg)["status"]=="REFERENCE_TARGET_MATCHED"
    bad=copy.deepcopy(bg);bad["surface"]["vacuum_matched"]=False
    assert m.reference_score(c,g["modes"][0]["omega"],bad)["status"]=="MODEL_MISMATCH"
