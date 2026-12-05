import copy, json, math
import numpy as np
import pytest
from compose_modes.contracts import (SpectralResult, make_mode, quantity, validate_config,
    ContractError, make_result, read_result, REQUEST_SCHEMA, canonical_bytes)
from compose_modes.run import run_request,resume_run,inspect_run
from compose_modes.api import solve_spectrum,compute_response,track_branch

def fixture(case_id="r"):
    return dict(case_id=case_id,operation="spectrum",
        background=dict(kind="kr_polytrope",K_km2=100.,index=1.,rho_c_1e15=3.),
        perturbation=dict(sector="radial",ell=0,m=0,closure="equilibrated",boundary="free_surface"),
        spectral_domain=dict(kind="radial_interval",lower=-1e9,upper=1e10,unit="rad2/s2",n_max=0),
        accuracy=dict(backend="python_reference",precision_digits=16,operator_budget=20000,frequency_budget=64,
                      timeout_seconds=60,rtol=2e-8,mesh=128))
def config(*cases):return dict(schema=REQUEST_SCHEMA,cases=list(cases))
def test_unknown_field_version_duplicate_nonfinite():
    c=fixture();validate_config(config(c))
    for mutation in (dict(schema="future",cases=[c]),config(c,c),config(dict(c,extra=True)),config(dict(c,accuracy=dict(c["accuracy"],rtol=float("nan"))))):
        with pytest.raises(ContractError):validate_config(mutation)

def test_roundtrip_arbitrary_poles_neutral_and_continuum():
    m=[make_mode("a"+str(i),"polar",2,-1,quantity(10.+i,-.1,"rad/s"),root_status="LOCAL_ROOT_VALIDATED") for i in range(7)]
    m.append(make_mode("grow","radial",0,0,quantity(0.,2.,"rad/s"),root_status="SIGNED_RADIAL_ROOT_VALIDATED",
                       rate_status="GROWTH_RESOLVED_EMPIRICAL",imag_error=.01))
    m.append(make_mode("neutral","radial",0,0,quantity(None,None,"rad/s"),root_status="NEUTRAL_UNRESOLVED",signed_omega2=quantity(-1.,None,"rad2/s2")))
    r=make_result(modes=m,continua=[dict(kind="RETARDED_BRANCH_CUT",status="NOT_EVALUATED",reason="cut excluded")],
                  regions=[dict(id="disk",status="INCOMPLETE_WINDOW",count=None,recovered=0,reason="finite sample")])
    q=read_result(canonical_bytes(r.as_dict()))
    assert q.as_dict()==r.as_dict() and len(q.modes)==9
    assert q.modes[-2]["observables"]["amplitude_time_s"]==.5
    assert q.modes[-1]["observables"]["frequency_hz"] is None
    assert q.modes[0]["observables"]["amplitude_time_s"] is None
    bad=r.as_dict();bad["modes"].append(copy.deepcopy(bad["modes"][0]))
    with pytest.raises(ContractError):read_result(canonical_bytes(bad))
    bad=r.as_dict();bad["modes"][-1]["observables"]["frequency_hz"]=0.
    with pytest.raises(ContractError):read_result(canonical_bytes(bad))

def test_radial_actual_and_cache_interruption(tmp_path):
    c=fixture();a=run_request(config(c),tmp_path/"run")
    assert a["counts"]["executed"]==1 and a["results"][0]["result"]["modes"][0]["omega"]["real"]>0
    b=resume_run(tmp_path/"run")
    assert b["counts"]["reused"]==1 and b["results"][0]["result"]==a["results"][0]["result"]
    (tmp_path/"run"/b["results"][0]["attempt"]/"commit.json").unlink()
    q=resume_run(tmp_path/"run")
    assert q["counts"]["executed"]==1 and q["results"][0]["attempt"]!=b["results"][0]["attempt"]
    assert inspect_run(tmp_path/"run")["counts"]==q["counts"]

def test_unsupported_and_explicit_null():
    c=fixture();c["perturbation"]["sector"]="rotating"
    r=solve_spectrum(c["background"],c["perturbation"],c["spectral_domain"],c["accuracy"])
    assert r.execution["status"]=="UNSUPPORTED_MODEL" and not r.modes

def test_sign_cannot_be_inferred_from_unknown_rate():
    a=make_mode("g","polar",2,0,quantity(10.,-1e-15,"rad/s"),root_status="LOCAL_ROOT_VALIDATED")
    assert a["observables"]["amplitude_time_s"] is None
    with pytest.raises(ContractError):
        make_mode("bad","polar",2,0,quantity(10.,-1e-15,"rad/s"),root_status="LOCAL_ROOT_VALIDATED",
                  rate_status="DAMPING_RESOLVED_EMPIRICAL",imag_error=1.)

def test_failed_worker_and_changed_inputs(tmp_path):
    a=fixture();bad=fixture("bad");bad["accuracy"]["timeout_seconds"]=.001
    unsupported=fixture("unsupported");unsupported["perturbation"]["sector"]="rotating"
    d=tmp_path/"run";x=run_request(config(a,bad,unsupported),d)
    assert x["counts"]["status"]=={"COMPLETED":1,"WORKER_FAILED":1,"UNSUPPORTED_MODEL":1}
    y=resume_run(d);assert y["counts"]["reused"]==2 and y["counts"]["executed"]==1
    assert y["results"][1]["attempt"]!=x["results"][1]["attempt"]
    for k,val in [("closure","frozen_composition"),("boundary","retarded_outgoing")]:
        c=copy.deepcopy(a);c["perturbation"][k]=val
        z=run_request(config(c),d)
        assert z["counts"]["executed"]==1 and z["results"][0]["result"]["execution"]["status"]=="UNSUPPORTED_MODEL"
    c=copy.deepcopy(a);c["accuracy"]["precision_digits"]=40
    z=run_request(config(c),d);assert z["results"][0]["result"]["execution"]["status"]=="UNSUPPORTED_MODEL"
    c=copy.deepcopy(a);c["background"]["rho_c_1e15"]=3.1
    z=run_request(config(c),d)
    assert z["results"][0]["result"]["modes"][0]["omega"]!=x["results"][0]["result"]["modes"][0]["omega"]

def test_real_build_and_missing_compiler(tmp_path,monkeypatch):
    from compose_modes.provenance import ensure_build,BuildError
    c=fixture();c["accuracy"]["backend"]="fortran_native"
    d=tmp_path/"run";x=run_request(config(c),d)
    assert x["results"][0]["result"]["execution"]["status"]=="COMPLETED"
    b=x["results"][0]["result"]["provenance"]["build"];assert b["sha256"]
    assert resume_run(d)["counts"]["reused"]==1
    monkeypatch.setenv("PATH",str(tmp_path/"no_compiler"))
    y=resume_run(d);assert y["results"][0]["result"]["execution"]["status"]=="BLOCKED_ENV" and y["counts"]["executed"]==1
    monkeypatch.undo()
    c["accuracy"]["profile"]="gfortran/checked-O0"
    z=run_request(config(c),d)
    assert z["results"][0]["result"]["execution"]["status"]=="COMPLETED" and z["results"][0]["result"]["provenance"]["build"]["sha256"]!=b["sha256"]

def test_result_corruption_is_not_reused(tmp_path):
    c=fixture();d=tmp_path/"run";x=run_request(config(c),d)
    p=d/x["results"][0]["attempt"]/"result.json"
    v=json.loads(p.read_text());v["modes"][0]["omega"]["real"]*=2
    p.write_text(json.dumps(v))
    with pytest.raises(ContractError):inspect_run(d)
    y=resume_run(d);assert y["counts"]["executed"]==1 and y["results"][0]["attempt"]!=x["results"][0]["attempt"]

def test_forced_master_jump_actual():
    c=fixture();p=dict(sector="axial",ell=2,m=-1,closure="equilibrated",boundary="retarded_outgoing")
    a=dict(c["accuracy"],mesh=24,angle=1.5)
    r=compute_response(c["background"],dict(kind="axial_master_derivative_jump",jump=quantity(1.,0.,"1")),
        dict(perturbation=p,accuracy=a),dict(kind="response_points",frequencies=[quantity(.15,0.,"Momega"),quantity(.2,.03,"Momega")],sheet="retarded_right_upper_ray"))
    assert r.execution["status"]=="COMPLETED" and len(r.response)==2
    assert all(v["status"]=="RESPONSE_COMPUTED_SCOPED" and v["residual"]<1e-10 for v in r.response)
    assert not r.modes and r.continua[0]["status"]=="NOT_EVALUATED"

def test_track_branch_phase_and_mixed_profile_identity():
    c=fixture();p=dict(sector="polar",ell=2,m=-1,closure="equilibrated",boundary="retarded_outgoing")
    def sample(cid,k,u):
        return dict(id=cid,omega=quantity(k,-.1,"rad/s"),error=1e-5,
                    profile=[quantity(float(v.real),float(v.imag),"1") for v in u],
                    comparison_space="fixed_common_fixture_space",root_status="LOCAL_ROOT_VALIDATED",multiplicity=1)
    s=dict(kind="branch_samples",previous=[sample("a",10.,[1+0j,0j]),sample("b",11.,[0j,1+0j])],
           current=[sample("c",10.9,[0j,1j]),sample("d",10.1,[-1j,0j])])
    r=track_branch(c["background"],p,s,c["accuracy"])
    assert r.execution["status"]=="COMPLETED" and r.response[0]["status"]=="CONTINUOUS_LOCAL_BRANCH"
    assert {(z["previous"],z["current"]) for z in r.response[0]["evidence"]["assignments"]}=={("a","d"),("b","c")}

def test_track_uncounted_g13_actual_profiles():
    from pathlib import Path
    data=json.loads((Path(__file__).resolve().parents[3]/"artifacts/full_gr/G13/finite_audit.json").read_text())
    rows=data["physical"]["enthalpy"]["coarse_profiles"]["rows"][:2]
    def group(row):
        return [dict(id=x["root_id"],omega=quantity(*x["omega"],"rad/s"),error=x["error"],
          profile=[quantity(*v,"1") for v in x["profile"]],comparison_space=x["provenance"]["comparison_space"],
          root_status=x["root_status"],multiplicity=x["multiplicity"],local_rank_one_indicator=x["provenance"]["local_rank_one_indicator"])
          for x in row["roots"] if x["sector"]=="polar"]
    c=fixture();p=dict(sector="polar",ell=2,m=-1,closure="equilibrated",boundary="retarded_outgoing")
    s=dict(kind="branch_samples",previous=group(rows[0]),current=group(rows[1]))
    assert all(x["multiplicity"] is None for x in s["previous"]+s["current"])
    r=track_branch(c["background"],p,s,c["accuracy"])
    assert r.execution["status"]=="COMPLETED" and len(r.response[0]["evidence"]["assignments"])==3
    assert not r.response[0]["evidence"]["ambiguities"]
