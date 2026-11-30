"""Actual restart controls: preserve prior attempts, reexecute only stale cases."""
import copy,json,zipfile,time
from pathlib import Path
from compose_cowling import run_request,resume_run
from compose_cowling._run_io import read_json,write_json,digest
from test_public_solver_contract import conf,absolute,cli,check_batch,evidence

def test_actual_resume_lifecycle(tmp_path):
    d=absolute(conf("smooth"));a=d["cases"][0]
    raw=Path(a["source"]["path"]).read_bytes();z=tmp_path/"source.zip"
    def archive(comment):
        with zipfile.ZipFile(z,"w",compression=zipfile.ZIP_DEFLATED) as f:
            f.writestr("representation.json",raw);f.comment=comment
    archive(b"generation one")
    a["source"]["path"]=str(z);a["source"]["members"]=["representation.json"]
    b=absolute(conf("smooth"))["cases"][0];b["case_id"]="control"
    b["request"]["frequency_window"]=dict(lower=100.,upper=110.,unit="Hz")
    d["cases"].append(b)
    root=tmp_path/"run";cfg=tmp_path/"config.json";write_json(cfg,d)
    start=time.monotonic();code,q,_=cli("run","--config",cfg,"--output-dir",root)
    assert code==4 and q["counts"]["accepted"]==1 and q["counts"]["unresolved"]==1
    check_batch(q);history=[dict(event="initial",summary=q,wall_s=time.monotonic()-start)]
    def path(summary,key):return root/next(c["attempt"] for c in summary["case_results"] if c["case_id"]==key)
    orig=path(q,a["case_id"]);other=path(q,"control")
    old_control=digest(other/"commit.json")
    original_config=digest(root/"generations/g000001/config.original.json")
    old_marker=digest(orig/"commit.json")
    def resume(event,expected,*,new_config=None):
        t=time.monotonic()
        args=["resume","--run-dir",root]
        if new_config is not None:args.extend(["--config",new_config])
        code,r,_=cli(*args);check_batch(r)
        assert code==4 and r["exit_code"]==4,(event,r)
        counts=r["counts"];assert tuple(counts[k] for k in ("executed","reused","stale","interrupted"))==expected,(event,counts)
        assert path(r,"control")==other and digest(other/"commit.json")==old_control
        assert digest(root/"generations/g000001/config.original.json")==original_config
        assert r["counts"]["accepted"]==1
        history.append(dict(event=event,summary=r,wall_s=time.monotonic()-t));return r
    q=resume("identical",(0,2,0,0))
    assert path(q,a["case_id"])==orig and digest(orig/"commit.json")==old_marker
    # Simulate an interrupted writer after payload creation, before commit.
    # Save marker under a non-authoritative name, so no evidence is lost.
    (orig/"commit.json").rename(orig/"test_withheld_commit.json")
    q=resume("interrupted_write",(1,1,0,1))
    assert path(q,a["case_id"])!=orig and (orig/"test_withheld_commit.json").is_file()
    p=path(q,a["case_id"])
    (p/"result.json").rename(p/"test_missing_result.json")
    q=resume("missing_artifact",(1,1,1,0))
    assert path(q,a["case_id"])!=p and (p/"test_missing_result.json").is_file()
    p=path(q,a["case_id"]);old_id=read_json(p/"identity.json")
    archive(b"generation two, same inner representation bytes")
    q=resume("input_change",(1,1,1,0))
    new=read_json(path(q,a["case_id"])/"identity.json")
    assert new["input_sha256"]!=old_id["input_sha256"] and new["source_sha256"]==old_id["source_sha256"] and new["config_sha256"]==old_id["config_sha256"]
    d2=copy.deepcopy(d);d2["cases"][0]["request"]["controls"]["mode_rtol"]=5e-10
    cfg2=tmp_path/"config2.json";write_json(cfg2,d2)
    q=resume("tolerance_change",(1,1,1,0),new_config=cfg2)
    id2=read_json(path(q,a["case_id"])/"identity.json")
    assert id2["config_sha256"]!=new["config_sha256"] and id2["build_sha256"]==new["build_sha256"]
    d3=copy.deepcopy(d2);d3["cases"][0]["request"]["controls"]["compiler_profile"]="gfortran/checked-O0"
    cfg3=tmp_path/"config3.json";write_json(cfg3,d3)
    q=resume("backend_change",(1,1,1,0),new_config=cfg3)
    id3=read_json(path(q,a["case_id"])/"identity.json")
    assert id3["cache_identity"]!=id2["cache_identity"] and id3["build_sha256"]!=id2["build_sha256"]
    assert id3["input_sha256"]==id2["input_sha256"]
    q=resume("identical_after_change",(0,2,0,0))
    assert (orig/"input.bin").is_file() and (orig/"worker_result.json").is_file()
    evidence("restart",dict(history=history,run_dir=str(root),original_commit_sha256=old_marker,unchanged_control_commit_sha256=old_control,
        identities=dict(before_input=old_id,after_input=new,after_tolerance=id2,after_backend=id3)))
    print("N11_RESTART",[(v["event"],v["summary"]["counts"],v["wall_s"]) for v in history],flush=True)
