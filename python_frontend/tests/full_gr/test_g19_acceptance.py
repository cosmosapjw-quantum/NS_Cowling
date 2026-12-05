import copy, importlib.util, sys, json
from pathlib import Path
import pytest
ROOT=Path(__file__).resolve().parents[3]
spec=importlib.util.spec_from_file_location("release_claims",ROOT/"scripts/full_gr/release_claims.py")
m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
def claim():
    return dict(id="r",capability="radial",mandatory=True,scope="fixed",status="ADMITTED_SCOPED",
                mandatory_evidence={k:dict(status="VERIFIED",reason="checked",evidence="fixture") for k in m.AXES},
                accuracy_envelope=dict(kind="frequency",integrated_bound=False,unknown_required=False))
def test_no_admission_with_missing_edge():
    c=claim();assert m.decide([c])=="READY_SCOPED_LOCAL"
    for k in m.AXES:
        q=copy.deepcopy(c);q["mandatory_evidence"][k]["status"]="MISSING"
        with pytest.raises(m.ReleaseError):m.decide([q])
        q["status"]="WITHHELD";assert m.decide([q])=="PARTIAL_SCOPED"
def test_unknown_error_and_nonmandatory():
    c=claim();c["accuracy_envelope"]["unknown_required"]=True
    with pytest.raises(m.ReleaseError):m.decide([c])
    c=claim();c["mandatory"]=False
    with pytest.raises(m.ReleaseError):m.decide([c])
def test_packet_integrity(tmp_path):
    p=tmp_path/"p";p.write_text("verified")
    m.write(tmp_path/"payload_manifest.json",dict(schema="ns_cowling.full_gr.G19.payload.v1",files={"p":dict(sha256=m.sha(p),size=p.stat().st_size)}))
    assert m.check_packet(tmp_path)
    p.write_text("corrupt")
    with pytest.raises(m.ReleaseError):m.check_packet(tmp_path)
def test_licensing_is_separate():
    c=claim()
    p=dict(source={},input={},build={},commands=[],claims=[c],known_failures=[],release="READY_SCOPED_LOCAL",redistribution="BLOCKED_LICENSE_CLEARANCE")
    assert m.ReproductionPacket(**p)
    p["redistribution"]="READY"
    with pytest.raises(m.ReleaseError):m.ReproductionPacket(**p)
def test_extra_nested_manifest_is_not_ignored(tmp_path):
    m.write(tmp_path/"payload_manifest.json",dict(schema="ns_cowling.full_gr.G19.payload.v1",files={}))
    p=tmp_path/"sub";p.mkdir();(p/"payload_manifest.json").write_text("unexpected")
    with pytest.raises(m.ReleaseError):m.check_packet(tmp_path)

def test_partial_release_not_promoted():
    import runpy
    v=runpy.run_path(str(ROOT/"scripts/validate_full_gr_epoch.py"))
    dag=json.loads((ROOT/"specs/full_gr/dag_lock.json").read_text())
    s=v["g19_partial_overlay"](dag)
    assert v["verify_current_overlay"](dag,s)==s
    assert s["nodes"]["G19"]=="PARTIAL_SCOPED"
    assert s["nodes"]["G31"]=="BLOCKED_DEPENDENCY"
    assert s["next_node"]=="G20" and s["release"]=="NOT_CERTIFIED"
    s["release"]="READY"
    with pytest.raises(ValueError):v["verify_current_overlay"](dag,s)
