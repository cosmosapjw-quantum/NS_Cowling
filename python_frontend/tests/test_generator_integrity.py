"""Transport invariants. Fake child and fake reader isolate these from nuclear physics."""
import hashlib
import json
import math
from pathlib import Path
from types import SimpleNamespace

import pytest

from compose_eos import api, generation_dispatch as dispatch, native_generation as native


def test_catalog_and_request_own_nested_metadata():
    interval = dispatch.generator_catalog()["GM_GM1"]["default_interval_fm3"]
    original = interval[0]
    try:
        interval[0] = .012
        assert dispatch.generation_request("GM_GM1")["n_min"] == original
        request = dispatch.generation_request("GM_GM1")
        request["contract"]["default_interval_fm3"][0] = .013
        assert dispatch.generation_request("GM_GM1")["n_min"] == original
    finally:
        interval[0] = original


@pytest.mark.parametrize("model,options", [
    ([], {}), ("GM_GM1", {"n_max": True}), ("GM_GM1", {"n_min": "0.1"}),
    ("GM_GM1", {"n_min": 10**400}), ("GM_GM1", {"points": 100001}),
    ("GM_GM1", {"n_min": .019}), ("RG_SLY4", {"n_max": 1.401}),
    ("APR_APR", {"n_min": .084}), ("BBB_BHF2", {"n_max": 1.501}),
    ("SPG_M1", {"include_lower_crust": 1}), ("SPG_M1", {"points": 100001}),
])
def test_reject_noncanonical_requests_before_output(tmp_path, monkeypatch, model, options):
    monkeypatch.setattr(dispatch, "repository_root", lambda path: tmp_path)
    monkeypatch.setattr(dispatch, "_command", lambda *a, **kw: pytest.fail("accepted invalid request"))
    path = tmp_path / "run"
    with pytest.raises(ValueError):
        dispatch.run_generation(model, path, **options)
    assert not path.exists()


@pytest.mark.parametrize("densities,meshes", [
    (True, [8]), ([.01, .02, True], [8]), ([.01, .02, [.03]], [8]),
    ({.01: 1, .02: 2, .03: 3}, [8]), ([.01, .02, .03], {16}),
    ([.01, .02, .03], [2**31]), ([.01, .02, .03], range(8, 73)),
    (range(1, 4098), [8]),
])
def test_reject_tf_shapes_and_native_array_overflow(densities, meshes):
    with pytest.raises(ValueError):
        dispatch.generation_request("GPPVA_DD2", densities=densities, resolutions=meshes)


@pytest.mark.parametrize("density,mesh", [(.3, 8), (1., 8), (.03, 7947), (.03, 2**31-1)])
def test_tf_solver_limits_are_preflight_only(density, mesh):
    # Test shape arithmetic only. The largest addressable workspace alone
    # would need almost 16 GiB of memory.
    edge = math.nextafter(.3, 0.)
    valid = dispatch.generation_request("GPPVA_DD2", densities=[.01, .02, edge], resolutions=[7946])
    assert valid["densities"][-1] == edge and valid["resolutions"] == [7946]
    with pytest.raises(ValueError):
        dispatch.generation_request("GPPVA_DD2", densities=[.01, .02, density], resolutions=[mesh])


def test_computational_limits_are_not_microscopic_support():
    assert dispatch.generation_request("GM_GM1", n_min=.02, points=100000)["points"] == 100000
    bbb = dispatch.generation_request("BBB_BHF2", n_max=1.5)
    assert bbb["n_max"] > bbb["contract"]["microscopic_support_max_fm3"]
    tf = dispatch.generation_request("GPPVA_DD2", densities=(.01, .02, .03), resolutions=range(8, 72))
    assert tf["resolutions"] == list(range(8, 72))


@pytest.mark.parametrize("coefficient", [True, "1.1"])
def test_spg_surface_requires_numeric_input(tmp_path, coefficient):
    source = tmp_path / "data/research_generator_20261116/candidate_surface/candidate_surface_fit.json"
    source.parent.mkdir(parents=True)
    fit = {"sigma0_MeV_fm2": coefficient, "b": 14.}
    source.write_text(json.dumps({"models": {"SPG_M1": {"all_mass": fit}}}))
    with pytest.raises(ValueError):
        native.surface_input(tmp_path, "SPG_M1", "AME2408_candidate")


@pytest.fixture
def campaign(tmp_path, monkeypatch):
    root, out = tmp_path / "source", tmp_path / "run"
    (root / ".git").mkdir(parents=True)
    build = root / "fortran_eos/build_support.py"
    mass = root / "data/outer_crust/hfb22_ame2016_cu.csv"
    for path in [build, mass, root / "python_frontend/compose_eos/api.py",
                 *(root / "scripts" / name for name in dispatch.SCRIPTS.values())]:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("source fixture\n")
    generated = out / "generated"
    result = generated / "RESULT.json"
    request = out / "request.nml"
    receipt = out / "DISPATCH.json"
    state = SimpleNamespace(out=out, receipt=receipt, mass=mass, build=build,
                            result=result, request=request, table=generated / "eos.nb",
                            diagnostic=generated / "profiles.csv", mutate=lambda stage: None)
    values = [.01, .02, .03]

    def child(*args, **kwargs):
        assert json.loads(receipt.read_text())["status"] == "RUNNING"
        for path in (generated, generated / "mesh_8", generated / "outer", generated / "lower_source_fit"):
            path.mkdir(parents=True)
            for name in native.NATIVE_FILES:
                (path / name).write_text("table fixture\n")
        result.write_text(json.dumps(dict(backend="fortran", model="GPPVA_DD2", family="tf",
            status="REQUESTED_ROWS_NATIVE_VERIFIED", native_readback=True, rows=3,
            meshes=[8], held_nodes=0, lower_crust_segments=True)))
        state.diagnostic.write_text("profile fixture\n")
        (generated / "crust_segments.json").write_text('{"cross_segment_interpolation":"UNAPPROVED"}')
        state.mutate("child")
        return SimpleNamespace(returncode=0)

    def check(*args, **kwargs):
        state.mutate("readback")
        return {"overall": {"pass_": False}}

    monkeypatch.setattr(dispatch.subprocess, "run", child)
    monkeypatch.setattr(api, "read_compose", lambda path: SimpleNamespace(
        nb=values, n=3, nT=1, nYq=1, temperature_mev=0.))
    monkeypatch.setattr(api, "check_consistency", check)
    state.run = lambda: dispatch.run_generation("GPPVA_DD2", out, root=root, densities=values,
                                                resolutions=[8], include_lower_crust=True)
    return state


@pytest.mark.parametrize("stage,target", [
    ("child", "request"), ("child", "build"), ("child", "mass"),
    ("readback", "build"), ("readback", "request"), ("readback", "mass"),
    ("readback", "result"), ("readback", "diagnostic"), ("readback", "table"),
])
def test_detect_input_or_output_drift(campaign, stage, target):
    def mutate(event):
        if event == stage:
            with getattr(campaign, target).open("a") as stream:
                stream.write(" ")
    campaign.mutate = mutate
    assert campaign.run() == 1
    receipt = json.loads(campaign.receipt.read_text())
    assert receipt["status"] == "EVIDENCE_OR_EXECUTION_FAILED"
    assert receipt["child_returncode"] == 0
    assert "evidence" not in receipt


def test_success_binds_result_bytes_preserves_failed_physics(campaign):
    assert campaign.run() == 0
    receipt = json.loads(campaign.receipt.read_text())
    evidence = receipt["evidence"]
    assert evidence["native_consistency"]["generated"]["overall"]["pass_"] is False
    assert evidence["native_result_sha256"] == hashlib.sha256(campaign.result.read_bytes()).hexdigest()
    assert receipt["source_sha256"][str(campaign.mass)] == receipt["mass_input"]["sha256"]
    assert str(campaign.build) in receipt["source_sha256"]
    native.verify_native_generation(campaign.result.parent, receipt["request"])
    campaign.result.write_text(campaign.result.read_text() + "\n")
    with pytest.raises(ValueError, match="RESULT"):
        native.verify_native_generation(campaign.result.parent, receipt["request"])


@pytest.mark.parametrize("target", ["request", "typed_result", "typed_request"])
def test_replay_binds_serialized_request_and_typed_json(campaign, target):
    assert campaign.run() == 0
    receipt = json.loads(campaign.receipt.read_text())
    request = receipt["request"]
    if target == "request":
        campaign.request.write_text(campaign.request.read_text() + "\n")
    elif target == "typed_result":
        receipt["evidence"]["native_result"]["native_readback"] = 1
        campaign.receipt.write_text(json.dumps(receipt))
    else:
        request["include_lower_crust"] = 1
    with pytest.raises(ValueError):
        native.verify_native_generation(campaign.result.parent, request)


@pytest.mark.parametrize("field,value", [
    ("held_nodes", 1), ("held_nodes", False), ("meshes", [8]),
    ("lower_crust_segments", True), ("lower_crust_segments", 0),
])
def test_core_result_cannot_claim_unrequested_work(tmp_path, monkeypatch, field, value):
    from test_native_generation_receipts import core_request, evidence
    request = core_request()
    record = evidence(tmp_path, request)
    record[field] = value
    (tmp_path / "RESULT.json").write_text(json.dumps(record))
    monkeypatch.setattr(api, "read_compose", lambda path: SimpleNamespace(
        nb=[.1, .2, .4], n=3, nT=1, nYq=1, temperature_mev=0.))
    monkeypatch.setattr(api, "check_consistency", lambda *a, **kw: {})
    with pytest.raises(ValueError):
        native.verify_native_generation(tmp_path, request)


@pytest.mark.parametrize("target", ["missing_digest", "legacy_request", "legacy_result"])
def test_replay_cannot_silently_lose_a_seal(campaign, target):
    assert campaign.run() == 0
    receipt = json.loads(campaign.receipt.read_text())
    del receipt["evidence"]["native_result_sha256"]
    if target != "missing_digest":
        receipt.pop("schema", None)
    campaign.receipt.write_text(json.dumps(receipt))
    if target != "missing_digest":
        native.verify_native_generation(campaign.result.parent, receipt["request"])
    if target == "legacy_request":
        campaign.request.write_text(campaign.request.read_text() + "\n")
    elif target == "legacy_result":
        result = json.loads(campaign.result.read_text())
        result["unexpected"] = 1
        campaign.result.write_text(json.dumps(result))
    with pytest.raises(ValueError):
        native.verify_native_generation(campaign.result.parent, receipt["request"])


def test_drift_between_verification_and_publish(campaign, monkeypatch):
    verify = native.verify_native_generation
    def mutate(*args):
        evidence = verify(*args)
        campaign.table.write_text("changed")
        return evidence
    monkeypatch.setattr(native, "verify_native_generation", mutate)
    assert campaign.run() == 1
    assert json.loads(campaign.receipt.read_text())["status"] == "EVIDENCE_OR_EXECUTION_FAILED"


def test_interrupted_final_replace_leaves_only_running_receipt(campaign, monkeypatch):
    original = Path.replace

    def interrupt(path, target):
        if target == campaign.receipt and target.exists():
            raise OSError("interrupted final replace")
        return original(path, target)

    monkeypatch.setattr(Path, "replace", interrupt)
    with pytest.raises(OSError, match="interrupted final replace"):
        campaign.run()
    assert json.loads(campaign.receipt.read_text())["status"] == "RUNNING"
    assert list(campaign.out.glob("*DISPATCH*")) == [campaign.receipt]
