"""Unified EOS build completeness and OpenMP cache identity controls."""
import importlib.util
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[3]
EOS_ARTIFACTS = (
    "compose_eos_fortran", "compose_eos_generate",
    "compose_eos_import_cold_table", "nv_hf_probe", "nv_profile_verify",
)


@pytest.fixture
def helper():
    spec = importlib.util.spec_from_file_location(
        "_unified_eos_build_support", ROOT / "fortran_eos/build_support.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def native_outputs(helper, tmp_path, monkeypatch):
    """Exercise the real ELF/manifest verifier with all promised output names."""
    if shutil.which("gfortran") is None:
        pytest.skip("native compiler unavailable")
    monkeypatch.setenv("COMPOSE_EOS_OPENMP", "0")
    source = tmp_path / "probe.f90"
    source.write_text("program probe\nprint *, 'native artifact probe'\nend program\n")
    binary = tmp_path / "probe"
    subprocess.run(["gfortran", str(source), "-o", str(binary)],
                   check=True, capture_output=True)
    outputs = tmp_path / "outputs"
    outputs.mkdir()
    for name in EOS_ARTIFACTS:
        shutil.copy2(binary, outputs / name)
    identity = helper.identity(ROOT, "eos")
    helper.write_manifest(outputs, helper.manifest(
        outputs, "eos", identity, ["gfortran probe.f90"]))
    assert helper.valid(outputs, "eos", identity)
    return outputs, identity


@pytest.mark.parametrize("name", EOS_ARTIFACTS[2:])
def test_missing_integrated_executable_invalidates_manifest(
        helper, native_outputs, name):
    outputs, identity = native_outputs
    (outputs / name).unlink()
    assert not helper.valid(outputs, "eos", identity), name


def test_openmp_changes_key_and_records_runtime(helper, monkeypatch):
    monkeypatch.setenv("COMPOSE_EOS_OPENMP", "0")
    plain = helper.identity(ROOT, "eos")
    monkeypatch.setenv("COMPOSE_EOS_OPENMP", "1")
    threaded = helper.identity(ROOT, "eos")
    assert helper.digest(plain) != helper.digest(threaded)
    assert "-fopenmp" in threaded["flags"]["compile"]
    library = threaded["link_libraries"]["libgomp.so"]
    assert Path(library["realpath"]).is_file()
    assert helper.sha(library["realpath"]) == library["sha256"]


@pytest.mark.parametrize("selector", ["", "2", "yes"])
def test_invalid_openmp_selector_rejected_by_helper_and_recipe(
        helper, monkeypatch, selector):
    monkeypatch.setenv("COMPOSE_EOS_OPENMP", selector)
    with pytest.raises(helper.BuildError, match="COMPOSE_EOS_OPENMP"):
        helper.profile("eos")
    result = subprocess.run(
        ["bash", str(ROOT / "fortran_eos/build.sh"), "--signature"],
        cwd=ROOT, capture_output=True, text=True)
    assert result.returncode != 0
    assert "COMPOSE_EOS_OPENMP" in result.stderr
