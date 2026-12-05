"""Generator contracts reproduced during the 2026-11-23 adversarial audit."""
from pathlib import Path
import json
import os
import shutil
import subprocess
import pytest

from compose_eos import native

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture
def build_checkout(tmp_path, monkeypatch):
    """Tiny real ELF outputs through the production manifest/cache protocol."""
    if shutil.which("gfortran") is None:
        pytest.skip("gfortran required")
    for name in (
        "COMPOSE_EOS_FORTRAN_EXE", "COMPOSE_EOS_NATIVE_BUILD_DIR", "FC",
        "FFLAGS", "SLSQP_FFLAGS", "LDFLAGS", "NATIVE_LIBS", "COMPOSE_EOS_OPENMP",
    ):
        monkeypatch.delenv(name, raising=False)
    cache = tmp_path / "cache"
    monkeypatch.setenv("COMPOSE_EOS_NATIVE_CACHE", str(cache))
    root = tmp_path / "checkout"
    src = root / "fortran_eos/src"
    src.mkdir(parents=True)
    for name in ("build_support.py", "run-generator.sh"):
        shutil.copy2(ROOT / "fortran_eos" / name, root / "fortran_eos" / name)
    helper = native.build_support(root)
    source = src / "answer.f90"
    source.write_text("program answer\nprint *, 'CURRENT_SOURCE'\nend program\n")
    script = root / "fortran_eos/build.sh"
    script.write_text(
        "#!/bin/bash\nset -euo pipefail\n"
        '[[ "$1" == "--ensure" ]]\n'
        'root="$(cd "$(dirname "$0")/.." && pwd)"\n'
        'mkdir -p "$2"\n'
        f'read -r -a flags <<< "${{FFLAGS:-{helper.EOS_FLAGS}}}"\n'
        'read -r -a links <<< "${LDFLAGS:-}"\n'
        'read -r -a libs <<< "${NATIVE_LIBS:--llapack -lblas}"\n'
        '"${FC:-gfortran}" "${flags[@]}" "$root/fortran_eos/src/answer.f90" '
        '"${links[@]}" "${libs[@]}" -o "$2/compose_eos_fortran"\n'
        # A tiny executable stands in for each required output; the production
        # helper still verifies all ELF files and their actual library hashes.
        + "".join(
            f'cp "$2/compose_eos_fortran" "$2/{name}"\n'
            for name in helper.TARGETS["eos"] if name != "compose_eos_fortran"
        )
    )
    ident = helper.identity(root, "eos")
    stale = cache / "eos" / helper.digest(ident) / "compose_eos_fortran"
    stale.parent.mkdir(parents=True)
    stale.write_text("#!/bin/sh\nprintf 'STALE_BINARY\\n'\n")
    stale.chmod(0o755)
    assert not helper.valid(stale.parent, "eos", ident)
    monkeypatch.setattr(native, "project_root", lambda: root)
    return root, source, cache, helper


def test_existing_binary_is_verified_before_use_and_after_source_edit(build_checkout):
    root, source, cache, helper = build_checkout
    first_identity = helper.identity(root, "eos")
    first = native.executable()
    run = lambda exe: subprocess.check_output([str(exe)], text=True).strip()
    assert run(first) == "CURRENT_SOURCE"
    assert helper.valid(first.parent, "eos", first_identity)
    manifest_path = first.parent / "build_manifest.json"
    manifest_bytes = manifest_path.read_bytes()
    first_mtime = first.stat().st_mtime_ns
    manifest_mtime = manifest_path.stat().st_mtime_ns
    assert set(json.loads(manifest_bytes)["artifacts"]) == set(helper.TARGETS["eos"])
    quarantined = list((cache / "eos").glob(f".invalid.{first.parent.name}.*"))
    assert len(quarantined) == 1
    assert (quarantined[0] / "compose_eos_fortran").read_text() == (
        "#!/bin/sh\nprintf 'STALE_BINARY\\n'\n"
    )

    cached = native.executable()
    assert cached == first
    assert run(cached) == "CURRENT_SOURCE"
    assert first.stat().st_mtime_ns == first_mtime
    assert manifest_path.stat().st_mtime_ns == manifest_mtime
    assert manifest_path.read_bytes() == manifest_bytes

    source.write_text("program answer\nprint *, 'EDITED_SOURCE'\nend program\n")
    edited = native.executable()
    assert edited.parent != first.parent
    assert run(edited) == "EDITED_SOURCE"
    assert helper.valid(edited.parent, "eos", helper.identity(root, "eos"))
    # Source changes publish a new key and preserve the earlier verified bytes.
    assert run(first) == "CURRENT_SOURCE"
    assert helper.valid(first.parent, "eos", first_identity)
    assert first.stat().st_mtime_ns == first_mtime
    assert manifest_path.stat().st_mtime_ns == manifest_mtime
    assert manifest_path.read_bytes() == manifest_bytes


def test_build_configuration_change_invalidates_verified_binary(build_checkout, monkeypatch):
    root, _, _, helper = build_checkout
    first_identity = helper.identity(root, "eos")
    first = native.executable()
    first_manifest = first.parent / "build_manifest.json"
    first_bytes = first_manifest.read_bytes()
    first_mtime = first.stat().st_mtime_ns
    manifest_mtime = first_manifest.stat().st_mtime_ns
    assert helper.valid(first.parent, "eos", first_identity)

    monkeypatch.setenv("FFLAGS", "-O0")
    changed = native.executable()
    changed_identity = helper.identity(root, "eos")
    assert changed_identity["flags"]["compile"] == ["-O0"]
    assert changed.parent != first.parent
    assert helper.valid(changed.parent, "eos", changed_identity)
    assert subprocess.check_output([str(changed)], text=True).strip() == "CURRENT_SOURCE"
    changed_manifest = changed.parent / "build_manifest.json"
    changed_bytes = changed_manifest.read_bytes()
    changed_mtime = changed.stat().st_mtime_ns
    changed_manifest_mtime = changed_manifest.stat().st_mtime_ns
    assert native.executable() == changed
    assert changed.stat().st_mtime_ns == changed_mtime
    assert changed_manifest.stat().st_mtime_ns == changed_manifest_mtime
    assert changed_manifest.read_bytes() == changed_bytes
    assert helper.valid(first.parent, "eos", first_identity)
    assert first.stat().st_mtime_ns == first_mtime
    assert first_manifest.stat().st_mtime_ns == manifest_mtime
    assert first_manifest.read_bytes() == first_bytes


def test_explicit_override_requires_executable_file(tmp_path, monkeypatch):
    exe = tmp_path / "not_executable"
    exe.write_text("not an executable")
    monkeypatch.setenv("COMPOSE_EOS_FORTRAN_EXE", str(exe))
    with pytest.raises(native.NativeExecutionError, match="executable"):
        native.executable()


@pytest.fixture(scope="module")
def core_probe(tmp_path_factory):
    if shutil.which("gfortran") is None:
        pytest.skip("gfortran required")
    build = tmp_path_factory.mktemp("reaudit_core_domain")
    exe = build / "probe"
    subprocess.run([
        "gfortran", "-std=f2018", "-O0", "-fcheck=all", "-ffree-line-length-none",
        "-J" + str(build), "-I" + str(build),
        str(ROOT / "fortran_eos/src/compose_eos_types.f90"),
        str(ROOT / "fortran_eos/src/compose_eos_core_native.f90"),
        str(ROOT / "fortran_eos/tests/core_native_probe.f90"), "-o", str(exe),
    ], check=True, capture_output=True, text=True)
    return exe


BOUNDS = (
    ("APR_APR", .085, 1.34),
    ("BBB_BHF2", .08, 1.5),
    ("GM_GM1", .02, 1.),
    ("RG_KDE0v1", .02, 1.8),
    ("RG_SLY4", .02, 1.4),
)


@pytest.mark.parametrize("model,lo,hi", BOUNDS)
@pytest.mark.parametrize("side", ["below", "above"])
def test_public_core_state_rejects_outside_declared_support(core_probe, model, lo, hi, side):
    n = lo * .9 if side == "below" else hi * 1.1
    result = subprocess.run([str(core_probe), model, str(n)], capture_output=True, text=True)
    assert result.returncode != 0
    assert "outside declared native core model bounds" in result.stdout


@pytest.mark.parametrize("model,lo,hi", BOUNDS)
@pytest.mark.parametrize("side", ["below", "above"])
def test_public_core_bulk_rejects_outside_declared_support(core_probe, model, lo, hi, side):
    start, stop = (lo * .9, lo * 1.1) if side == "below" else (hi * .9, hi * 1.1)
    result = subprocess.run([str(core_probe), model, "3", str(start), str(stop)],
                            capture_output=True, text=True)
    assert result.returncode != 0
    assert "outside declared native core model bounds" in result.stdout


@pytest.mark.parametrize("model,lo,hi", BOUNDS)
def test_public_core_closed_support_endpoints_remain_valid(core_probe, model, lo, hi):
    for n in (lo, hi):
        result = subprocess.run([str(core_probe), model, str(n)], capture_output=True, text=True)
        assert result.returncode == 0, result.stdout + result.stderr
