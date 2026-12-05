"""Attachment identities and honest Git/export provenance; no scientific run."""
from __future__ import annotations

import hashlib
import json
import subprocess
from pathlib import Path

from compose_eos import package_provenance

ROOT = Path(__file__).resolve().parents[3]
ORIGINAL = ROOT / "artifacts/integration/20261205/attachment_original"


def _git(root, *args):
    return subprocess.check_output(
        ["git", "-C", str(root), *args], text=True
    ).strip()


def _fixture_repository(root):
    root.mkdir()
    _git(root, "init", "-q")
    source = root / "python_frontend/compose_eos/probe.py"
    source.parent.mkdir(parents=True)
    source.write_text("VALUE = 1\n", encoding="utf-8")
    _git(root, "add", "python_frontend/compose_eos/probe.py")
    _git(root, "-c", "user.name=Integration fixture",
         "-c", "user.email=integration-fixture@example.invalid",
         "commit", "-qm", "Local provenance fixture")
    return source


def test_ns_urca_and_fixture_bytes_match_verified_attachment():
    record = json.loads((ORIGINAL / "IMPORT_MAP.json").read_text())
    assert record["archive_sha256"] == (
        "fd2258bfd38f99e82b81d03bb6196d6d8555ee434c5fe1fc9b35d6bd45eedf3f"
    )
    legacy = [x for x in record["records"]
              if x["destination"].startswith("legacy_ns_urca/")]
    fixtures = [x for x in record["records"]
                if x["destination"].startswith("package_inputs/")]
    assert len(legacy) == 10
    assert len(fixtures) == 3
    for item in legacy + fixtures:
        raw = (ROOT / item["destination"]).read_bytes()
        assert len(raw) == item["archive_bytes"]
        assert hashlib.sha256(raw).hexdigest() == item["archive_sha256"]
        assert item["adoption"] == "exact_archive_bytes"


def test_git_identity_distinguishes_head_dirty_state_and_source_bytes(tmp_path, monkeypatch):
    root = tmp_path / "repository"
    source = _fixture_repository(root)
    monkeypatch.setattr(package_provenance, "__file__", str(source))
    clean = package_provenance.execution_identity(root)
    assert clean["execution_source_kind"] == "git_checkout"
    assert clean["execution_commit"] == _git(root, "rev-parse", "HEAD")
    assert clean["execution_tree"] == _git(root, "rev-parse", "HEAD^{tree}")
    assert clean["execution_worktree_dirty"] is False

    (root / "untracked-note.txt").write_text("Uncommitted note\n")
    untracked = package_provenance.execution_identity(root)
    assert untracked["execution_worktree_dirty"] is True
    assert untracked["execution_source_sha256"] == clean["execution_source_sha256"]

    source.write_text("VALUE = 2\n", encoding="utf-8")
    changed = package_provenance.execution_identity(root)
    assert changed["execution_commit"] == clean["execution_commit"]
    assert changed["execution_tree"] == clean["execution_tree"]
    assert changed["execution_worktree_dirty"] is True
    assert changed["execution_source_sha256"] != clean["execution_source_sha256"]


def test_export_does_not_claim_enclosing_git_or_historical_head(tmp_path, monkeypatch):
    enclosing = tmp_path / "outer"
    _fixture_repository(enclosing)
    exported = enclosing / "exported"
    source = exported / "python_frontend/compose_eos/probe.py"
    source.parent.mkdir(parents=True)
    source.write_text("VALUE = 3\n", encoding="utf-8")
    monkeypatch.setattr(package_provenance, "__file__", str(source))
    historical = {"heads": {"full_gr": "1" * 40, "rkte_internal15": "2" * 40}}
    (exported / "INTEGRATION_SOURCE_MANIFEST.json").write_text(json.dumps(historical))

    identity = package_provenance.execution_identity(exported)
    assert identity["execution_source_kind"] == "source_export"
    assert identity["execution_commit"] is None
    assert identity["execution_tree"] is None
    assert identity["execution_worktree_dirty"] is None
    assert "upstream_commits" not in identity
    assert identity["historical_attachment"]["upstream_commits"] == historical["heads"]
    assert identity["execution_source_file_count"] == 1

    source.write_text("VALUE = 4\n", encoding="utf-8")
    changed = package_provenance.execution_identity(exported)
    assert changed["execution_source_sha256"] != identity["execution_source_sha256"]
    assert changed["historical_attachment"] == identity["historical_attachment"]


def test_git_worktree_file_resolves_its_actual_commit(tmp_path, monkeypatch):
    repository = tmp_path / "repository"
    _fixture_repository(repository)
    worktree = tmp_path / "worktree"
    _git(repository, "worktree", "add", "--detach", "-q", str(worktree), "HEAD")
    try:
        assert (worktree / ".git").is_file()
        monkeypatch.setattr(package_provenance, "__file__",
                            str(worktree / "python_frontend/compose_eos/probe.py"))
        identity = package_provenance.execution_identity(worktree)
        assert identity["execution_commit"] == _git(repository, "rev-parse", "HEAD")
        assert identity["execution_worktree_dirty"] is False
    finally:
        _git(repository, "worktree", "remove", str(worktree))
