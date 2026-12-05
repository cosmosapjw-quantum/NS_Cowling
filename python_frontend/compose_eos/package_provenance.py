"""Identify current runtime source bytes separately from historical attachments.

The source fingerprint is SHA-256 of a sorted, compact JSON mapping from logical
source paths to file SHA-256 values. It covers the Python API modules, selected
native source directories, schemas and launch/build metadata listed below. It is
not a fingerprint of generated results, the complete input corpus or the Git tree.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
from pathlib import Path

from .native import project_root

_PACKAGES = ("compose_eos", "compose_cowling", "compose_modes")
_NATIVE_DIRS = (
    "fortran_eos", "fortran_modes", "oscillation_source/support",
    "oscillation_source/solutions", "legacy_ns_urca",
)
_SOURCE_SUFFIXES = {".py", ".f", ".f90", ".c", ".cpp", ".h", ".sh"}
_IGNORED_PARTS = {".git", "__pycache__", "build", "native_cache"}
_ROOT_FILES = ("package_driver.py", "pyproject.toml")
_SCHEMAS = ("full_gr_request.v1.schema.json", "full_gr_result.v1.schema.json")


def _sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _source_fingerprint(root):
    files = {}
    for name in _PACKAGES:
        directory = root / "python_frontend" / name
        if not directory.is_dir():
            # Installed APIs live beside this module; native data may be under
            # sys.prefix/share. Do not substitute an unrelated enclosing checkout.
            directory = Path(__file__).resolve().parent.parent / name
        if directory.is_dir():
            for path in sorted(directory.rglob("*.py")):
                if not _IGNORED_PARTS.intersection(path.relative_to(directory).parts):
                    files["python_frontend/" + name + "/" +
                          path.relative_to(directory).as_posix()] = _sha256(path)
    for relative in _NATIVE_DIRS:
        directory = root / relative
        if not directory.is_dir():
            continue
        for path in sorted(directory.rglob("*")):
            if (path.is_file()
                    and not _IGNORED_PARTS.intersection(path.relative_to(directory).parts)
                    and (path.suffix.lower() in _SOURCE_SUFFIXES or path.name == "Makefile")):
                files[path.relative_to(root).as_posix()] = _sha256(path)
    for relative in (*_ROOT_FILES, *("schemas/" + name for name in _SCHEMAS)):
        path = root / relative
        if path.is_file():
            files[relative] = _sha256(path)
    encoded = json.dumps(files, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest(), len(files)


def execution_identity(source_root=None):
    """Return current source identity; Git ancestry never certifies dirty bytes."""
    root = (project_root() if source_root is None else Path(source_root)).resolve()
    source_sha, count = _source_fingerprint(root)
    result = {
        "schema": "ns_cowling.execution_identity.v1",
        "execution_commit": None,
        "execution_tree": None,
        "execution_worktree_dirty": None,
        "execution_source_kind": "source_export",
        "execution_source_root": str(root),
        "execution_source_sha256": source_sha,
        "execution_source_file_count": count,
        "execution_source_scope": {
            "python_api_packages": list(_PACKAGES),
            "native_source_directories_if_present": list(_NATIVE_DIRS),
            "root_files_if_present": list(_ROOT_FILES),
            "schemas_if_present": list(_SCHEMAS),
            "excludes": "Generated outputs, caches and bulk scientific input data",
        },
    }
    if (root / ".git").exists():
        def git(*args):
            return subprocess.check_output(
                ["git", "-C", str(root), *args], text=True
            ).strip()

        if Path(git("rev-parse", "--show-toplevel")).resolve() != root:
            raise RuntimeError("Source root is not the reported Git working tree")
        result.update(
            execution_commit=git("rev-parse", "HEAD"),
            execution_tree=git("rev-parse", "HEAD^{tree}"),
            execution_worktree_dirty=bool(git("status", "--porcelain=v1", "--untracked-files=normal")),
            execution_source_kind="git_checkout",
        )

    # This manifest identifies the earlier attached export. It never supplies
    # the execution commit, tree or current source fingerprint above.
    historical_paths = (
        root / "artifacts/integration/20261205/attachment_original/payload/INTEGRATION_SOURCE_MANIFEST.json",
        root / "INTEGRATION_SOURCE_MANIFEST.json",
    )
    for manifest in historical_paths:
        if manifest.is_file():
            record = json.loads(manifest.read_text(encoding="utf-8"))
            result["historical_attachment"] = {
                "classification": "historical source selection; not current execution identity",
                "manifest_sha256": _sha256(manifest),
                "upstream_commits": record.get("heads", {}),
            }
            break
    return result
