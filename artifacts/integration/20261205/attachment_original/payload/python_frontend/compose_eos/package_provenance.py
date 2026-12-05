"""Explicit identity of a composite Git export; never invent a matching HEAD."""
import hashlib,json,subprocess
from .native import project_root

def execution_identity():
    root=project_root()
    if (root/".git").exists():
        commit=subprocess.check_output(["git","-C",str(root),"rev-parse","HEAD"],text=True).strip()
        return {"execution_commit":commit,"execution_source_kind":"git_checkout"}
    manifest=root/"INTEGRATION_SOURCE_MANIFEST.json"
    raw=manifest.read_bytes();record=json.loads(raw)
    return {"execution_commit":None,"execution_source_kind":"composite_exact_git_export",
            "upstream_commits":record["heads"],
            "integration_source_manifest_sha256":hashlib.sha256(raw).hexdigest()}
