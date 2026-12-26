"""Prepare admitted tables through the native CompOSE reader."""
from __future__ import annotations
import hashlib
import json
from collections import Counter
from pathlib import Path
from typing import Any

def _hash(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()

def prepare_from_matched(
    matched_root: Path,
    classifier_json: Path,
    output_dir: Path,
    generator_package: Path,
    *, references_only: bool = False,
) -> dict[str, Any]:
    generator_package = Path(generator_package).resolve()
    if not generator_package.is_dir():
        raise FileNotFoundError(f"compose_eos package directory not found: {generator_package}")
    # Canonical native reader and conversion artifact. The bundled historical
    # generator directory is retained as an explicit provenance argument.
    from compose_eos.api import read_compose, normalize_artifact, compose_input_hashes
    from compose_eos.artifact import materialize, atomic_json, admit_large

    matched_root, classifier_json, output_dir = map(Path, (matched_root, classifier_json, output_dir))
    classification = json.loads(classifier_json.read_text(encoding="utf-8"))
    results = classification.get("results")
    if not isinstance(results, list):
        raise ValueError("failure classifier does not contain a results list")
    for row in results:
        name = row["directory"]
        if not name or Path(name).name != name or name in (".", ".."):
            raise ValueError("Expected a table directory name")
    # Estimate the raw-input and converted-table working set before a large cohort.
    estimated=sum(sum(f.stat().st_size for f in (matched_root/r["directory"]).glob("eos.*") if f.is_file())
                  for r in results if r.get("status")=="PASS")*4
    if estimated>=64*1024**2: admit_large(estimated)
    output_dir.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, Any]] = []
    counts: Counter[str] = Counter()
    for result in results:
        dirname = result["directory"]
        directory = matched_root / dirname
        meta_file = directory / "MATCHING_METADATA.json"
        if not meta_file.is_file():
            counts["MISSING_METADATA"] += 1
            continue
        metadata = json.loads(meta_file.read_text(encoding="utf-8"))
        if result.get("status") != "PASS" or metadata.get("status") != "PASS" or metadata.get("diagnostic_only", False):
            counts["NOT_ADMITTED_SOURCE_OR_JOIN"] += 1
            continue
        hashes = compose_input_hashes(directory)
        eos = read_compose(str(directory))
        n, p, eps, mu = (eos.nb, eos.p, eos.eps, eos.mub)
        import numpy as np
        n, p, eps, mu = [np.asarray(x, dtype=float) for x in (n, p, eps, mu)]
        if eos.n < 3 or any(not np.all(np.isfinite(x)) for x in (n,p,eps,mu)):
            raise ValueError(f"{dirname}: nonfinite or undersized EOS")
        identity = np.abs(eps+p-mu*n) / np.maximum(np.abs(eps+p), 1e-300)
        if float(np.max(identity)) > 2e-12:
            raise ValueError(f"{dirname}: source first-law knot identity failed")
        if any(np.any(np.diff(x) <= 0) for x in (n,p,eps,mu)) or np.any(np.r_[n,p,eps,mu] <= 0):
            raise ValueError(f"{dirname}: source barotrope is not positive and strictly increasing")
        converted=normalize_artifact(directory)
        if converted.manifest["spec"]["input"] != hashes:
            raise RuntimeError("Table changed during intake")
        target=converted.path/"normalized.csv"
        if not references_only:
            target=materialize(target,output_dir/f"{dirname}.csv")
            atomic_json(target.with_suffix(target.suffix+".artifact.json"),converted.ref("normalized.csv"))
        mn=float(eos.mn)
        rows.append({
            "directory":dirname,"core":metadata.get("source_core"),"crust":metadata.get("source_crust"),
            "method":metadata.get("method"),"rows":int(eos.n),"table_path":str(target.resolve()),
            "normalized_ref":converted.ref("normalized.csv"),
            "mn_MeV":mn,"mp_MeV":float(eos.mp),"beta_equilibrated":bool(eos.beta_equilibrated),
            "first_law_rel_max":float(np.max(identity)),
            "cs2_sample_min":float(np.min(np.diff(p)/np.diff(eps))),
            "cs2_sample_max":float(np.max(np.diff(p)/np.diff(eps))),
            "source_hashes":hashes,"matching_metadata_sha256":_hash(meta_file),
        })
        counts["PREPARED"] += 1
    manifest = {
        "schema":"compose-cowling-prepared-eos-v1",
        "generator":"native Fortran EOS frontend",
        "matched_root":str(matched_root.resolve()),
        "classifier_sha256":_hash(classifier_json),
        "n_classified":len(results),
        "counts":dict(counts),
        "thermodynamics":"CompOSE source rows: P=n_B Q1, mu_B=m_n(1+Q3), epsilon=n_B m_n(1+Q7); independent knot identity epsilon+P=mu_B n_B",
        "entries":rows,
    }
    atomic_json(output_dir/"prepared_eos_manifest.json",manifest)
    return manifest
