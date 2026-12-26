"""Small end-to-end cache checks on one archived star and a raw CompOSE table with two encodings."""
import argparse
import csv
import json
import os
import shutil
import sys
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python_frontend"))
from compose_cowling import solver
from compose_eos.api import normalize_artifact
from compose_eos.artifact import atomic_json, sha256


def require(test, reason):
    if not test:
        raise ValueError(reason)


def snapshot(root):
    return {p.relative_to(root): (p.stat().st_size, p.stat().st_ino, p.stat().st_mtime_ns, sha256(p))
            for p in root.rglob("*") if p.is_file()}


def identity(a):
    return a.manifest["key"]


def check(work):
    work.mkdir(parents=True, exist_ok=False)
    cache = work / "cache"
    os.environ["NS_COWLING_CACHE_ROOT"] = str(cache)
    source = ROOT / "eos_generator/eos_data/BBB_BHF2"
    raw = work / "source"
    shutil.copytree(source, raw)
    norm = normalize_artifact(raw)
    first = snapshot(cache)
    again = normalize_artifact(raw)
    require(again.reused and first == snapshot(cache), "normalization hit rewrote files")
    # Whitespace changes input identity while preserving all parsed fields.
    with (raw / "eos.nb").open("ab") as stream:
        stream.write(b"\n")
    changed = normalize_artifact(raw)
    require(identity(changed) != identity(norm) and not changed.reused, "stale raw EOS")
    require(sha256(norm.path/"normalized.csv") == sha256(changed.path/"normalized.csv"),
            "whitespace changed normalized values")

    name = "GPPVA_FSU2H__BBB_BHF2__quintic_P"
    ref = ROOT / "data/eos_direct_provider_v3/final_cohort/direct_v3_spectrum_234.csv"
    with ref.open() as stream:
        row = next(r for r in csv.DictReader(stream) if r["name"] == name)
    table = work / "star.csv"
    shutil.copyfile(ROOT / "data/eos_original_normalized" / (name + ".csv"), table)
    freq = [float(row[m+"_v3_hz"]) for m in ("f", "p1")]
    opts = dict(pc_pa=float(row["pc_pa"]), target_mass_kg=0., r0_m=10.,
                p_cut_pa=solver._surface_pressure(table), mass_rtol=1e-10,
                rtol=1e-9, mode_rtol=1e-9, residual_tol=1e-6, root_atol_hz=1e-8,
                frequency_lo=[f-.001 for f in freq], frequency_hi=[f+.001 for f in freq])

    def run(task="spectrum", **changes):
        return solver.cell_artifact(table, task, {**opts, **changes})

    def interrupt(*args):
        if args[3] == "spectrum":
            (args[0] / "partial").write_text("interrupted")
            raise KeyboardInterrupt("controlled interruption after background")
        native(*args)

    native = solver._cell_request
    try:
        with patch.object(solver, "_cell_request", side_effect=interrupt):
            run()
    except KeyboardInterrupt as exc:
        require(str(exc) == "controlled interruption after background", "unexpected interruption")
    else:
        raise RuntimeError("interruption was not exercised")
    failures = list((cache/"cell-spectrum").glob("*.failed-*/failure.json"))
    require(len(failures) == 1 and not list((cache/"cell-spectrum").rglob("manifest.json")),
            "failed result published")
    require(run("star").reused and run("coefficients").reused, "lost completed upstream stage")
    modes = run()
    require(not modes.reused and failures[0].is_file(), "resume did not rebuild failed stage")
    files = snapshot(cache)
    repeated = run()
    require(repeated.reused and identity(modes) == identity(repeated), "wrong hit")
    post = snapshot(cache)
    require(files == post, "repeat changed cache")
    result = json.loads((modes.path / "result.json").read_bytes())
    for m, center in zip(("f", "p1"), freq):
        require(abs(result[m+"_hz"] - center) < 1e-5, "archived frequency mismatch")
        require(abs(result[m+"_surface_residual"]) < 1e-12, "surface residual")
    spec = modes.manifest["spec"]
    shots = [run("shot", frequency_hz=f, emit_mode_profiles=False) for f in freq]
    require(identity(shots[0]) != identity(shots[1]), "frequencies aliased")
    for shot in shots:
        require(shot.manifest["spec"]["background_state"] == spec["background_state"], "duplicate star")
        require(not list(shot.path.glob("*.csv")), "unexpected scan output")
    limited = run("star", r_limit_m=2e6)
    require(identity(limited) != spec["background_state"]["key"] and
            limited.manifest["spec"]["coefficients"] == spec["coefficients"], "radius guard omitted")
    # Same input location and options, different physical EOS.
    shutil.copyfile(ROOT / "data/eos_original_normalized/GPPVA_DD2__BBB_BHF2__css.csv", table)
    other = run("shot", frequency_hz=freq[0], emit_mode_profiles=False)
    for label in ("coefficients", "background_state"):
        require(other.manifest["spec"][label]["key"] != spec[label]["key"], "stale "+label)
    require(identity(other) != identity(shots[0]) and not other.reused, "stale mode")
    return {"model": name, "repeat_new_files": len(post.keys() - files.keys()),
            "repeat_new_bytes": sum(post[k][0] for k in post.keys() - files.keys()),
            "repeat_unchanged_files": len(files), "repeat_unchanged_bytes": sum(x[0] for x in files.values()),
            "repeat_profile_bytes": Path(spec["background_profile"]["path"]).stat().st_size,
            "interrupted_failures_preserved": len(failures), "reused_background_shots": len(shots),
            "input_invalidates": ["raw", "coefficients", "background", "shot"],
            "radius_guard_invalidates_background": True,
            "result": {k:result[k] for k in ("f_hz","p1_hz","f_surface_residual","p1_surface_residual")}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True, help="fresh local directory outside sync")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    atomic_json(args.output, check(args.work.resolve()))
