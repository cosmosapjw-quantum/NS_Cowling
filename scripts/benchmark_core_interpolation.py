"""Compare a fresh native resolution ladder with archived off-grid solves."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import platform
import subprocess

import numpy as np

from compose_eos import interpolate_core
from compose_eos.generation_dispatch import CORE_IDS, run_generation
from compose_eos.native_generation import file_sha

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "data/native_dense_interpolation_20261118/core"
COUNTS = (65, 129, 257, 513)
LIMITS = {"pressure": 1e-4, "epsilon": 1e-4, "mu": 1e-4, "chi": 1e-2}


def read_rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def reference(directory, request, count):
    states = read_rows(directory / "states.csv")
    sound = read_rows(directory / "sound_speed.csv")
    ns = np.array([float(r["n_b"]) for r in states])
    # APR adds two nonuniform endpoints. Index the intended grid by density.
    grid = np.geomspace(request["n_min"], request["n_max"], count)[1:-1:2 if count == 1025 else 1]
    ids = [int(np.argmin(abs(ns - x))) for x in grid]
    if len(set(ids)) != len(grid) or not np.allclose(ns[ids], grid, rtol=5e-13, atol=0):
        raise ValueError("incomplete off-grid reference")
    method = "fd" if request["model"] in ("GM_GM1", "BBB_BHF2") else "analytic"
    fields = {"pressure": "pressure", "mu": "mu_n", "epsilon": "epsilon"}
    targets = {k: np.array([float(states[i][f]) for i in ids]) for k, f in fields.items()}
    response = []
    for i in ids:
        row = sound[i]
        if float(row["n_b"]) != ns[i]:
            raise ValueError("unaligned derivative reference")
        response.append(float(row["cs2_over_c2_" + method])
                        if row[method + "_status"] == "ok" else np.nan)
    targets["chi"] = np.array(response)
    return ns[ids], targets, method


def stats(y, truth):
    mask = np.isfinite(truth)
    if not mask.any() or not np.isfinite(y).all() or np.any(truth[mask] <= 0):
        raise ValueError("unsupported comparison")
    delta = abs(y[mask] - truth[mask])
    rel = delta / truth[mask]
    return dict(n=int(mask.sum()), rms_rel=float(np.sqrt((rel**2).mean())),
                max_rel=float(rel.max()), max_abs=float(delta.max()))


def benchmark(model, work):
    archive = ARCHIVE / model / model
    dense = interpolate_core(archive)
    req = json.loads((archive / "DISPATCH.json").read_bytes())["request"]
    # Coprime interval counts 383 and 512 avoid a systematic log-midpoint test.
    extra = work / model / "384"
    if not extra.exists() and run_generation(model, extra, root=ROOT, points=384,
                                             n_min=req["n_min"], n_max=req["n_max"]):
        raise RuntimeError(f"reference generation failed for {extra}")
    extra_audit = interpolate_core(extra)
    if extra_audit["model"] != model or extra_audit["binary_sha256"] != dense["binary_sha256"]:
        raise ValueError("wrong independent grid")
    extra_record = json.loads((extra / "DISPATCH.json").read_bytes())
    if extra_record["request"]["points"] != 384:
        raise ValueError("wrong reference size")
    nested, y1, method = reference(archive / "generated", req, 1025)
    offset, y2, _ = reference(extra / "generated", req, 384)
    x = np.concatenate((nested, offset))
    target = {f: np.concatenate((y1[f], y2[f])) for f in y1}
    on_nested = np.arange(len(x)) < len(nested)
    common = np.ones(len(x), dtype=bool)
    runs = {}
    for k in COUNTS:
        path = work / model / str(k)
        if not path.exists() and run_generation(model, path, root=ROOT, points=k,
                                               n_min=req["n_min"], n_max=req["n_max"]):
            raise RuntimeError(f"generation failed for {path}")
        audit = interpolate_core(path)
        record = json.loads((path / "DISPATCH.json").read_bytes())
        if (audit["model"] != model or record["request"]["points"] != k or
                any(record["request"][key] != req[key] for key in ("n_min", "n_max"))):
            raise ValueError("wrong training run")
        cells = audit["cells"]
        knots = np.array([c["n0"] for c in cells] + [cells[-1]["n1"]])
        j = np.searchsorted(knots, x)
        if (j == 0).any() or (j >= len(knots)).any() or np.any(
                np.minimum(x - knots[j - 1], knots[j] - x) <= 5e-13 * x):
            raise ValueError("holdout leakage or support mismatch")
        valid = np.array([cells[i - 1]["status"] == "OK" for i in j])
        common &= valid
        runs[k] = dict(counts=audit["counts"], eligible=int(valid[on_nested].sum()),
                       offset_eligible=int(valid[~on_nested].sum()),
                       rows=len(knots), table_sha256=record["evidence"]["output_sha256"],
                       max_euler_relative=audit["max_euler_relative"])
    for k in COUNTS:
        path = work / model / str(k)
        result = interpolate_core(path, density=x[common])
        if result["binary_sha256"] != dense["binary_sha256"]:
            raise ValueError("native binary drift")
        fields = {f: np.array([r[f] for r in result["states"]]) for f in target}
        for mask, key in [(on_nested, "errors"), (~on_nested, "offset_errors")]:
            runs[k][key] = {f: stats(fields[f][mask[common]], truth[mask & common])
                            for f, truth in target.items()}
        rows = read_rows(path / "generated/states.csv")
        linear = np.interp(x[common], [float(r["n_b"]) for r in rows],
                           [float(r["pressure"]) for r in rows])
        runs[k]["linear_pressure"] = stats(linear[on_nested[common]], target["pressure"][common & on_nested])
        runs[k]["offset_linear_pressure"] = stats(linear[~on_nested[common]],
                                                  target["pressure"][common & ~on_nested])
    return dict(dense_dispatch_sha256=dense["dispatch_sha256"], dense_counts=dense["counts"],
                binary_sha256=dense["binary_sha256"], attempted=len(nested),
                offset_table_sha256=extra_record["evidence"]["output_sha256"],
                offset_attempted=len(offset), offset_common=int(common[~on_nested].sum()),
                common=int(common[on_nested].sum()), sound_reference=method, runs=runs,
                common_n_sha256=hashlib.sha256(x[common].astype("<f8").tobytes()).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workdir", type=Path, help="training runs, reused if present")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    results = {}
    for model in CORE_IDS:
        results[model] = benchmark(model, args.workdir)
        print(model, results[model]["common"], results[model]["dense_counts"], flush=True)
    control = results["GM_GM1"]["runs"]
    gates = {f: bool(control[513]["errors"][f]["rms_rel"] <
                    min(limit, control[65]["errors"][f]["rms_rel"]))
             for f, limit in LIMITS.items()}
    gates["full_control"] = results["GM_GM1"]["common"] == 512
    gates["coverage"] = all(r["common"] >= 0.7 * r["attempted"] for r in results.values())
    gates["offset_control"] = results["GM_GM1"]["offset_common"] == 382 and all(
        control[513]["offset_errors"][f]["rms_rel"] < min(limit, control[65]["offset_errors"][f]["rms_rel"])
        for f, limit in LIMITS.items())
    gates["offset_coverage"] = all(r["offset_common"] >= 0.7 * r["offset_attempted"] for r in results.values())
    payload = dict(models=results, gates=gates, control_rms_limits=LIMITS,
                   python=platform.python_version(), numpy=np.__version__,
                   compiler=subprocess.check_output(["gfortran", "--version"], text=True).splitlines()[0],
                   script_sha256=file_sha(Path(__file__)))
    args.output.write_text(json.dumps(payload, indent=2, allow_nan=False, sort_keys=True) + "\n")
    if not all(gates.values()):
        raise SystemExit(f"regression gate failure: {gates}")


if __name__ == "__main__":
    main()
