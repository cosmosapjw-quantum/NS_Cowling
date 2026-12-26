"""Paired direct-v3 replay. Archived pc and brackets select roots, not a blind search."""
import argparse
import csv
import hashlib
import json
import math
import os
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT / "data/eos_direct_provider_v3/final_cohort/direct_v3_spectrum_234.csv"
TABLES = ROOT / "data/eos_original_normalized"
HALF_WIDTH = 0.001


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def counts(path):
    keys = ("v_over_r2", "w_over_r3")
    previous = dict.fromkeys(keys, 0)
    changes = dict.fromkeys(keys, 0)
    with path.open() as f:
        for row in csv.DictReader(f):
            for key in keys:
                x = float(row[key])
                if not math.isfinite(x):
                    raise ValueError("non-finite profile")
                if x:
                    changes[key] += previous[key] * x < 0
                    previous[key] = x
    return changes


def replay(row, before, after, scratch):
    name = row["name"]
    table = TABLES / (name + ".csv")
    with table.open() as f:
        cut = float(next(csv.DictReader(f))["pressure_pa"])
    centers = [float(row[m + "_v3_hz"]) for m in ("f", "p1")]
    tag = sha(table)
    d = Path(tempfile.mkdtemp(dir=scratch, prefix=name + "-"))
    cfg = f"""&precision
table_path='{str(table).replace("'", "''")}',method='dopri',shooting='matched',
match_index=72,split_index=69,alpha=0,pc_pa={row['pc_pa']},p_cut_pa={cut},r0_m=10,
target_mass_kg=0,rtol=1e-9,mode_rtol=1e-9,step_cap=0.05,mass_rtol=1e-10,
frequency_lo={centers[0]-HALF_WIDTH},{centers[1]-HALF_WIDTH},
frequency_hi={centers[0]+HALF_WIDTH},{centers[1]+HALF_WIDTH},
root_atol_hz=1e-8,residual_tol=1e-6,nmode=2,
"""

    def run(label, task, args=""):
        nml = label + ".nml"
        (d / nml).write_text(cfg + f"task='{task}',{args}\n/\n")
        exe = before if label == "direct" else after
        with (d / (label + ".log")).open("w") as log:
            subprocess.run([exe, nml, label], check=True, stdout=log,
                           stderr=subprocess.STDOUT, cwd=d, timeout=150)

    run("direct", "spectrum")
    opt = f"table_tag='{tag}'"
    run("interp", "coefficients", opt)
    opt += ",coefficient_path='interp.coeff'"
    run("bg", "star", opt)
    run("modes", "spectrum", opt + ",background_path='bg.star'")
    data = json.loads((d / "modes.json").read_bytes())
    if data.get("status") != "ok" or data != json.loads((d / "direct.json").read_bytes()) or (d / "modes_background.csv").exists():
        raise ValueError(f"{name}: changed result or duplicate background")
    if not all(math.isfinite(x) for x in data.values() if isinstance(x, float)):
        raise ValueError(f"{name}: nonfinite output")
    hashes = []
    nodes = {}
    for mode, m in enumerate(("f", "p1"), 1):
        nodes[m] = {}
        for side in ("inner", "outer"):
            suffix = f"_mode{mode}_{side}.csv"
            nodes[m][side] = counts(d / ("modes" + suffix))
            hashes.append(("modes", suffix))
    hashes.append(("bg", "_background.csv"))
    digest = hashlib.sha256()
    for label, suffix in hashes:
        h = sha(d / (label + suffix))
        if sha(d / ("direct" + suffix)) != h:
            raise ValueError(f"{name}: profile differs {suffix}")
        digest.update(bytes.fromhex(h))
    out = dict(name=name, table_sha256=tag, profiles_sha256=digest.hexdigest(),
               intervals=data["admitted_eos_intervals"], nodes_equal=nodes == json.loads(row["node_counts_json"]),
               radius_delta_m=data["radius_m"]-float(row["radius_m"]),
               mass_relative_delta=data["mass_kg"]/float(row["mass_kg"])-1,
               background_bytes=(d / "bg_background.csv").stat().st_size)
    for m, center in zip(("f", "p1"), centers):
        out[m + "_delta_hz"] = data[m + "_hz"] - center
        for suffix in ("_hz", "_residual", "_surface_residual"):
            out[m + suffix] = data[m + suffix]
    if (abs(out["mass_relative_delta"]) > 1e-9 or abs(out["radius_delta_m"]) > 1e-5
            or any(abs(out[m+"_surface_residual"]) > 1e-12 or abs(out[m+"_residual"]) > 1e-6
                   for m in ("f","p1"))):
        raise ValueError(f"{name}: residual or structure mismatch {out}")
    if not out["nodes_equal"] or any(abs(out[m+"_delta_hz"]) > 1e-5 for m in ("f","p1")):
        raise ValueError(f"{name}: reference mismatch {out} {nodes}")
    shutil.rmtree(d)  # only this invocation's disposable successful comparison
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--baseline", required=True, type=Path)
    p.add_argument("--candidate", required=True, type=Path)
    p.add_argument("--scratch", required=True, type=Path)
    p.add_argument("--jobs", default=1, type=int)
    p.add_argument("--limit", type=int)
    args = p.parse_args()
    with REFERENCE.open() as f:
        rows = list(csv.DictReader(f))
    if len(rows) != 234 or {r["name"] for r in rows} != {p.stem for p in TABLES.glob("*.csv")}:
        raise ValueError("cohort mismatch")
    args.scratch.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        def check(row):
            try:
                return replay(row, args.baseline.resolve(), args.candidate.resolve(), args.scratch)
            except Exception as exc:
                return {"name": row["name"], "error": str(exc)}
        failed = 0
        for result in pool.map(check, rows[:args.limit]):
            failed += "error" in result
            print(json.dumps(result, sort_keys=True, allow_nan=False), flush=True)
        if failed:
            raise SystemExit(f"{failed} failed replays, see ledger and scratch")


if __name__ == "__main__":
    main()
