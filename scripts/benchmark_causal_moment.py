#!/usr/bin/env python3
"""Public full-view stress test of native continuous crust-core constructors.

One match-core attempt per source pair and method. No fallback to a restricted
phase view. These are construction counts, not a census of physical stars.
The old campaign used different phase views and is not a comparator here.
"""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from dataclasses import dataclass
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
from statistics import median
import subprocess
import sys
import tempfile
import time


ROOT = Path(__file__).resolve().parents[1]
CATALOG = ROOT / "data/eos_matching_reaudit_20261123/SOURCE_CATALOG_EXPANDED.json"
CATALOG_SHA = "59a30065b31df341b0b0f03c32784fdd64318f1e855f98af78414f0cce9ee085"
METHODS = ("causal_moment", "quintic_P", "quintic_F", "cubic_P", "cubic_F",
           "first_law_constrained_hermite_pressure_bridge")
REGIONS = ("crust", "bridge", "core")
THREAD_LIMITS = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dump(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


@dataclass(frozen=True)
class Source:
    name: str
    path: Path
    density: tuple[float, ...]
    phases: tuple[int, ...]


def sources():
    require(digest(CATALOG) == CATALOG_SHA, "changed source catalog")
    groups = {"crust": [], "core": []}
    identities = {}
    for row in json.loads(CATALOG.read_bytes())["sources"]:
        if row["private"] or not row["available"]:
            continue
        key = row["source_id"]
        path = ROOT / row["internal_path"]
        hashes = {f: digest(path / f) for f in ("eos_data.nml", "eos_data.csv")}
        require(key not in identities and hashes == row["full_selected_sha256"], key)
        with (path / "eos_data.csv").open(newline="") as stream:
            data = list(csv.DictReader(stream))
        require(len(data) == row["full_selected_rows"], key)
        labels = tuple(int(r["Iphase"]) for r in data)
        groups[row["role"]].append(Source(key, path, tuple(float(r["nb"]) for r in data), labels))
        identities[key] = dict(full_selected_sha256=hashes, rows=len(data),
                               phase_labels=sorted(set(labels)))
    for role, size in (("crust", 69), ("core", 31)):
        require(len(groups[role]) == size, role)
        groups[role].sort(key=lambda x: x.name)
    return groups, identities


def call(exe, operation, *args):
    start = time.perf_counter()
    result = subprocess.run([exe, operation, *args], text=True, capture_output=True,
                            timeout=180, env={**os.environ, **THREAD_LIMITS})
    seconds = time.perf_counter() - start
    try:
        payload = json.loads(result.stdout)
    except ValueError as exc:
        raise RuntimeError((result.returncode, result.stderr[-400:], result.stdout[-400:])) from exc
    require(payload.get("operation") == operation, payload)
    if result.returncode == 0:
        require(payload.get("status") == "ok", payload)
    else:
        require(result.returncode == 3 and operation == "match-core"
                and payload.get("status") == "error" and payload.get("message")
                and payload["message"] != "unknown matching method", payload)
    return payload, seconds


def profile_check(report):
    """Check both linear-profile constraints directly from the public receipt."""
    profile = report["moment_profile"]
    u, g = profile["u"], profile["g"]
    require(len(u) == len(g) >= 2 and u[0] == 0 and u[-1] == 1
            and all(math.isfinite(x) and x > 0 for x in g)
            and all(a < b for a, b in zip(u, u[1:])), profile)
    area = math.fsum((b-a)*(l+r)/2 for a, b, l, r in zip(u, u[1:], g, g[1:]))
    require(abs(area-1) < 1e-9, ("invalid profile area", area))
    moment = math.fsum((b-a)*((1-a)*(2*l+r)+(1-b)*(l+2*r))/6
                       for a, b, l, r in zip(u, u[1:], g, g[1:]))
    m1, m2 = report["mu1"], report["mu2"]
    q1, q2 = report["n1"]/m1, report["n2"]/m2
    span = (m2-m1)*(m1+m2)/2
    delta = report["P2"] - report["P1"]
    error = abs(span*(q1+(q2-q1)*moment)-delta)/max(1., abs(delta))
    require(error < 5e-9 and q2 > q1 > 0 and m2 > m1 > 0, ("invalid pressure integral", error))
    lo, hi = profile["cs2_lower"], profile["cs2_upper"]
    require(0 < lo <= hi <= 1 and lo-1e-12 <= report["cs2_min"]
            <= report["cs2_max"] <= hi+1e-12, "invalid sound speed bounds")
    # A shape diagnostic only. A maximum over breakpoints need not be
    # the true maximum between them. The analytic enclosure is separate.
    accum = 0.
    speeds = []
    for j, point in enumerate(u):
        if j:
            accum += (point-u[j-1])*(g[j-1]+g[j])/2
        ratio = q1+(q2-q1)*accum
        speeds.append(ratio/(ratio+(m1*m1+2*span*point)*(q2-q1)*g[j]/span))
    require(all(lo-1e-12 <= s <= hi+1e-12 for s in speeds), "breakpoint speed")
    scale = max(report["cs2_source_left"], report["cs2_source_right"])
    return dict(area_error=abs(area-1), pressure_error=error, cs2_lower=lo, cs2_upper=hi,
                cut_max_over_endpoint=max(speeds)/scale,
                cut_min=min(speeds), cut_max=max(speeds))


def trial(args, job):
    crust, core, method = job
    row = dict(crust=crust.name, core=core.name, method=method)
    with tempfile.TemporaryDirectory(prefix="moment-") as tmp:
        path = Path(tmp)
        bounds = args.density_window
        flags = () if bounds is None else ("--density-window", *map(repr, bounds))
        report, seconds = call(args.native_exe, "match-core", crust.path, core.path,
                               path, method, str(args.n_bridge), "true", *flags)
        require(report["density_window_fm3"] == bounds, row)
        total, seen = report["window_pairs_total"], report["window_pairs_examined"]
        full = (len(crust.density)-2)*(len(core.density)-2)
        exhausted = report["window_search_exhausted"]
        require(type(exhausted) is bool and total in (0, full) and 0 <= seen <= total, row)
        filtered = report["window_density_filtered"]
        require(type(filtered) is int and 0 <= filtered <= seen
                and (bounds is not None or filtered == 0), row)
        retry = report["window_export_rejected"]
        require(type(retry) is int and 0 <= retry <= report["window_candidates_rejected"]
                <= report["window_candidates_constructed"] <= seen-filtered
                and (method == "causal_moment" or retry == 0), row)
        row.update(examined=seen, density_filtered=filtered, export_rejected=retry,
                   constructed=report["window_candidates_constructed"])
        if report["status"] == "error":
            require(not exhausted or seen == total == full, row)
            row.update(status="exhausted" if exhausted else "source_rejected" if not total
                       else "candidate_rejected", detail=report["message"])
            return row, seconds

        require(not exhausted and total == full and seen > 0 and report["method"] == method
                and report["n_bridge"] == args.n_bridge and report["is_exact_maxwell"] is False
                and report["dm_mass_gauge_meV"] == 0, row)
        i, j = report["i1"], report["i2"]
        require(bounds is None or bounds[0] <= report["n1"] < report["n2"] <= bounds[1], row)
        require(2 <= i < len(crust.phases) and 0 <= j <= len(core.phases)-3
                and report["n1"] == crust.density[i] and report["n2"] == core.density[j], row)
        low, high = crust.phases[:i+1], core.phases[j:]
        phase = report["bridge_phase_id"]
        expected = low + (phase,)*args.n_bridge + high
        require(phase not in crust.phases and phase not in core.phases
                and report["output_phase_ids"] == list(expected)
                and report["n"] == len(expected), row)
        with (path / "eos_data.csv").open(newline="") as stream:
            require(tuple(int(r["Iphase"]) for r in csv.DictReader(stream)) == expected, row)
        residual = report["first_law_relative_residual"]
        jump = max(abs(report[f"cs2_{side}"] - report[f"cs2_source_{side}"])
                   for side in ("left", "right"))
        require(0 <= residual <= 5e-9 and math.isfinite(jump)
                and 0 < report["cs2_min"] <= report["cs2_max"] <= 1, row)
        row.update(status="constructed", mode=report["spline_mode"], i1=i, i2=j,
                   n1=report["n1"], n2=report["n2"], residual=residual,
                   max_endpoint_cs2_mismatch=jump,
                   phase_boundary_retained=len(set(low)) > 1 or len(set(high)) > 1)
        if method == "causal_moment":
            require(jump < 1e-9, ("endpoint mismatch", row))
            row.update(profile_check(report))

        for side, size in zip(REGIONS, (i, args.n_bridge+1, len(high)-1), strict=True):
            audit = report["cell_audit"][side]
            values = [audit[k] for k in ("total", "violations", "unresolved", "first_bad_index")]
            count, bad, unresolved, first = values
            require(all(type(k) is int for k in values) and count == size
                    and bad >= 0 and unresolved >= 0 and bad+unresolved <= size, (row, audit))
            row[side+"_violations"] = bad
            row[side+"_unresolved"] = unresolved
            row[side+"_first_bad_index"] = first

        receipt = path / "verify.json"
        check, _ = call(args.native_exe, "verify-csv", path, receipt)
        stored = json.loads(receipt.read_bytes())
        require(check["overall"] in ("PASS", "FAIL")
                and stored["overall"]["status"] == check["overall"]
                and stored["overall"]["pass"] is (check["overall"] == "PASS")
                and check.get("failed_checks", "") == stored["failed_checks"], row)
        row.update(verify=check["overall"], detail=stored["failed_checks"],
                   csv_sha256=digest(path / "eos_data.csv"), nml_sha256=digest(path / "eos_data.nml"))
        row["all_cells_resolved"] = not any(row[r+"_"+k] for r in REGIONS
                                            for k in ("violations", "unresolved"))
        return row, seconds


def summarize(rows):
    built = [r for r in rows if r["status"] == "constructed"]
    clean = [r for r in built if r["all_cells_resolved"] and r["verify"] == "PASS"]
    return dict(attempts=len(rows), export_rejections=sum(r["export_rejected"] for r in rows),
                constructed_after_export_rejection=sum(r["export_rejected"] > 0 for r in built),
                outcomes=Counter(r["status"] for r in rows),
                modes=Counter(r["mode"] for r in built), verify=Counter(r["verify"] for r in built),
                with_violations={s: sum(r[s+"_violations"] > 0 for r in built) for s in REGIONS},
                with_unresolved={s: sum(r[s+"_unresolved"] > 0 for r in built) for s in REGIONS},
                all_cells_resolved=sum(r["all_cells_resolved"] for r in built),
                resolved_and_verified=len(clean),
                resolved_verified_single_phase_per_side=sum(not r["phase_boundary_retained"] for r in clean),
                cut_overshoot_count=sum(r["cut_max_over_endpoint"] > 1+1e-9 for r in built)
                    if built and "cut_max_over_endpoint" in built[0] else None,
                maxima={k: max((r[k] for r in built if k in r), default=None) for k in
                        ("residual", "max_endpoint_cs2_mismatch", "area_error", "pressure_error",
                         "cut_max_over_endpoint")})


def run(args, out):
    groups, identities = sources()
    jobs = list(itertools.product(groups["crust"], groups["core"], args.methods))
    binary = digest(args.native_exe)
    started = time.perf_counter()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        pairs = list(pool.map(lambda job: trial(args, job), jobs))
    elapsed = time.perf_counter()-started
    require(digest(args.native_exe) == binary and sources()[1] == identities, "input drift")
    rows = [row for row, _ in pairs]
    names = list(dict.fromkeys(k for row in rows for k in row))
    ledger = out / "events.csv"
    with ledger.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, names, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    report, timings = {}, {}
    for method in args.methods:
        trials = [(row, t) for row, t in pairs if row["method"] == method]
        report[method] = summarize([row for row, _ in trials])
        times = [t for _, t in trials]
        timings[method] = dict(match_core_median_s=median(times), match_core_total_s=sum(times))
    dump(out / "sources.json", identities)
    dump(out / "summary.json", dict(
        schema="ns_cowling.public_full_view_matching.v1", catalog_sha256=CATALOG_SHA,
        executable_sha256=binary, script_sha256=digest(Path(__file__)), n_bridge=args.n_bridge,
        density_window_fm3=args.density_window,
        source_count=dict(crust=69, core=31), full_view_only=True, methods=report,
        events_sha256=digest(ledger), sources_sha256=digest(out / "sources.json"),
        scope="Native construction and verify-csv on full selected public inputs. "
              "No CompOSE round trip, inherited phase interpolation, or stellar certification."))
    dump(out / "timing.json", dict(elapsed_s=elapsed, workers=args.workers, methods=timings,
                                   thread_limits=THREAD_LIMITS))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--native-exe", type=Path)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--n-bridge", type=int, default=40)
    parser.add_argument("--density-window", type=float, nargs=2, metavar=("LO", "HI"))
    parser.add_argument("--methods", nargs="+", choices=METHODS, default=list(METHODS[:2]))
    args = parser.parse_args()
    if args.density_window is not None:
        lo, hi = args.density_window
        if not 0 < lo < hi < math.inf:
            parser.error("require finite positive ordered density bounds in fm^-3")
    if args.workers < 1 or args.n_bridge < 8 or len(set(args.methods)) != len(args.methods):
        parser.error("require positive workers, at least eight bridge points and unique methods")
    if args.output.exists() or args.output.is_symlink():
        parser.error("output must be a new directory")
    if args.native_exe is None:
        sys.path.insert(0, str(ROOT / "python_frontend"))
        from compose_eos.native import executable
        args.native_exe = executable()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        staging = Path(tmp) / "results"
        staging.mkdir()
        report = run(args, staging)
        staging.rename(args.output)
    print(json.dumps(report, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
