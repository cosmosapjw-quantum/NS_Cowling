#!/usr/bin/env python3
"""Replay the public full-view campaign for the peak-bounded construction.

The comparator is a frozen run. Only equal source and target indices enter
paired peak statistics. No prior failures or rejected source rows are hidden.
"""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import itertools
import json
import math
from pathlib import Path
from statistics import median
import sys
import tempfile

from analyze_causal_moment_shape import necessary_peak, roots
from benchmark_causal_moment import ROOT, CATALOG_SHA, call, digest, dump, require, sources

sys.path.insert(0, str(ROOT/"python_frontend"))
from compose_eos.api import _validate_moment_profile
from compose_eos.native import executable

BASE = ROOT/"data/causal_moment_20261212"
PINS = {
    "restricted": ("265fe43518dc7956426512062be602322a6d36565f59fa144b725b3ff90338d2",
                   "3d4abd4075dfb5a939ba34491c35be5861b3d887c0bfb0ab88a330e653aafbe9"),
    "unrestricted": ("127e869d1103dea39e081d42009d1c406298754271776d630b4193f23bf1f63b",
                     "4c99cf399de72c0ee9d7532fcb18f5ec7f21d1677dc7b7688abc0737fbc0629c"),
}


def check_peak(report):
    """All quadratic critical points, endpoint slopes, integral and mesh check."""
    _validate_moment_profile(report)
    p = report["moment_profile"]
    a, u, g = p["power"], p["u"], p["g"]
    n1, n2, m1, m2 = (report[k] for k in ("n1", "n2", "mu1", "mu2"))
    floor = max(necessary_peak(n1, n2, m1, m2, report["P2"]-report["P1"]),
                report["cs2_source_left"], report["cs2_source_right"])
    ell = math.log1p((m2-m1)/m1)
    r = a+1
    length = m1*math.expm1(r*ell)/r
    delta = n2*math.exp(-a*ell)-n1
    speeds = []
    b = n1
    for low, high, left, right in zip(u, u[1:], g, g[1:]):
        h = high-low
        z = (m1/length+r*low)/h
        d, e = h*delta*left, h*delta*(right-left)
        points = roots(.5*e*(r*d-z*e), e*(2*r*b-z*d), (r*d+z*e)*b-z*d*d)

        def speed(t):
            q = b+t*(d+t*e/2)
            return 1/(a+(z+r*t)*h*delta*((1-t)*left+t*right)/q)

        part = [speed(t) for t in (0., 1., *points) if 0 <= t <= 1]
        require(all(min(part)-1e-11 <= speed(j/64) <= max(part)+1e-11 for j in range(1, 64)),
                "stationary-point check")
        speeds.extend(part)
        b += h*delta*(left+right)/2
    peak = max(speeds)
    require(0 < min(speeds) and p["cs2_lower"]-1e-11 <= min(speeds)
            and peak <= p["cs2_upper"]+1e-11 and peak >= floor-1e-11
            and peak/floor <= 1.01+1e-9 and peak < 1, "peak outside advertised limits")
    return dict(floor=floor, cap=p["peak_cap"], minimum=min(speeds), peak=peak,
                peak_ratio=peak/floor, residual=report["first_law_relative_residual"])


def trial(exe, bounds, old, peaks, pair):
    crust, core = pair
    key = crust.name, core.name
    ref = old[key]
    result = dict(crust=key[0], core=key[1], previous=ref["status"])
    flags = () if not bounds else ("--density-window", *map(str, bounds))
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp)
        report, _ = call(exe, "match-core", crust.path, core.path, target, "capped_moment",
                         "40", "true", *flags)
        require(report["density_window_fm3"] == bounds, key)
        result["export_rejections"] = report["window_export_rejected"]
        if report["status"] != "ok":
            exhausted = report["window_search_exhausted"]
            require(exhausted or report["window_pairs_total"] == 0, (key, report["message"]))
            require(not exhausted or report["window_pairs_total"] == report["window_pairs_examined"], key)
            result.update(status="exhausted" if exhausted else "source_rejected", detail=report["message"])
            return result
        i, j = report["i1"], report["i2"]
        require(report["method"] == "capped_moment" and report["n_bridge"] == 40
                and report["n1"] == crust.density[i] and report["n2"] == core.density[j]
                and (not bounds or bounds[0] <= report["n1"] < report["n2"] <= bounds[1])
                and report["first_law_relative_residual"] <= 5.e-9, key)
        labels = crust.phases[:i+1]+(report["bridge_phase_id"],)*40+core.phases[j:]
        cells = report["cell_audit"]
        require(report["output_phase_ids"] == list(labels)
                and report["n"] == len(labels)
                and cells["bridge"]["first_bad_index"] == -1
                and cells["bridge"]["total"] == 41
                and cells["crust"]["total"] == i and cells["core"]["total"] == len(core.phases)-1-j,
                key)
        with (target/"eos_data.csv").open(newline="") as stream:
            require(tuple(int(r["Iphase"]) for r in csv.DictReader(stream)) == labels, key)
        verify, _ = call(exe, "verify-csv", target, target/"check.json")
        stored = json.loads((target/"check.json").read_bytes())
        require(verify["overall"] == stored["overall"]["status"] in ("PASS", "FAIL"), key)
        clean = verify["overall"] == "PASS" and all(
            item["violations"] == item["unresolved"] == 0 for item in cells.values())
        single = len(set(crust.phases[:i+1])) == len(set(core.phases[j:])) == 1
        result.update(status="constructed", i1=i, i2=j, n1=report["n1"], n2=report["n2"],
                      verified=verify["overall"], detail=stored["failed_checks"],
                      resolved_verified=clean, one_label_per_side=single,
                      csv_sha256=digest(target/"eos_data.csv"), **check_peak(report))
        if ref["status"] == "constructed" and (i, j) == (int(ref["i1"]), int(ref["i2"])):
            previous = peaks[key]
            require(math.isclose(result["floor"], float(previous["necessary_lower"]), rel_tol=1e-9),
                    ("different fixed endpoint bound", key))
            result["previous_peak"] = float(previous["peak"])
            result["both_resolved_verified"] = clean and previous["verified_resolved"] == "True"
        return result


def paired(rows):
    if not rows:
        return dict(count=0)
    factors = [r["peak"]/r["previous_peak"] for r in rows]
    return dict(count=len(rows), median_peak_factor=median(factors),
                lower=sum(x < 1-1e-8 for x in factors), higher=sum(x > 1+1e-8 for x in factors),
                within_tolerance=sum(abs(x-1) <= 1e-8 for x in factors),
                largest_factor=max(factors), smallest_factor=min(factors))


def campaign(name, folder, workers):
    exe = executable()
    binary = digest(exe)
    groups, identities = sources()
    previous = BASE/name
    files = previous/"events.csv", previous/"shape/extrema.csv"
    require(tuple(map(digest, files)) == PINS[name] and
            identities == json.loads((previous/"sources.json").read_bytes()), "comparator drift")
    with files[0].open(newline="") as f:
        old = {(r["crust"], r["core"]): r for r in csv.DictReader(f) if r["method"] == "causal_moment"}
    with files[1].open(newline="") as f:
        peaks = {(r["crust"], r["core"]): r for r in csv.DictReader(f)}
    bounds = [.04, .12] if name == "restricted" else None
    with ThreadPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(lambda job: trial(exe, bounds, old, peaks, job),
                             itertools.product(groups["crust"], groups["core"])))
    require(len(rows) == len(old) == 2139 and digest(exe) == binary and sources()[1] == identities,
            "source count or identity drift")
    built = [r for r in rows if r["status"] == "constructed"]
    common = [r for r in built if "previous_peak" in r]
    clean = [r for r in built if r["resolved_verified"]]
    folder.mkdir()
    ledger = folder/"events.csv"
    with ledger.open("w", newline="") as f:
        writer = csv.DictWriter(f, list(dict.fromkeys(k for row in rows for k in row)), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    result = dict(density_window_fm3=bounds, attempts=len(rows), statuses=Counter(r["status"] for r in rows),
                  verify=Counter(r["verified"] for r in built), resolved_verified=len(clean),
                  clean_single_per_side=sum(r["one_label_per_side"] for r in clean),
                  max_first_law_residual=max(r["residual"] for r in built),
                  median_peak_ratio=median(r["peak_ratio"] for r in built),
                  max_peak_ratio=max(r["peak_ratio"] for r in built),
                  same_indices=paired(common), same_indices_clean=paired(
                      [r for r in common if r["both_resolved_verified"]]))
    dump(folder/"summary.json", dict(**result, binary_sha256=binary, catalog_sha256=CATALOG_SHA,
         previous_sha256=PINS[name], events_sha256=digest(ledger), script_sha256=digest(Path(__file__))))
    print(name, result, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    if args.workers < 1 or args.output.exists() or args.output.is_symlink():
        parser.error("need positive worker count and a new output directory")
    args.output.mkdir(parents=True)
    for scope in PINS:
        campaign(scope, args.output/scope, args.workers)
