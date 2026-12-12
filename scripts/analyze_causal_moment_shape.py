#!/usr/bin/env python3
"""Quantify stiffness required by each window and attained by the fitted profile.

An offline diagnostic. No admission decision or endpoint search uses these data.
"""
from __future__ import annotations

import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import math
from pathlib import Path
import json
from statistics import median
import sys
import tempfile

from benchmark_causal_moment import ROOT, CATALOG_SHA, call, digest, dump, require, sources


def necessary_peak(n1, n2, mu1, mu2, dp):
    """Lower bound from integrating the two extremal constant-speed curves."""
    ell = math.log1p((mu2-mu1)/mu1)
    lower = ell / math.log1p((n2-n1)/n1)
    upper = 1.
    require(0 < lower < upper, "invalid endpoint speed bound")

    def feasible(s):
        r = 1 + 1/s
        return n1*mu1*math.expm1(r*ell)/r <= dp <= -n2*mu2*math.expm1(-r*ell)/r

    require(feasible(upper), "invalid pressure work")
    for _ in range(64):
        mid = (lower+upper)/2
        if feasible(mid):
            upper = mid
        else:
            lower = mid
    return lower


def roots(a, b, c):
    """Real stationary points of a quadratic, including the linear limit."""
    if a == 0:
        return [] if b == 0 else [-c/b]
    det = b*b-4*a*c
    if det < 0:
        return []
    q = -.5*(b + math.copysign(math.sqrt(det), b))
    return [q/a, c/q] if q else [0.]


def extrema(n1, n2, mu1, mu2, profile):
    """Evaluate both ends and all stationary points of each rational piece."""
    span = (mu2-mu1)*(mu2+mu1)/2
    base = n1/mu1
    delta = n2/mu2 - base
    u, g = profile["u"], profile["g"]
    samples = []
    for left, right, gl, gr in zip(u, u[1:], g, g[1:]):
        width = right-left
        x, k = mu1**2+2*span*left, span*width
        d, e = width*delta*gl, width*delta*(gr-gl)
        # q(t) = base + d t + e t^2 / 2 and mu^2(t) = x + 2 k t.
        # Differentiate mu^2 q'/q. Its cubic terms cancel.
        stationary = roots(e*(k*d-x*e/2), e*(4*k*base-x*d), (2*k*d+x*e)*base-x*d*d)

        def speed(t):
            q = base+t*(d+t*e/2)
            return q/(q+(x+2*k*t)*delta*((1-t)*gl+t*gr)/span)

        local = [speed(t) for t in (0., 1., *stationary) if 0 <= t <= 1]
        # Independent mesh sanity check; never use the mesh as an extremum.
        require(all(min(local)-1e-11 <= speed(i/32) <= max(local)+1e-11 for i in range(1, 32)),
                "stationary point missed")
        samples.extend(local)
        base += (gl+gr)*width*delta/2
    return min(samples), max(samples)


def trial(exe, inputs, summary, row):
    key = row["crust"], row["core"]
    bounds = summary["density_window_fm3"]
    flags = () if bounds is None else ("--density-window", *map(repr, bounds))
    with tempfile.TemporaryDirectory() as tmp:
        report, _ = call(exe, "match-core", *(inputs[k].path for k in key), tmp,
                         "causal_moment", str(summary["n_bridge"]), "true", *flags)
        require(report["status"] == "ok" and all(report[k] == int(row[k]) for k in ("i1", "i2"))
                and digest(Path(tmp)/"eos_data.csv") == row["csv_sha256"]
                and digest(Path(tmp)/"eos_data.nml") == row["nml_sha256"], key)
    endpoints = [report[k] for k in ("n1", "n2", "mu1", "mu2")]
    outer = max(report["cs2_source_left"], report["cs2_source_right"])
    bound = max(outer, necessary_peak(*endpoints, report["P2"]-report["P1"]))
    lo, peak = extrema(*endpoints, report["moment_profile"])
    require(0 < lo <= peak < 1 and bound <= peak+1e-10 and peak+1e-10 >= float(row["cut_max"])
            and peak <= float(row["cs2_upper"])+1e-10 and lo >= float(row["cs2_lower"])-1e-10, key)
    return dict(crust=key[0], core=key[1], i1=report["i1"], i2=report["i2"],
                verified_resolved=row["verify"] == "PASS" and row["all_cells_resolved"] == "True",
                largest_endpoint=outer, necessary_lower=bound, minimum=lo, peak=peak,
                lower_over_endpoint=bound/outer, peak_over_endpoint=peak/outer,
                peak_over_lower=peak/bound)


def summarize(rows):
    return dict(count=len(rows),
                forced_above_endpoint=sum(r["lower_over_endpoint"] > 1+1e-8 for r in rows),
                observed_above_endpoint=sum(r["peak_over_endpoint"] > 1+1e-8 for r in rows),
                interior_above_twice_lower=sum(r["peak_over_lower"] > 2 for r in rows),
                medians={k: median(r[k] for r in rows) for k in
                         ("lower_over_endpoint", "peak_over_endpoint", "peak_over_lower")},
                maxima={k: max(r[k] for r in rows) for k in ("peak", "peak_over_endpoint", "peak_over_lower")})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists() or args.output.is_symlink() or args.workers < 1:
        parser.error("require a fresh directory and positive worker count")
    sys.path.insert(0, str(ROOT/"python_frontend"))
    from compose_eos.native import executable
    exe = executable()
    summary = json.loads((args.campaign/"summary.json").read_bytes())
    events = args.campaign/"events.csv"
    groups, identities = sources()
    inputs = {s.name: s for group in groups.values() for s in group}
    require(digest(events) == summary["events_sha256"] and summary["catalog_sha256"] == CATALOG_SHA
            and identities == json.loads((args.campaign/"sources.json").read_bytes()), "changed input")
    with events.open(newline="") as stream:
        rows = [row for row in csv.DictReader(stream) if row["method"] == "causal_moment"
                and row["status"] == "constructed"]
    require(len(rows) == summary["methods"]["causal_moment"]["outcomes"]["constructed"], "cohort size")
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        results = list(pool.map(lambda row: trial(exe, inputs, summary, row), rows))
    require(identities == sources()[1] and digest(events) == summary["events_sha256"], "input drift")
    checks = dict(all_tables=summarize(results),
                  verified_resolved=summarize([r for r in results if r["verified_resolved"]]))
    args.output.mkdir()
    ledger = args.output/"extrema.csv"
    with ledger.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    dump(args.output/"statistics.json", dict(**checks, events_sha256=digest(events),
         extrema_sha256=digest(ledger), script_sha256=digest(Path(__file__)), binary_sha256=digest(exe)))
    print(json.dumps(checks, sort_keys=True))


if __name__ == "__main__":
    main()
