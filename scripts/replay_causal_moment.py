#!/usr/bin/env python3
"""Replay all fully resolved, verifier-passing moment tables through CompOSE."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import sys
import tempfile

import numpy as np

from benchmark_causal_moment import ROOT, CATALOG_SHA, digest, dump, require, sources

sys.path.insert(0, str(ROOT / "python_frontend"))
from compose_eos import EOSData, check_consistency, match_crust_core, read_compose, write_compose


def replay(inputs, summary, row):
    key = row["crust"], row["core"]
    fields = ("nb", "Q1", "Q2", "Q3", "Q4", "Q5", "Q6", "Q7", "Iphase")
    table, info = match_crust_core(
        *(inputs[k] for k in key), method="causal_moment", n_bridge=summary["n_bridge"],
        density_window_fm3=summary["density_window_fm3"], require_causal_cells=True,
        drop_composition=True)
    require(not info["diagnostic_only"] and all(info[k] == int(row[k]) for k in ("i1", "i2")), key)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "compose"
        write_compose(path, table)
        reread = read_compose(path)
        hashes = {f.name: digest(f) for f in sorted(path.glob("eos.*")) if f.is_file()}
    require({"eos.thermo", "eos.nb", "eos.compo", "eos.t", "eos.yq"} <= hashes.keys(), key)
    for attr in ("mn", "mp", "Il", "temperature_mev", "charge_fraction_grid", "composition_available",
                 "composition_file_present", *fields):
        require(np.array_equal(getattr(table, attr), getattr(reread, attr)), (key, attr))
    require(check_consistency(reread)["overall"]["pass_"], key)
    # Independent difference test on the readback. Reuse no native cell counts.
    mu = reread.mub if reread.Il == 1 else reread.mub + reread.charge_fraction_grid*reread.muq
    n, m, p = (np.asarray(arr, dtype=np.longdouble) for arr in (reread.nb, mu, reread.p))
    q = n/m
    area = np.diff(m)*(m[1:]+m[:-1])/2
    require(np.all(np.diff(n) > 0) and np.all(area > 0) and np.all(area*q[:-1] < np.diff(p))
            and np.all(np.diff(p) < area*q[1:]), key)
    return dict(crust=key[0], core=key[1], i1=info["i1"], i2=info["i2"], cells=table.n-1,
                compose_sha256=hashes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.output.exists() or args.output.is_symlink() or args.workers < 1:
        parser.error("require a fresh output path and positive worker count")
    summary = json.loads((args.campaign / "summary.json").read_bytes())
    events = args.campaign / "events.csv"
    groups, identities = sources()
    require(summary["catalog_sha256"] == CATALOG_SHA and digest(events) == summary["events_sha256"]
            and identities == json.loads((args.campaign / "sources.json").read_bytes()), "input drift")
    inputs = {s.name: EOSData.from_internal_directory(s.path, source_dir=str(s.path))
              for group in groups.values() for s in group}
    with events.open(newline="") as stream:
        rows = [row for row in csv.DictReader(stream) if row["method"] == "causal_moment"
                and row["status"] == "constructed" and row["all_cells_resolved"] == "True"
                and row["verify"] == "PASS"]
    require(len({(r["crust"], r["core"]) for r in rows}) == len(rows)
            == summary["methods"]["causal_moment"]["resolved_and_verified"] > 0, "cohort size")
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        cases = list(pool.map(lambda row: replay(inputs, summary, row), rows))
    require(identities == sources()[1] and digest(events) == summary["events_sha256"], "input drift")
    result = dict(tables=len(cases), cells=sum(r["cells"] for r in cases),
                  events_sha256=digest(events), script_sha256=digest(Path(__file__)),
                  longdouble_bits=int(np.finfo(np.longdouble).nmant)+1)
    print(json.dumps(result, sort_keys=True))
    dump(args.output, dict(**result, cases=cases))


if __name__ == "__main__":
    main()
