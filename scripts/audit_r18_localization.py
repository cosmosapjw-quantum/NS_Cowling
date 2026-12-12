#!/usr/bin/env python3
"""Localize the frozen R16 violations. No change to any EOS or solver inputs."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from hashlib import sha256
import io
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import audit_r16_projection_cohort as r16
from r18_bridge_replay import replay
import verify_r18_localization as independent

SUMMARY_REF = ("858c5d5639e0140e53c6f27b6e504eb261c05b01:"
               "oscillation_release_v1/data/spectrum_summary_234.csv")
COHORT_SHA = "d12e2d738a86b78aaa27790d64e6475185151a50c228744f59646a81a3537e3c"
R16_LEDGER_SHA = "a4947a82c069bc6eb23bca91f695323bdb08c5e6fef7abb5b3d05f845c308de1"
CRUST_SHA = "046c3b0cfa91ee31af0de2233563ee0a433a41e9b39805ca653bb8a93dcf14aa"
NORMALIZED = ROOT / "data/eos_original_normalized"
PROJECTED = ROOT / "data/eos_cowling_adapter_v1"
PARENTS = ROOT / "eos_generator/eos_data_normalized"
ORIGINAL = ROOT / "eos_generator/eos_data"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def canonical_sha(obj):
    return sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def check_pins(pairs):
    require(canonical_sha(pairs) == COHORT_SHA, "R16 cohort identity mismatch")


def check_history():
    raw = subprocess.check_output(["git", "show", SUMMARY_REF], cwd=ROOT)
    require(sha256(raw).hexdigest() == r16.SUMMARY_SHA256, "R16 summary identity")
    rows = sorted(csv.DictReader(io.StringIO(raw.decode())), key=lambda r: r["name"])
    check_pins([[r["name"], r["raw_normalized_eos_sha256"], r["projected_eos_sha256"],
                 r["matching_metadata_sha256"], json.loads(r["original_compose_hashes_json"])]
                for r in rows])


def inputs():
    require(r16.digest(independent.MANIFEST) == independent.MANIFEST_SHA, "preparation manifest")
    require(r16.digest(independent.ARCHIVE) == independent.ARCHIVE_SHA, "matched ZIP")
    entries = sorted(json.loads(independent.MANIFEST.read_bytes())["entries"],
                     key=lambda e: e["directory"])
    names = {e["directory"] for e in entries}
    for directory in (NORMALIZED, PROJECTED):
        require({p.stem for p in directory.glob("*.csv")} == names, f"inventory {directory}")
    pairs = []
    for entry in entries:
        name = entry["directory"]
        pairs.append([name, r16.digest(NORMALIZED / f"{name}.csv"),
                      r16.digest(PROJECTED / f"{name}.csv"),
                      entry["matching_metadata_sha256"], entry["eos_source_hashes"]])
    check_pins(pairs)
    return zip(entries, pairs, strict=True)


def r16_events(name, rows):
    crust, core, method = name.split("__")
    ref = dict(name=name, crust=crust, core=core, matching_method=method)
    columns = ["mu_b_mev", "n_b_fm3", "pressure_mev_fm3", "energy_mev_fm3"]
    reconstruction = r16.reconstruct_projection(*(r16.finite_column(rows, k) for k in columns))
    return [r for r in r16.build_cell_records(ref, rows, reconstruction)
            if r["source_knot_convexity_violation"]]


def labels(line):
    return tuple(map(int, line.split()[:3]))


def indexed(lines):
    result = {labels(line): line for line in lines}
    require(len(result) == len(lines), "duplicate composition index")
    return result


def crust_data(model):
    # Original and generator-normalized eos.compo differ, including the last
    # abundance column. Never substitute one for the other.
    directory = PARENTS / model
    upstream = ORIGINAL / model
    files = ["eos.nb", "eos.thermo", "eos.compo", "eos.pdf"]
    hashes = {k: r16.digest(upstream / k) for k in files}
    for key in files[:2]:
        require(r16.digest(directory / key) == hashes[key], f"{model} original {key}")
    start, end, *grid = (directory / "eos.nb").read_bytes().split()
    header, *rows = (directory / "eos.thermo").read_bytes().splitlines()
    require(len(rows) == len(grid) == int(end)-int(start)+1, f"{model} grid")
    comp = indexed((directory / "eos.compo").read_bytes().splitlines())
    original = indexed((upstream / "eos.compo").read_bytes().splitlines())
    return dict(hashes=hashes, mass=float(header.split()[0]), grid=list(map(float, grid)),
                rows=rows, start=int(start), comp=comp, original=original)


def triple(values):
    return "|".join(map(str, values))


def diagnose_crust(parent, n, p, mu, mass, shift):
    grid = parent["grid"]
    j = grid.index(n[1])
    require(j > 0 and grid[j-1:j+2] == n, "parent grid mismatch")
    rows = parent["rows"][j-1:j+2]
    keys = [labels(t) for t in rows]
    q = [list(map(float, t.split()[3:10])) for t in rows]
    m = parent["mass"]
    require(mass - m == shift, "historical mass shift")
    provider, geometry, phase, a, z = [], [], [], [], []
    for k, key in enumerate(keys):
        require(key[1] == parent["start"] + j+k-1, "parent index")
        raw = parent["original"][key].split()
        comp = parent["comp"][key].split()
        require(len(raw) == len(comp) == 18 and raw[3] == comp[3]
                and list(map(float, raw[15:17])) == list(map(float, comp[15:17])),
                "parent phase or species mismatch")
        phase.append(int(raw[3]))
        a.append(float(raw[15]))
        z.append(float(raw[16]))
        fields = rows[k].split()
        geometry.append(int(fields[11]) if int(fields[10]) == 1 else "")
        require(p[k] == n[k]*q[k][0], "parent pressure")
        # Re-encode in the matched table's Q3 before comparing binary64 mu.
        euler = m*(1 + q[k][5]) + shift + q[k][0]
        require(mu[k] == mass*(1 + (euler/mass - 1)), "Euler replay")
        provider.append(m*(1 + q[k][2]))
    require(provider[0] < provider[1] < provider[2], "parent potential order")
    ratio = (p[2]-p[1])*(provider[1]-provider[0])/((p[1]-p[0])*(provider[2]-provider[1]))
    return dict(parent_row=j+1, parent_i_t=keys[1][0], parent_i_nb=keys[1][1],
                parent_i_yq=keys[1][2], parent_phase=triple(phase), parent_A=triple(a),
                parent_Z=triple(z), parent_geometry=triple(geometry) if any(x != "" for x in geometry) else "",
                parent_compo_row_sha256=sha256(parent["original"][keys[1]]).hexdigest(),
                parent_q3_change_pct=100*(ratio-1),
                mechanism="also_in_parent_q3" if ratio < 1-1e-12 else "euler_sign_flip")


def localize(entry, pins, archive, parents, normalized_hashes):
    name, source_hash, projected_hash, meta_hash, source_hashes = pins
    path = NORMALIZED / f"{name}.csv"
    rows = r16.read_table(path)
    projected = r16.read_table(PROJECTED / path.name)
    prefix = f"matched_eos_v3_2/{name}/"
    raw = archive.read(prefix + "MATCHING_METADATA.json")
    require(sha256(raw).hexdigest() == meta_hash, f"{name} metadata")
    meta = json.loads(raw)
    crust, core, method = name.split("__")
    for kind in ("crust", "core"):
        model = meta[kind]
        hashes = meta["source_hashes"][kind]
        if model not in normalized_hashes:
            normalized_hashes[model] = {file: r16.digest(PARENTS / model / file) for file in hashes}
        require(hashes == normalized_hashes[model], f"{name} {kind} input hash")
    if crust not in parents:
        parents[crust] = crust_data(crust)
    compo = archive.read(prefix + "eos.compo") if entry["composition_available"] else None
    by_key = indexed(compo.splitlines()) if compo is not None else {}
    n = r16.finite_column(rows, "n_b_fm3")
    p = r16.finite_column(rows, "pressure_mev_fm3")
    mu = r16.finite_column(rows, "mu_b_mev")
    pp = r16.finite_column(projected, "pressure_mev_fm3")
    left, right = (n.index(meta[f"nb_transition_{side}_fm3"]) for side in ("left", "right"))
    params = meta["matching_parameters"]
    require(right-left == 41 and params["n_bridge"] == 40, f"{name} bridge size")
    shift = params["dm_crust_MeV"]
    events = []
    violations = r16_events(name, rows)
    for v in violations:
        i = v["source_row_low"] - 1
        sl = slice(i-1, i+2)
        coords = [tuple(int(r[k]) for k in ("i_t", "i_nb", "i_yq")) for r in rows[sl]]
        comp = [by_key[k] for k in coords] if compo is not None else []
        if i+1 < left:
            region = "crust"
            diagnosis = diagnose_crust(parents[crust], n[sl], p[sl], mu[sl], entry["mn_MeV"], shift)
        else:
            require(left < i-1 and i+1 < right and method == "maxwell",
                    f"{name} unclassified event {i}")
            region = "bridge"
            diagnosis = dict(mechanism="smooth_bridge_quadrature")
        events.append(dict(
            eos_id=name, crust=crust, core=core, method=method, center_index=i,
            source_row=i+1, source_row_high=i+2,
            i_t=coords[1][0], i_nb=coords[1][1], i_yq=coords[1][2],
            i_nb_left=coords[0][1], i_nb_right=coords[2][1], n_b_fm3=n[i],
            n_left_fm3=n[i-1], n_right_fm3=n[i+1],
            density_bin=v["density_bin"], n_mid_fm3=v["n_b_mid_geometric_fm3"],
            region=region, offset_from_left=i-left, mu_mev=triple(mu[sl]),
            pressure_mev_fm3=triple(p[sl]), dp_left=p[i]-p[i-1], dp_right=p[i+1]-p[i],
            projected_dp_left=pp[i]-pp[i-1], projected_dp_right=pp[i+1]-pp[i],
            secant_left=(p[i]-p[i-1])/(mu[i]-mu[i-1]),
            secant_right=(p[i+1]-p[i])/(mu[i+1]-mu[i]),
            change_pct=v["source_secant_change_from_previous_pct"],
            compo_available=int(bool(comp)), phase=int(comp[1].split()[3]) if comp else "",
            matched_phases=triple(int(x.split()[3]) for x in comp),
            compo_row_sha256=sha256(comp[1]).hexdigest() if comp else "",
            metadata_sha256=meta_hash, **diagnosis))
    case = replay(path, meta) if method == "maxwell" else None
    if case:
        offsets = [e["offset_from_left"] for e in events if e["region"] == "bridge"]
        variants = case["offsets_from_left"]
        require(variants["stored"] == offsets and not variants["split_primitive_only"]
                and not variants["split_both"], f"{name} bridge attribution")
    table = dict(eos_id=name, rows=len(n), normalized_sha256=source_hash,
                 projected_sha256=projected_hash, metadata_sha256=meta_hash,
                 matched_files_sha256=source_hashes,
                 matched_compo_sha256=sha256(compo).hexdigest() if compo is not None else None,
                 crust=crust, core=core, method=method,
                 construction_kind=meta["construction_kind"], is_exact_maxwell=meta["is_exact_maxwell"],
                 left_row=left+1, right_row=right+1, left_fm3=n[left], right_fm3=n[right],
                 matching_parameters=params, events=len(events))
    return table, events, violations, case


def save_json(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def generate(directory):
    events, tables, violations, cases, parents = [], [], [], [], {}
    normalized_hashes = {}
    with ZipFile(independent.ARCHIVE) as archive:
        for entry, pins in inputs():
            table, batch, flagged, case = localize(entry, pins, archive, parents, normalized_hashes)
            tables.append(table)
            events.extend(batch)
            violations.extend(flagged)
            if case:
                cases.append(case)
    original = directory / "r16.csv"
    r16.write_csv(original, violations)
    require(r16.digest(original) == R16_LEDGER_SHA, "R16 violation ledger changed")
    original.unlink()
    require(len(cases) == 39 and all(t["events"] for t in tables), "incomplete inventory")
    ledger = directory / "events.csv"
    require(events[0]["region"] == "crust" and all(e.keys() <= events[0].keys() for e in events),
            "inconsistent event schema")
    r16.write_csv(ledger, events)
    verification = independent.verify(ledger)
    originals = {model: parent["hashes"] for model, parent in parents.items()}
    require(canonical_sha(originals) == CRUST_SHA, "original crust identity")
    save_json(directory / "tables.json", dict(tables=tables, original_crust_sha256=originals,
                                             normalized_parent_sha256=normalized_hashes))
    save_json(directory / "bridge_replay.json", cases)
    crust = [e for e in events if e["region"] == "crust"]
    common = [e for e in crust if e["source_row"] == 191]
    require(len({e["eos_id"] for e in common}) == len(tables)
            and len({e["n_b_fm3"] for e in common}) == 1, "common event identity")
    density = common[0]["n_b_fm3"]
    summary = dict(
        schema="r18-source-matching-localization-v1",
        r16_summary_ref=SUMMARY_REF, r16_summary_sha256=r16.SUMMARY_SHA256,
        cohort_sha256=COHORT_SHA, original_crust_sha256=CRUST_SHA, r16_ledger_sha256=R16_LEDGER_SHA,
        verification=verification, common_density_fm3=density,
        events_by_density=Counter("below" if e["n_b_fm3"] < density else
                                  "above" if e["n_b_fm3"] > density else "common" for e in events),
        distinct_crust_triples=len({(e["crust"], e["parent_row"]) for e in crust}),
        by_mechanism=Counter(e["mechanism"] for e in events),
        crust_by_parent_row=Counter(e["parent_row"] for e in crust),
        bridge_by_core=Counter(e["core"] for e in events if e["region"] == "bridge"),
        bridge_variant_counts={k: sum(len(c["offsets_from_left"][k]) for c in cases)
                               for k in cases[0]["offsets_from_left"]},
        bridge_maxima={k: max(c[k] for c in cases)
                       for k in cases[0] if k.startswith(("max_", "abs_"))},
        minimum_change_pct=min(e["change_pct"] for e in events),
        drops_at_least_pct={pct: sum(e["change_pct"] <= -pct for e in events)
                            for pct in (1, 5, 10)},
        artifacts_sha256={p.name: r16.digest(p) for p in directory.iterdir()})
    save_json(directory / "summary.json", summary)
    return summary


def run(output: Path):
    if output.exists() or output.is_symlink():
        raise FileExistsError(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        staged = Path(tmp) / "audit"
        staged.mkdir()
        summary = generate(staged)
        staged.rename(output)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path, help="New output directory")
    parser.add_argument("--check-history", action="store_true",
                        help="Also verify the cohort pin from the historical Git object")
    args = parser.parse_args()
    if args.check_history:
        check_history()
    print(json.dumps(run(args.output), sort_keys=True, indent=2, allow_nan=False))
