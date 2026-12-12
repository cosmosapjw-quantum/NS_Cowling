"""Read-only R18 cross-check using exact decimal products, without the R16 projector.

Run with an optional event CSV to verify its key set, pressure increments,
source indices, phase references and the parent-Q3 sign classification.
The fitted bridge model and its ablations are tested separately.
The trusted inputs are the frozen v3.2 CompOSE bundle and the preparation
manifest. The normalized and projected CSVs are distinct representations.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from decimal import Decimal, Inexact, localcontext
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "data/prepared_eos_manifest.json"
ARCHIVE = ROOT / "eos_generator/provenance/matched_eos_all_combinations_v3_2.zip"
MANIFEST_SHA = "7a75bb95eb3be03263a2ee891ffea84ead995f85474b3c508852cd1c8f7dca7c"
ARCHIVE_SHA = "a157eac0827438f5b8a28aa3600133035f7843e033569e2ca7391a3ccce38192"
LABELS = ("i_t", "i_nb", "i_yq")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def records(path):
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        require(reader.fieldnames and len(reader.fieldnames) == len(set(reader.fieldnames)),
                f"missing or duplicate column in {path.name}")
        return list(reader)


def drops(pressure, potential):
    """Compare adjacent slopes by cross-multiplication at a 1e-12 relative threshold."""
    dp = [b - a for a, b in zip(pressure, pressure[1:])]
    du = [b - a for a, b in zip(potential, potential[1:])]
    require(len(dp) == len(du) and min(dp + du) > 0, "nonpositive increment")
    return {i for i in range(1, len(dp))
            if dp[i] * du[i-1] * 10**12 < dp[i-1] * du[i] * (10**12 - 1)}


def coordinates(row):
    return tuple(int(row[k]) for k in LABELS)


def region(n0, n2, meta):
    left, right = meta["nb_transition_left_fm3"], meta["nb_transition_right_fm3"]
    if n2 < left:
        return "crust"
    if n0 > right:
        return "core"
    if left < n0 < n2 < right:
        return "bridge"
    return "boundary"


def parent_fields(meta, density):
    """Derive the sign from the supplier's decimal tokens before any Euler encoding."""
    folder = ROOT / "eos_generator/eos_data" / meta["crust"]
    nb = (folder / "eos.nb").read_text().split()[2:]
    i = list(map(float, nb)).index(density)
    lines = (folder / "eos.thermo").read_bytes().splitlines()[i:i+3]
    fields = [line.split() for line in lines]
    keys = [tuple(map(int, r[:3])) for r in fields]
    comp = {tuple(map(int, line.split()[:3])): line
            for line in (folder / "eos.compo").read_bytes().splitlines()}
    p = [Decimal(n)*Decimal(r[3].decode()) for n, r in zip(nb[i-1:i+2], fields, strict=True)]
    q3 = [Decimal(r[5].decode()) for r in fields]
    geo = [r[11].decode() if int(r[10]) else "" for r in fields]
    return dict(
        parent_row=i+1, parent_i_t=keys[1][0], parent_i_nb=keys[1][1], parent_i_yq=keys[1][2],
        parent_phase="|".join(comp[k].split()[3].decode() for k in keys),
        parent_geometry="|".join(geo) if any(geo) else "",
        parent_compo_row_sha256=sha256(comp[keys[1]]).hexdigest(),
        mechanism="also_in_parent_q3" if drops(p, q3) else "euler_sign_flip")


def verify_table(z, entry, expected, totals):
    name = entry["directory"]
    prefix = f"matched_eos_v3_2/{name}/"
    meta_raw = z.read(prefix + "MATCHING_METADATA.json")
    meta_sha = sha256(meta_raw).hexdigest()
    require(meta_sha == entry["matching_metadata_sha256"], f"{name} metadata hash")
    meta = json.loads(meta_raw)
    require(name == "__".join(meta[k] for k in ("crust", "core", "method")),
            f"{name} metadata identity")
    raw = {}
    for key, digest in entry["eos_source_hashes"].items():
        raw[key] = z.read(prefix + key)
        require(sha256(raw[key]).hexdigest() == digest, f"{name} {key} hash")
    has_compo = prefix + "eos.compo" in z.NameToInfo
    require(entry["composition_available"] is has_compo
            and meta["composition_available"] is has_compo, f"{name} composition status")
    by_key = {}
    if has_compo:
        # The prepared table manifest covers thermo/axes only. The full ZIP
        # digest binds the composition bytes, including their original labels.
        for line in z.read(prefix + "eos.compo").splitlines():
            fields = line.split()
            key = tuple(map(int, fields[:3]))
            require(key not in by_key, f"{name} duplicate composition row")
            by_key[key] = (int(fields[3]), sha256(line).hexdigest())
        totals["tables_with_composition"] += 1

    norm = records(ROOT / "data/eos_original_normalized" / f"{name}.csv")
    proj = records(ROOT / "data/eos_cowling_adapter_v1" / f"{name}.csv")
    start, end, *grid = raw["eos.nb"].decode("ascii").split()
    header, *thermo = raw["eos.thermo"].decode("ascii").splitlines()
    mn = float(header.split()[0])
    require(len(norm) == len(proj) == len(thermo) == len(grid) == int(end) - int(start) + 1
            == entry["rows"], f"{name} row count")
    qkeys = sorted(k for k in norm[0] if k.startswith("q"))
    require(len(qkeys) == 7 and mn == entry["mn_MeV"], f"{name} thermodynamic header")
    if has_compo:
        require(len(by_key) == len(norm), f"{name} composition count")
    raw_p, raw_q3 = [], []
    for i, (line, n, src, dst) in enumerate(zip(thermo, grid, norm, proj, strict=True)):
        fields = line.split()
        key = tuple(map(int, fields[:3]))
        require(key == coordinates(src) == coordinates(dst) and key[1] == int(start) + i
                and int(src["source_row"]) == int(dst["source_row"]) == i + 1
                and (not has_compo or key in by_key), f"{name} row labels at {i}")
        require([float(src[k]) for k in qkeys] == list(map(float, fields[3:10]))
                and float(n) == float(src["n_b_fm3"])
                and float(n) * float(fields[3]) == float(src["pressure_mev_fm3"])
                and mn * (1 + float(fields[5])) == float(src["mu_b_mev"]) == float(dst["mu_b_mev"])
                and float(n) * (1 + float(fields[9])) * mn == float(src["energy_mev_fm3"]),
                f"{name} thermodynamic identity at {i}")
        # mu = mn*(1+Q3). Its constant scale and offset cancel in the test.
        raw_p.append(Decimal(n) * Decimal(fields[3]))
        raw_q3.append(Decimal(fields[5]))
    p = [Decimal(r["pressure_mev_fm3"]) for r in norm]
    pp = [Decimal(r["pressure_mev_fm3"]) for r in proj]
    mu = [Decimal(r["mu_b_mev"]) for r in norm]
    events = drops(p, mu)
    require(events == drops(raw_p, raw_q3), f"{name} raw and normalized event sets differ")
    require(not drops(pp, mu), f"{name} unexpected projected decrease")
    totals["tables"] += 1
    totals["cells"] += len(p) - 1
    totals["triples"] += len(p) - 2
    density = [float(n) for n in grid]
    require(all(a < b for a, b in zip(density, density[1:])), f"{name} density order")
    for i in sorted(events):
        key = (name, i)
        require(key not in expected, f"duplicate event {key}")
        phase, digest = by_key.get(coordinates(norm[i]), ("", ""))
        location = region(density[i-1], density[i+1], meta)
        require(location in ("crust", "bridge"), f"{key} unclassified region")
        parent = (parent_fields(meta, density[i]) if location == "crust" else
                  dict(parent_phase="", parent_geometry="", parent_compo_row_sha256="",
                       mechanism="smooth_bridge_quadrature"))
        expected[key] = dict(
            source_row=i + 1, source_row_high=i+2, **dict(zip(LABELS, coordinates(norm[i]), strict=True)),
            crust=meta["crust"], core=meta["core"], method=meta["method"],
            i_nb_left=coordinates(norm[i-1])[1], i_nb_right=coordinates(norm[i+1])[1],
            n_left_fm3=density[i-1], n_right_fm3=density[i+1],
            n_b_fm3=density[i], phase=phase, compo_available=int(has_compo),
            compo_row_sha256=digest, metadata_sha256=meta_sha,
            region=location, **parent,
            dp_left=float(p[i]) - float(p[i-1]), dp_right=float(p[i+1]) - float(p[i]),
            projected_dp_left=float(pp[i]) - float(pp[i-1]),
            projected_dp_right=float(pp[i+1]) - float(pp[i]))


def compare_ledger(path, expected):
    remaining = expected.copy()
    for row in records(path):
        key = row["eos_id"], int(row["center_index"])
        require(key in remaining, f"unexpected or repeated event {key}")
        for field, value in remaining.pop(key).items():
            match = (float(row[field]) == value if isinstance(value, float)
                     else row[field] == str(value))
            require(match, f"{key} mismatched {field}")
    require(not remaining, f"{len(remaining)} missing events")


def verify(ledger=None):
    require(sha256(MANIFEST.read_bytes()).hexdigest() == MANIFEST_SHA, "manifest changed")
    require(sha256(ARCHIVE.read_bytes()).hexdigest() == ARCHIVE_SHA, "source archive changed")
    totals, expected = Counter(), {}
    with localcontext() as ctx, ZipFile(ARCHIVE) as z:
        ctx.prec = 160
        ctx.traps[Inexact] = True
        for entry in json.loads(MANIFEST.read_bytes())["entries"]:
            verify_table(z, entry, expected, totals)
    require(totals["tables"] == 234 and totals["cells"] == 109776 and len(expected) == 447,
            "different R16 cohort or event count")
    if ledger is not None:
        compare_ledger(ledger, expected)
    return {
        "status": "VERIFIED" if ledger else "RECOMPUTED_ONLY",
        "manifest_sha256": MANIFEST_SHA, "source_zip_sha256": ARCHIVE_SHA,
        "ledger_sha256": sha256(ledger.read_bytes()).hexdigest() if ledger else None,
        "method": "Exact Decimal cross products on raw n*Q1 vs Q3 and normalized P vs mu. Inexact raises.",
        "normalized_and_raw_decreases": len(expected), "projected_decreases": 0,
        "by_region": Counter(v["region"] for v in expected.values()),
        "by_method": Counter(name.rsplit("__", 1)[1] for name, i in expected),
        "events_with_composition": sum(v["compo_available"] for v in expected.values()),
        **totals,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ledger", nargs="?", type=Path)
    print(json.dumps(verify(parser.parse_args().ledger), indent=2, sort_keys=True))
