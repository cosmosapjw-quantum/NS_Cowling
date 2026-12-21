#!/usr/bin/env python3
"""Recover finite-grid crust/core brackets from five unified CompOSE tables.

The XMLSLZ provider sheets define the final five auxiliary quantities as
geometry d, Z, A, Rd, RW. Uniform matter has d=0. Read raw tables to retain
these quantities. Do not assign physical meaning to generic Iphase values.
"""
import argparse
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT / "data/new_model_maxwell_20261117/sources"
# Xia et al., Commun. Theor. Phys. 74, 095303 (2022), Table III.
# CompOSE ID, tabulated transition in fm^-3 and digest of the source manifest.
REFERENCES = {
    "NL3": (284, "0.057", "742ae271d0ccfa3e3d8be1efb5cb104780a4997f5ebe2149951c61fd0a9280c5"),
    "PK1": (285, "0.061", "83e6805794542707fe9e5f1268f4decef43111c7e12579fd5314b1bfdcb34050"),
    "TM1": (287, "0.061", "7ebf6c33b3265b70f264d9a277def34b1709f9f22cfced0c763d339de45bf435"),
    "DDME-X": (281, "0.077", "521a14198d60e1b9bbb964e7635a0c7ea2de6f0547916afe89a89f45e032a47a"),
    "PKDD": (286, "0.065", "2c3d250e75d88cf12851ab7460d48949288a1cca8eca1791ef53c39e4a99e211"),
}


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def bracket(model):
    identifier, reference, fingerprint = REFERENCES[model]
    directory = INPUTS / ("XMLSLZ_" + model)
    manifest = directory / "PROVENANCE.json"
    require(digest(manifest) == fingerprint, (model, "manifest drift"))
    provider = json.loads(manifest.read_bytes())
    require(provider["compose_id"] == identifier and provider["model"] == directory.name,
            (model, "provider mismatch"))
    files = ("eos.t", "eos.yq", "eos.nb", "eos.compo", "eos.thermo", "eos.pdf")
    hashes = {name: digest(directory/name) for name in files}
    require(all(hashes[name] == provider["files"][name]["sha256"] for name in files),
            (model, "source drift"))
    sheet = (directory/"eos.pdf.txt").read_text(encoding="utf8")
    require("0 for the uniform phase" in sheet and "β-equilibrium" in sheet
            and "Thomas-Fermi" in sheet, (model, "geometry convention"))
    for axis in ("eos.t", "eos.yq"):
        require(list(map(Decimal, (directory/axis).read_text().split())) == [1, 1, 0],
                (model, axis))
    start, stop, *grid = (directory/"eos.nb").read_text().split()
    n = list(map(Decimal, grid))
    require(int(start) == 1 and int(stop) == len(n) and n[0] > 0
            and all(y > x for x, y in zip(n, n[1:])), (model, "density grid"))
    header, *thermo = (directory/"eos.thermo").read_text().splitlines()
    mn, mp, il = map(Decimal, header.split())
    require(mn > 0 and mp > 0 and il == 1, (model, "lepton convention"))
    compo = (directory/"eos.compo").read_text().splitlines()
    geometry, states = [], []
    for row, (nb, raw, tag) in enumerate(zip(n, thermo, compo, strict=True), 1):
        q, c = raw.split(), tag.split()
        index = [1, row, 1]
        require(list(map(int, q[:3])) == list(map(int, c[:3])) == index
                and int(q[10]) == len(q)-11 == (5 if model == "TM1" else 7)
                and Decimal(q[4]) == Decimal(q[7]) == 0, (model, row, "row contract"))
        d = int(q[-5])
        sizes = list(map(Decimal, q[-4:]))
        require(d in (0, 1, 2, 3, -2, -3) and d == int(c[3])
                and (all(v > 0 for v in sizes) if d else all(v == 0 for v in sizes)),
                (model, row, "geometry disagreement"))
        geometry.append(d)
        pressure = nb*Decimal(q[3])
        mu = mn*(1+Decimal(q[5]))
        euler = mn*(1+Decimal(q[8])) + Decimal(q[3])
        states.append(dict(index_1based=row, n_fm3=float(nb), geometry=d,
                           pressure_MeV_fm3=float(pressure), mu_Q3_MeV=float(mu),
                           mu_Euler_MeV=float(euler), closure_abs_MeV=float(abs(mu-euler))))
    first = geometry.index(0)
    require(first > 0 and all(d == 0 for d in geometry[first:]), (model, "reentrant geometry"))
    low, high = n[first-1:first+1]
    mid = (low+high)/2
    require(high-low == Decimal("0.002") and mid == Decimal(reference),
            (model, "Table III grid comparison"))
    ends = states[first-1:first+1]
    require(ends[0]["pressure_MeV_fm3"] < ends[1]["pressure_MeV_fm3"]
            and ends[0]["mu_Q3_MeV"] < ends[1]["mu_Q3_MeV"], (model, "endpoint ordering"))
    return dict(provider=provider["provider_url"], archive_sha256=provider["archive_sha256"],
                manifest_sha256=fingerprint, source_sha256=hashes, rows=len(n),
                density_bracket_fm3=[float(low), float(high)], midpoint_fm3=float(mid),
                published_fm3=float(reference), table_III_agreement=True, endpoints=ends,
                header_masses_MeV=[float(mn), float(mp)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    result = dict(
        status="PROVIDER_GRID_BRACKETS_ONLY",
        reference="https://arxiv.org/pdf/2208.12893#page=6",
        script_sha256=digest(Path(__file__)),
        scope="Cold beta-equilibrium XMLSLZ. Assume one switch to uniform matter in each grid gap. "
              "Midpoints reproduce the published 0.002 fm^-3 scan. No sub-grid root, common-pressure "
              "coexistence, bridge admission or uncertainty distribution follows. PKDD is a raw "
              "provider witness only. Its core is absent from the selected matching catalog.",
        models={name: bracket(name) for name in REFERENCES},
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf8") as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
