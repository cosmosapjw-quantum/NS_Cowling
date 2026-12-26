"""Replay the native CompOSE table interface, including the historical negatives.

Run from a source checkout with PYTHONPATH=python_frontend. All compiler
experiments use an isolated scratch cache with the production key/lock protocol.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from compose_eos.native import build_support, ensure_native

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT / "fortran_eos/differential_corpus_v4/fortran_compose_differential.json"
TABLES = ROOT / "eos_generator"
INPUTS = ("eos.nb", "eos.thermo", "eos.t", "eos.yq", "eos.compo")
PROBE = """program read_table
  use compose_eos_types
  use compose_eos_io, only: read_compose, write_normalized_csv
  implicit none
  type(eos_data_t) :: eos
  character(2048) :: path, target, status
  call get_command_argument(1,path)
  call get_command_argument(2,target)
  call read_compose(trim(path),eos,status)
  if(status/='ok') error stop 2
  call write_normalized_csv(trim(target),eos,status)
  if(status/='ok') error stop 3
  print *,storage_size(1._wp)
end program
"""


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(ok, context):
    if not ok:
        raise ValueError(f"CompOSE replay failed: {context}")


def sources(directory):
    return {p: sha(directory / p) for p in INPUTS if (directory / p).is_file()}


def run(exe, action, source, output):
    result = subprocess.run([exe, action, source, output], check=True, text=True,
                            stdout=subprocess.PIPE)
    payload = json.loads(result.stdout)
    require(payload["status"] == "ok", (source.name, action, payload))
    return payload


def check_si(source, path, n):
    """Compare all samples including both endpoints with raw CompOSE columns."""
    first, last, *nb = (source / "eos.nb").read_text().split()
    header, *thermo = (source / "eos.thermo").read_text().splitlines()
    mn = float(header.split()[0])
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    require(len(rows) == len(nb) == len(thermo) == int(last)-int(first)+1 == n,
            (source.name, "row count"))
    max_error = 0.
    for i, (line, density, row) in enumerate(zip(thermo, nb, rows, strict=True), 1):
        tokens = line.split()
        indices = [int(row[k]) for k in ("i_t", "i_nb", "i_yq")]
        require(indices == list(map(int, tokens[:3])) and indices[1] == int(first)+i-1
                and int(row["source_row"]) == i, (source.name, i, "row indices"))
        number = float(density)
        pressure = number * float(tokens[3])
        energy = number * mn * (1 + float(tokens[9]))
        mu = mn * (1 + float(tokens[5]))
        expected = {"n_b_fm3": number, "n_b_m3": number*1e45,
                    "pressure_mev_fm3": pressure, "pressure_pa": pressure*1.602176634e32,
                    "energy_mev_fm3": energy, "energy_j_m3": energy*1.602176634e32,
                    "mu_b_mev": mu, "mu_b_j": mu*1.602176634e-13}
        for key, value in expected.items():
            actual = float(row[key])
            require(math.isfinite(actual) and math.isclose(actual, value, rel_tol=5e-14),
                    (source.name, key, i, actual, value))
            if value:
                max_error = max(max_error, abs((actual-value)/value))
    return max_error


def table(exe, ref, work):
    name, n = ref["name"], ref["n"]
    original = TABLES / "eos_data" / name
    prepared = TABLES / "eos_data_normalized" / name
    raw, pre = sources(original), sources(prepared)
    require(all(raw[k] == pre[k] for k in ("eos.nb", "eos.thermo")), (name, "source"))
    with tempfile.TemporaryDirectory(dir=work) as td:
        td = Path(td)
        for folder in (td / "a", td / "b"):
            folder.mkdir()
            require(run(exe, "read", original, folder)["n"] == n, (name, "read"))
        outputs = {k: sha(td/"a"/k) for k in ("normalized_eos.csv", "eos_data.csv", "eos_data.nml")}
        require(all(sha(td/"b"/k) == value for k, value in outputs.items()), (name, "repeat"))
        internal = td / "internal"
        internal.mkdir()
        require(run(exe, "read-internal", original, internal)["n"] == n, (name, "internal"))
        require({p.name: sha(p) for p in internal.iterdir()} ==
                {k: v for k, v in outputs.items() if k != "normalized_eos.csv"},
                (name, "unexpected read-internal output"))
        csv_path = td / "from_prepared.csv"
        run(exe, "normalize", prepared, csv_path)
        require(sha(csv_path) == outputs["normalized_eos.csv"], (name, "normalize"))
        max_error = check_si(original, csv_path, n)
        reports = []
        for action, source in (("verify", original), ("verify", prepared), ("verify-csv", internal)):
            output = td / f"{len(reports)}.json"
            result = run(exe, action, source, output)
            report = json.loads(output.read_text())
            require(report["n"] == n and report["overall"]["status"] == result["overall"]
                    == ref["fortran_overall"] == ref["python_overall"], (name, action, result))
            reports.append(report)
        require(reports[0] == reports[2], (name, "internal readback diagnostics"))
        require(sources(original) == raw and sources(prepared) == pre, (name, "input changed"))
        return {"name": name, "n": n, "original": raw, "prepared": pre, "outputs": outputs,
                "normalized_bytes": csv_path.stat().st_size,
                "si_max_relative_error": max_error, "overall": result["overall"],
                "failed_checks": reports[0]["failed_checks"]}


def check_kind(work, ref):
    # Test only the two I/O modules. No quadruple-precision solver or BLAS claim.
    support = build_support(ROOT)
    support.TARGETS = {"eos": ["probe"]}
    snapshot = work / "probe-source"
    files = ("build.sh", "run-generator.sh", "build_support.py",
             "src/compose_eos_types.f90", "src/compose_eos_io.f90")
    for file in files:
        target = snapshot / "fortran_eos" / file
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / "fortran_eos" / file, target)
    src = snapshot / "fortran_eos/src"
    (src / "probe.f90").write_text(PROBE)
    calls = []

    def compile_probe(root, output, target, ident):
        modules = root / "fortran_eos/src"
        flags = ident["flags"]
        # Relative source names keep temporary directory names out of GNU runtime diagnostics.
        args = [ident["compiler"]["path"], *flags["compile"], "-J", output,
                "compose_eos_types.f90", "compose_eos_io.f90",
                "probe.f90", *flags["link"], *flags["libs"], "-o", output/"probe"]
        subprocess.run(args, check=True, cwd=modules)
        calls.append(support.digest(ident))
        return [{"argv": list(map(str, args))}]

    def build():
        return support.ensure(snapshot, "eos", cache=work/"isolated", compiler=compile_probe)

    original = TABLES / "eos_data" / ref["name"]
    records = []
    for bits in (64, 128):
        if bits == 128:
            path = src / "compose_eos_types.f90"
            path.write_text(path.read_text().replace("real64", "real128"))
        artifact = build()
        require(artifact == build() and len(calls) == len(records)+1 and calls[-1] == artifact.name,
                ("repeat build", bits))
        output = work / f"normalized-{bits}.csv"
        measured = int(subprocess.check_output([artifact/"probe", original, output], text=True))
        require(measured == bits, ("storage size", measured))
        records.append({"storage_bits": measured, "build_key": artifact.name,
                        "exe_sha256": sha(artifact/"probe"), "normalized_sha256": sha(output),
                        "si_max_relative_error": check_si(original, output, ref["n"])})
    require(len(set(calls)) == 2 and records[0]["exe_sha256"] != records[1]["exe_sha256"],
            "kind failed to invalidate")
    require(records[0]["normalized_sha256"] == ref["outputs"]["normalized_eos.csv"], "real64")
    return {"scope": "isolated compose_eos_types + compose_eos_io", "name": ref["name"],
            "build_calls": 4, "compilations": len(calls), "records": records}


def replay():
    before = sha(REFERENCE)
    refs = json.loads(REFERENCE.read_text())["tables"]
    require(len({r["name"] for r in refs}) == len(refs) == 18, "reference roster")
    directory = ensure_native("eos")
    manifest = json.loads((directory / "build_manifest.json").read_text())
    exe = directory / "compose_eos_fortran"
    with tempfile.TemporaryDirectory(prefix="compose-replay-") as work:
        work = Path(work)
        tables = [table(exe, ref, work) for ref in refs]
        kind = check_kind(work, next(r for r in tables if r["name"] == "BBB_BHF2"))
    require(before == sha(REFERENCE) and directory == ensure_native("eos"), "input drift")
    passed = sum(r["overall"] == "PASS" for r in tables)
    return {"schema": "compose.replay.v1", "reference_sha256": before,
            "script_sha256": sha(Path(__file__)), "native_build_key": manifest["key"],
            "compiler": manifest["identity"]["compiler_version"].splitlines()[0],
            "byteorder": manifest["identity"]["abi"]["byteorder"],
            "exe_sha256": sha(exe), "read_pair_matches": len(tables),
            "omitted_bytes_per_read_internal_sweep": sum(r["normalized_bytes"] for r in tables),
            "rows_including_endpoints": sum(r["n"] for r in tables),
            "si_max_relative_error": max(r["si_max_relative_error"] for r in tables),
            "si_relative_tolerance": 5e-14, "consistency_pass": passed,
            "consistency_fail": len(tables)-passed, "kind_probe": kind, "tables": tables}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    out = parser.parse_args().output
    evidence = replay()
    with tempfile.NamedTemporaryFile("w", dir=out.parent, delete=False) as f:
        json.dump(evidence, f, sort_keys=True, indent=2, allow_nan=False)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    os.replace(f.name, out)
    print(json.dumps({k: v for k, v in evidence.items() if k != "tables"}))
