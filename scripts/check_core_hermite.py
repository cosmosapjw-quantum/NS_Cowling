#!/usr/bin/env python3
"""Check the native core polynomial on admitted cells against a Decimal oracle.

Use the CompOSE rows directly. The oracle evaluates the cubic Hermite basis
and its two derivatives and inverts density by bisection. This checks the
interpolant implementation, independently of accuracy against withheld EOS
states or the physical validity of the source.
"""
import argparse
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python_frontend"))
from compose_eos.native import ensure_native
from compose_eos.native_generation import NATIVE_FILES, file_sha

ARCHIVE = ROOT / "data/native_dense_interpolation_20261118/core"
EXPECTED = {"APR_APR": 964, "BBB_BHF2": 1016, "GM_GM1": 1024, "RG_KDE0v1": 1023, "RG_SLY4": 1023}
FIELDS = ("n", "pressure", "epsilon", "mu", "chi")
DIGITS = 64
BISECTIONS = 125


def hermite(left, right, axis, value):
    """Inputs are binary64 (n, P, mu) triples. Keep their exact binary values."""
    a, p0, m = map(Decimal.from_float, left)
    b, p1, u = map(Decimal.from_float, right)
    x = Decimal.from_float(value)
    h = u - m
    scale = 6 * (p1 - p0) / h

    def density(t):
        v = 1 - t
        return scale * t * v + a * v * (1 - 3*t) + b * t * (3*t - 2)

    if axis == "mu":
        t = (x - m) / h
    else:
        lo, hi = Decimal(0), Decimal(1)
        for _ in range(BISECTIONS):
            t = (lo + hi) / 2
            if density(t) < x:
                lo = t
            else:
                hi = t
    v = 1 - t
    pressure = p0*v*v*(1 + 2*t) + p1*t*t*(1 + 2*v) + h*t*v*(a*v - b*t)
    n, mu = density(t), m + h*t
    susceptibility = (scale * (1 - 2*t) + a*(6*t - 4) + b*(6*t - 2)) / h
    chi = n / (mu * susceptibility)
    if not (0 < t < 1 and 0 < chi <= 1 and mu*n > pressure > 0):
        raise ValueError("oracle found an inadmissible state in an accepted interval")
    return tuple(map(float, (n, pressure, mu*n - pressure, mu, chi)))


def source_nodes(directory):
    densities = list(map(float, (directory / "eos.nb").read_text().split()[2:]))
    header, *rows = (directory / "eos.thermo").read_text().splitlines()
    mn = float(header.split()[0])
    nodes = []
    for i, (n, row) in enumerate(zip(densities, rows, strict=True), 1):
        data = row.split()
        if data[:3] != ["1", str(i), "1"]:
            raise ValueError("unexpected archive tensor indices")
        # Reconstruct the same binary64 nodes the CompOSE reader supplies.
        nodes.append((n, float(data[3])*n, (1 + float(data[5]))*mn))
    return nodes


def native(binary, model, directory, count, axis="n", values=()):
    payload = f"{axis} right {len(values)}\n" + "".join(f"{x:.17e}\n" for x in values)
    job = subprocess.run([binary, "--interpolate-core", model, directory],
                         input=payload, text=True, capture_output=True, check=True)
    cells, states = [], []
    for line in job.stdout.splitlines():
        row = line.split()
        if row[:1] == ["R"] and len(row) == 2:
            continue
        if len(row) == 10 and row[:2] == ["C", str(len(cells))]:
            cells.append(row[2])
        elif len(row) == 8 and row[:2] == ["Q", str(len(states))]:
            states.append((int(row[2]), tuple(map(float, row[3:]))))
        else:
            raise ValueError(f"{model} unexpected record {line}")
    if len(cells) != count or len(states) != len(values):
        raise ValueError(f"{model} incomplete native response")
    return cells, states


def check_model(binary, model):
    run = ARCHIVE / model / model
    directory = run / "generated"
    receipt = run / "DISPATCH.json"
    digest = file_sha(receipt)
    hashes = json.loads(receipt.read_bytes())["evidence"]["output_sha256"]

    def check_inputs():
        if file_sha(receipt) != digest or any(file_sha(directory / f) != hashes[f] for f in NATIVE_FILES):
            raise ValueError(f"{model} archive checksum mismatch")

    check_inputs()
    nodes = source_nodes(directory)
    cells, _ = native(binary, model, directory, len(nodes)-1)
    admitted = [i for i, status in enumerate(cells) if status == "OK"]
    if len(admitted) != EXPECTED[model]:
        raise ValueError(f"{model} admitted cell count changed to {len(admitted)}")
    axes = {}
    for axis, index in (("n", 0), ("mu", 2)):
        probes = []
        for i in admitted:
            a, b = nodes[i][index], nodes[i+1][index]
            probes.extend((i, x) for x in (math.nextafter(a, b), (a + b)/2, math.nextafter(b, a)))
        statuses, states = native(binary, model, directory, len(cells), axis, [x for _, x in probes])
        if statuses != cells:
            raise ValueError(f"{model} admission changed between queries")
        worst = dict.fromkeys(FIELDS, 0.)
        for (i, x), (cell, computed) in zip(probes, states, strict=True):
            if i != cell or not all(map(math.isfinite, computed)):
                raise ValueError(f"{model} {axis} invalid state for cell {i}")
            oracle = hermite(nodes[i], nodes[i+1], axis, x)
            for field, actual, expected in zip(FIELDS, computed, oracle, strict=True):
                worst[field] = max(worst[field], abs(actual - expected) / math.ulp(expected))
        axes[axis] = {"queries": len(probes), "max_ulp": worst}
    check_inputs()
    return {"dispatch_sha256": digest, "admitted": len(admitted), "cells": len(cells), "axes": axes}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, help="explicit compose_eos_generate executable")
    args = parser.parse_args()
    binary = args.binary.resolve() if args.binary else ensure_native("eos") / "compose_eos_generate"
    digest = file_sha(binary)
    with localcontext() as context:
        context.prec = DIGITS
        models = {name: check_model(binary, name) for name in EXPECTED}
    if digest != file_sha(binary):
        raise ValueError("native binary changed during the check")
    axes = [axis for model in models.values() for axis in model["axes"].values()]
    passed = all(max(axis["max_ulp"].values()) == 0 for axis in axes)
    print(json.dumps(dict(models=models, binary_sha256=digest, script_sha256=file_sha(__file__),
                          decimal_digits=DIGITS, bisections=BISECTIONS, max_allowed_ulp=0,
                          queries=sum(axis["queries"] for axis in axes), passed=passed),
                     indent=2, sort_keys=True, allow_nan=False))
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
