"""Sealed-run transport for the native cold-core interpolator."""
from __future__ import annotations

from collections import Counter
from collections.abc import Mapping, Set
import hashlib
import json
import math
from numbers import Real
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from .generation_dispatch import CORE_IDS, generation_request
from .native import ensure_native
from .native_generation import (NATIVE_FILES, _same_json, assert_output_unchanged, file_sha,
                                verify_native_generation, write_request)


def _sealed_request(run, raw, scratch):
    try:
        record = json.loads(raw)
        old = record["request"]
        saved = record["evidence"]
        model = old["model"]
        if (record["status"] != "REQUESTED_ROWS_NATIVE_VERIFIED" or
                record["backend"] != "fortran" or model not in CORE_IDS or
                old["family"] != "core" or old["contract"]["region"] != "core_only" or
                any(type(record[key]) is not int or record[key] != 0
                    for key in ("returncode", "child_returncode"))):
            raise ValueError("expected a successful native core run")
        request = generation_request(model, points=old["points"], n_min=old["n_min"],
                                     n_max=old["n_max"])
        template = write_request(scratch, scratch / "generated", request)
        digest = file_sha(template)
        if record["request_sha256"] != digest or file_sha(run / "request.nml") != digest:
            raise ValueError("core request does not match its namelist")
        evidence = verify_native_generation(run / "generated", request)
        expected = set(NATIVE_FILES) | {"states.csv", "sound_speed.csv", "first_law.csv", "SUPPORT.json"}
        if (not expected.issubset(saved["output_sha256"]) or
                any(not _same_json(saved[k], evidence[k]) for k in ("rows", "backend", "output_sha256", "native_result")) or
                ("native_result_sha256" in saved and
                 saved["native_result_sha256"] != evidence["native_result_sha256"])):
            raise ValueError("core evidence mismatch")
        return request, evidence, digest
    except (KeyError, TypeError, AttributeError) as exc:
        raise ValueError("malformed core dispatch") from exc


def _floats(tokens):
    values = list(map(float, tokens))
    if not all(map(math.isfinite, values)):
        raise ValueError("nonfinite native output")
    return values


def _decode(text, rows, values):
    cells, states = [], []
    residual = None
    for line in text.splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "R" and len(parts) == 2 and residual is None:
            residual, = _floats(parts[1:])
        elif parts[0] == "C" and len(parts) == 10 and int(parts[1]) == len(cells):
            n0, n1, m0, m1, margin = _floats(parts[5:])
            cells.append(dict(status=parts[2], phase0=int(parts[3]), phase1=int(parts[4]),
                              n0=n0, n1=n1, mu0=m0, mu1=m1,
                              min_margin=margin if parts[2] == "OK" else None))
        elif parts[0] == "Q" and len(parts) == 8 and int(parts[1]) == len(states):
            i = int(parts[2])
            if not 0 <= i < len(cells) or cells[i]["status"] != "OK":
                raise ValueError("query returned on an excluded interval")
            n, p, e, mu, chi = _floats(parts[3:])
            states.append(dict(cell=i, n=n, pressure=p, epsilon=e, mu=mu, chi=chi))
        elif parts[0] == "E" and len(parts) == 3:
            raise ValueError(f"query {parts[1]} rejected: {parts[2]}")
        else:
            raise ValueError("unexpected native interpolation record")
    if residual is None or len(cells) != rows - 1 or len(states) != len(values):
        raise ValueError("incomplete native interpolation result")
    counts = Counter(c["status"] for c in cells)
    coverage = "FULL" if counts["OK"] == len(cells) else "PARTIAL" if counts["OK"] else "NONE"
    return dict(coverage=coverage, counts=dict(counts), max_euler_relative=residual,
                cells=cells, states=states)


def interpolate_core(run, *, density=None, mu=None, side="right"):
    """Audit a native core run or query one batch at n [fm^-3] or mu [MeV].

    Omit both arrays for an audit. An unsupported query rejects the whole
    batch. At interior knots side selects the derivative and admission cell.
    Pressure and total energy density are in MeV/fm^3, chi is (cs/c)^2.
    Coverage refers to this interpolant on the supplied grid only.
    """
    if (density is not None and mu is not None) or side not in ("left", "right"):
        raise ValueError("choose one coordinate and a left or right side")
    axis, points = ("mu", mu) if mu is not None else ("n", density)
    if isinstance(points, (str, bytes, bytearray, Mapping, Set)):
        raise ValueError('expected an ordered iterable of finite reals')
    values = []
    try:
        for x in (() if points is None else points):
            if isinstance(x, bool) or not isinstance(x, Real) or not math.isfinite(x):
                raise ValueError("query must contain finite real values")
            values.append(float(x))
    except (TypeError, OverflowError) as exc:
        raise ValueError("expected an iterable of finite reals") from exc
    run = Path(run).expanduser().resolve()
    receipt = run / "DISPATCH.json"
    raw = receipt.read_bytes()
    with TemporaryDirectory() as temp:
        request, evidence, digest = _sealed_request(run, raw, Path(temp))
    binary = ensure_native("eos") / "compose_eos_generate"
    binary_sha = file_sha(binary)
    payload = f"{axis} {side} {len(values)}\n" + "".join(f"{x:.17e}\n" for x in values)
    job = subprocess.run([binary, "--interpolate-core", request["model"], run / "generated"],
                         input=payload, text=True, capture_output=True)
    if job.returncode:
        raise ValueError("native core query failed: " + job.stderr.strip())
    result = _decode(job.stdout, evidence["rows"], values)
    assert_output_unchanged(run / "generated", request, evidence)
    if (receipt.read_bytes() != raw or file_sha(run / "request.nml") != digest or
            file_sha(binary) != binary_sha):
        raise ValueError("core inputs changed during evaluation")
    return dict(model=request["model"], method="cold_pressure_hermite_v1",
                dispatch_sha256=hashlib.sha256(raw).hexdigest(), binary_sha256=binary_sha,
                native_consistency=evidence["native_consistency"]["generated"],
                axis=axis, side=side, **result)
