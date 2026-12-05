"""Replay the G21 parity/adjoint experiment into a single JSON record."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def cases():
    for m in (2, 3):
        for pairs in (6, 7):
            yield f"a_{m}_{pairs}", dict(m=m, pairs=pairs, n=pairs + 8, index=1, parity="axial")
        for index in (0, 1):
            for pairs in (7, 8, 9):
                suffix = "" if pairs == 7 else "_" + str(pairs)
                yield f"p_{m}_{index}" + suffix, dict(
                    m=m, pairs=pairs, n=pairs + 8, index=index, parity="polar"
                )


def execute(work):
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        PYTHONPATH="python_frontend",
        PYTHONDONTWRITEBYTECODE="1",
    )

    def run(args):
        subprocess.run(
            [sys.executable, HERE / args[0], *args[1:]], env=env, cwd=HERE.parents[3], check=True
        )

    def run_case(item):
        name, c = item
        run(
            [
                "hybrid_dual.py",
                work / (name + ".json"),
                "--m",
                str(c["m"]),
                "--pairs",
                str(c["pairs"]),
                "--degree-count",
                str(c["n"]),
                "--index",
                str(c["index"]),
                "--parity",
                c["parity"],
                "--dual",
            ]
        )

    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(run_case, cases()))
        list(
            pool.map(
                run, [["cutoff.py", work / f"p_{m}_1.json", work / f"c_{m}.json"] for m in (2, 3)]
            )
        )
        list(
            pool.map(
                run,
                [["radial_check.py", work / f"c_{m}.json", work / f"r_{m}.json"] for m in (2, 3)],
            )
        )
    run(["kernel_check.py", work / "kernels.json"])


def assemble(work):
    def read(name):
        return json.loads((work / (name + ".json")).read_text())

    cutoffs = [read("c_" + str(m)) for m in (2, 3)]
    for c in cutoffs:
        for row in c["rows"]:
            if row["overlap"] is not None:
                row["overlap"] = round(row["overlap"], 12)
    return dict(
        schema="G21.parity_adjoint.v1",
        parameter="Hprime -> Hprime - alpha*pprime in LFA Eq.19 only",
        sign="kappa=-omega_co/Omega; conservative leading O(Omega)",
        continuation=[read(name) for name, c in cases()],
        cutoff=cutoffs,
        radial=[read(f"r_{m}") for m in (2, 3)],
        localized=read("kernels"),
        references=dict(
            arxiv="gr-qc/0210102v1",
            polar_C015_m2_n0_n1=[1.028, 0.9068],
            polar_C0165_models_4_9_m2=[1.0039, 0.8780],
            polar_C0165_models_4_9_m3=[0.8438, 0.7213],
        ),
    )


def verify(result):
    allrows = [
        r
        for c in result["continuation"]
        for hist in c["branches"]
        for r in hist
        if "dk_dalpha" in r
    ]
    assert len(result["continuation"]) == 16
    assert len(result["localized"]) == 8
    assert len(allrows) == 40
    assert max(abs(r["dk_dalpha"] - r["centered_dk"]) for r in allrows) < 2e-9
    assert max(abs(r["simpson_shift"] - (r["kappa_alpha1"] - r["kappa"])) for r in allrows) < 3e-9
    assert max(abs(r["adjoint"] - r["centered"]) for r in result["localized"]) < 1e-10
    assert all(len(c["rows"]) == 16 for c in result["cutoff"])
    assert all(len(r) == 6 for r in result["radial"])
    assert all(len(c["branches"][0]) == 10 for c in result["continuation"])
    for cutoff, radial in zip(result["cutoff"], result["radial"], strict=True):
        m = cutoff["m"]
        ref0, ref1 = result["references"][f"polar_C0165_models_4_9_m{m}"]
        control = next(
            c
            for c in result["continuation"]
            if c["m"] == m
            and c["parity"] == "polar"
            and c["polytropic_index"] == 0
            and c["pairs"] == 9
        )
        assert abs(control["branches"][0][-1]["kappa"] / ref0 - 1) < 0.001
        finest = [row for row in cutoff["rows"] if row["pairs"] == 14]
        assert len(finest) == 2
        assert all(row["tail"] < 4e-5 and row["overlap"] > 0.99999 for row in finest)
        for row in finest + radial:
            error = row["kappa"] / ref1 - 1
            assert error < -0.001 if row["alpha"] == 0 else error > 0.001
            assert row["offgrid"] < 2e-6
    print(
        "verified 16 compactness continuations, 40 integrated adjoints, 8 localized derivatives, 32 angular cutoffs and 12 radial/test-space checks"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=HERE / "results.json")
    p.add_argument("--collect", type=Path, help="collect an existing set of raw run files")
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    if args.verify:
        verify(json.loads(args.output.read_text()))
    else:
        with TemporaryDirectory() as tmp:
            work = args.collect or Path(tmp)
            if not args.collect:
                execute(work)
            result = assemble(work)
            verify(result)
            args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
