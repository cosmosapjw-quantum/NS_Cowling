#!/usr/bin/env python3
"""Run existing integrated regressions; receipts distinguish skips and fresh checks."""
from __future__ import annotations
import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
SUITES = ("frontend", "full-gr", "rkte", "legacy", "native-maxwell")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sources():
    paths = {Path(__file__).resolve(), ROOT / ".github/workflows/unified-main.yml",
             ROOT / "pyproject.toml", ROOT / "package_driver.py"}
    suffixes = {".py", ".f90", ".f", ".cpp", ".h", ".hpp", ".toml", ".sh", ".yaml", ".yml"}
    for name in ("python_frontend", "fortran_eos", "fortran_modes", "oscillation_source", "legacy_ns_urca", "pipeline", "scripts",
                 "verification", "validation", "eos_generator"):
        paths.update(p for p in (ROOT / name).rglob("*") if p.is_file() and
                     (p.suffix in suffixes or p.name == "Makefile") and not {"__pycache__", "build", "native_cache"}.intersection(p.relative_to(ROOT / name).parts))
    for name in ("schemas", "specs/full_gr"):
        paths.update(p for p in (ROOT / name).rglob("*") if p.is_file() and p.suffix in {".json", ".yaml", ".yml", ".toml"})
    paths.update(p for p in (ROOT / "package_inputs").rglob("*") if p.is_file())
    paths.add(ROOT / "validation/rkte_internal10/rkte_helm_eval.cpp")
    paths.add(ROOT / "research_artifacts/mass_response/independent_scipy_tov_reference.py")
    paths.add(ROOT / "data/all_origin_maxwell_css_20261118/source_reference/nucleardatapy-1.0.2-py3-none-any.whl")
    return {str(p.relative_to(ROOT)): sha(p) for p in sorted(paths) if p.is_file()}


def versions():
    data = {"python": sys.version, "executable": sys.executable}
    for name in ("numpy", "scipy", "pytest", "mpmath", "matplotlib", "pandas", "sympy", "PyYAML", "jsonschema", "psutil", "build", "setuptools", "wheel"):
        try:
            data[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            data[name] = None
    for name in ("git", "gfortran", "g++", "make"):
        found = shutil.which(name)
        data[name] = subprocess.check_output([found, "--version"], text=True).splitlines()[0] if found else None
    import numpy as np
    data["numpy_exp_log_dispatch"] = np.lib.introspect.opt_func_info(func_name="^(exp|log)$")
    pdftotext = shutil.which("pdftotext")
    data["pdftotext"] = (subprocess.run([pdftotext, "-v"], check=True, capture_output=True,
                                       text=True).stderr.splitlines()[0] if pdftotext else None)
    data["git_head"] = subprocess.check_output(["git", "-C", str(ROOT), "rev-parse", "HEAD"], text=True).strip()
    data["git_status"] = subprocess.check_output(["git", "-C", str(ROOT), "status", "--porcelain"], text=True)
    return data


def fortran_order(files):
    owners, uses = {}, {}
    for path in files:
        text = path.read_text()
        for name in re.findall(r"^\s*module\s+(?!procedure\b)([a-z]\w*)", text, re.I | re.M):
            if name.lower() in owners:
                raise ValueError("Duplicate Fortran module: " + name)
            owners[name.lower()] = path
        uses[path] = set(x.lower() for x in re.findall(
            r"^\s*use\s*(?:,\s*(?:intrinsic|non_intrinsic)\s*)?(?:::)?\s*([a-z]\w*)", text, re.I | re.M))
    done, order, pending = set(), [], set(files)
    while pending:
        ready = sorted(p for p in pending if {owners[n] for n in uses[p] if n in owners and owners[n] != p} <= done)
        if not ready:
            raise ValueError("Fortran module dependency cycle")
        order.extend(ready)
        done.update(ready)
        pending.difference_update(ready)
    return order


class Runner:
    def __init__(self, args):
        self.args, self.out = args, args.output.resolve()
        self.out.mkdir(parents=True, exist_ok=True)
        self.env = dict(os.environ, PYTEST_DISABLE_PLUGIN_AUTOLOAD="1", PYTHONDONTWRITEBYTECODE="1")
        self.env.update({k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")})
        self.env["PYTHONPATH"] = os.pathsep.join(map(str, (ROOT / "python_frontend", ROOT, ROOT / "scripts", ROOT / "python_frontend/tests/full_gr")))
        self.env["COMPOSE_EOS_NATIVE_CACHE"] = str(self.out / "native_cache")
        self.env["COMPOSE_EOS_FORTRAN_ROOT"] = str(ROOT)
        self.env["COMPOSE_MODES_SOURCE_ROOT"] = str(ROOT)
        self.env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + self.env.get("PATH", "")
        self.receipt = {"schema": "ns_cowling.unified_regression.v1", "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                        "root": str(ROOT), "output": str(self.out), "versions": versions(),
                        "source_sha256": sources(), "source_scope": "Executable sources in python_frontend, fortran_eos, fortran_modes, oscillation_source, legacy_ns_urca, pipeline, scripts, verification, validation and eos_generator; root packaging/launcher and unified workflow; independent mass-response TOV reference; schemas and full-GR specs; package_inputs; sealed NUDA reference archive. Historical campaign outputs, bulk EOS tables and external G22 packets are outside this fingerprint.",
                        "commands": [], "suites": {},
                        "G22_PACKET_ROOT": self.env.get("G22_PACKET_ROOT")}

    def run(self, suite, label, argv, cwd=ROOT):
        log = self.out / (str(len(self.receipt["commands"]) + 1).zfill(3) + "-" + suite + "-" + label + ".log")
        record = {"suite": suite, "label": label, "argv": list(map(str, argv)), "cwd": str(cwd), "log": str(log)}
        self.receipt["commands"].append(record)
        start = time.monotonic()
        print("\nRunning", suite, label, flush=True)
        with log.open("w") as stream:
            try:
                with subprocess.Popen(record["argv"], cwd=cwd, env=self.env, stdout=subprocess.PIPE,
                                      stderr=subprocess.STDOUT, text=True, errors="replace") as process:
                    for line in process.stdout:
                        stream.write(line)
                        stream.flush()
                        print(line, end="", flush=True)
                    record["exit_code"] = process.wait()
            except OSError as exc:
                record.update(exit_code=None, error=str(exc))
                raise
            finally:
                record["seconds"] = time.monotonic() - start
        if record["exit_code"]:
            raise RuntimeError(f"{suite}/{label} exited {record['exit_code']}; see {log}")
        return log

    def pytest(self, suite, targets, options=()):
        report = self.out / (suite + ".xml")
        report.unlink(missing_ok=True)
        argv = [sys.executable, "-m", "pytest", "-q", "-rs", "-p", "no:cacheprovider",
                "--maxfail=" + str(self.args.maxfail), "--junitxml=" + str(report), *targets, *options]
        try:
            log = self.run(suite, "pytest", argv)
        finally:
            if report.exists():
                cases = list(ET.parse(report).getroot().iter("testcase"))
                skips = [{"name": c.get("classname", "") + "." + c.get("name", ""), "reason": c.find("skipped").get("message", "")}
                         for c in cases if c.find("skipped") is not None]
                summary = {"tests": len(cases), "skipped": skips, "failures": sum(c.find("failure") is not None for c in cases),
                           "errors": sum(c.find("error") is not None for c in cases), "junit": str(report)}
                summary["passed"] = summary["tests"] - len(skips) - summary["failures"] - summary["errors"]
                self.receipt["suites"][suite]["pytest"] = summary
        summary = self.receipt["suites"][suite]["pytest"]
        text = log.read_text()
        summary["deselected"] = sum(map(int, re.findall(r"(\d+) deselected", text)))
        if summary["passed"] == 0:
            raise RuntimeError("No passing executed tests")
        if suite == "frontend":
            optional = {
                ('python_frontend.tests.test_cowling_end_to_end.test_cowling_spectrum_on_causal_eos_yields_f_and_p1_modes', 'inputs/raw_compose/BBB_BHF2 not staged (M0 not run)'),
                ('python_frontend.tests.test_cowling_end_to_end.test_cowling_spectrum_frequency_brackets_are_independent', 'inputs/raw_compose/BBB_BHF2 not staged (M0 not run)'),
                ('python_frontend.tests.test_cowling_end_to_end.test_cowling_rejects_superluminal_eos_with_causality_error', 'inputs/raw_compose/APR_APR not staged (M0 not run)'),
                ('python_frontend.tests.test_e390_10b_tensor_model.test_cold_slice_read_compose_leaves_q_full_empty', 'inputs/raw_compose not staged (E390-00)'),
                ('python_frontend.tests.test_m10_generic_axes.test_real_RG_SLY4_passes_slice_check', 'inputs/raw_compose not staged (M0 not run in this environment)'),
                ('python_frontend.tests.test_m10_generic_axes.test_real_RG_KDE0v1_passes_slice_check', 'inputs/raw_compose not staged (M0 not run in this environment)'),
                ('python_frontend.tests.test_m7_fail_closed.test_m7_native_pipeline_readback_passes_for_composition_dropped_table', 'inputs/raw_compose not staged (M0 not run in this environment)'),
                ('python_frontend.tests.test_wigner_seitz_reconstruction.test_spg_m1_wigner_seitz_reconstruction_closes_c3_c4', 'inputs/raw_compose/SPG_M1 not staged (M0 not run in this environment)'),
                ('python_frontend.tests.test_wigner_seitz_reconstruction.test_spg_m1_wigner_seitz_preserves_provider_cluster_abundance', 'inputs/raw_compose/SPG_M1 not staged (M0 not run in this environment)'),
            }
            if any((x["name"], x["reason"]) not in optional for x in summary["skipped"]):
                raise RuntimeError("Unexpected frontend skips; only named optional raw CompOSE input checks are allowed")
        if suite == "rkte" and summary["skipped"]:
            raise RuntimeError("RKTE fixture skips are not accepted")
        if suite == "full-gr":
            expected = 0 if self.env.get("G22_PACKET_ROOT") else 6
            if len(summary["skipped"]) != expected or any(
                    "test_rotating_equilibrium" not in x["name"] or "G22 actual source packet not configured" not in x["reason"]
                    for x in summary["skipped"]):
                raise RuntimeError("Unexpected full-GR skips; only six unconfigured G22 packet checks are allowed")

    def execute(self, suite):
        if suite == "frontend":
            dist = self.out / "dist"
            self.run(suite, "package-build", [sys.executable, "-m", "build", "--wheel", "--sdist", "--outdir", dist])
            distributions = sorted(dist.glob("*.whl")) + sorted(dist.glob("*.tar.gz"))
            if len(list(dist.glob("*.whl"))) != 1 or len(list(dist.glob("*.tar.gz"))) != 1:
                raise RuntimeError("Expected exactly one freshly built wheel and source distribution")
            self.env["N10_DIST"] = str(dist)
            self.receipt["suites"][suite]["distributions"] = {p.name: sha(p) for p in distributions}
            script = ("import importlib.util,pathlib; "
                      "p=pathlib.Path('fortran_eos/build_support.py').resolve(); "
                      "s=importlib.util.spec_from_file_location('build_support',p); "
                      "b=importlib.util.module_from_spec(s); s.loader.exec_module(b); "
                      "print('NATIVE_EOS_DIRECTORY='+str(b.ensure(p.parent.parent,'eos')))")
            log = self.run(suite, "native-eos", [sys.executable, "-c", script])
            directory = Path(next(x.split("=", 1)[1] for x in log.read_text().splitlines()
                                  if x.startswith("NATIVE_EOS_DIRECTORY=")))
            self.env["COMPOSE_EOS_FORTRAN_EXE"] = str(directory / "compose_eos_fortran")
            self.receipt["suites"][suite]["eos_build_manifest"] = str(directory / "build_manifest.json")
            self.pytest(suite, ["python_frontend/tests", "pipeline/tests"],
                        ["--ignore=python_frontend/tests/full_gr", "--ignore-glob=**/test_rkte_*.py"])
        elif suite == "full-gr":
            directory = self.out / "full_gr"
            directory.mkdir(exist_ok=True)
            files = fortran_order(sorted((ROOT / "fortran_modes/src").rglob("*.f90")))
            lib = directory / "libfullgr.so"
            self.run(suite, "compile", ["gfortran", "-O2", "-fPIC", "-shared", "-fcheck=all", "-ffree-line-length-none",
                                       "-J", directory, *files, "-o", lib], directory)
            for name in ("G02", "G03", "G04", "G05", "G06", "G07", "G08", "G09", "G10", "G11", "G20", "G21", "G25"):
                self.env[name + "_NATIVE_KERNEL"] = str(lib)
            self.env.update(G12_LOW_NATIVE=str(lib), G12_SCALED_NATIVE=str(lib))
            self.receipt["suites"][suite]["native"] = {"sources": [str(f.relative_to(ROOT)) for f in files], "sha256": sha(lib)}
            self.pytest(suite, ["python_frontend/tests/full_gr"])
        elif suite == "rkte":
            fixtures, blocks = ROOT / "package_inputs/sfho", ROOT / "package_inputs/internal11/N192_K12_U20.npz"
            for path in (fixtures / "beta_slices.json", fixtures / "sfho_slices.npy", blocks):
                if not path.is_file():
                    raise FileNotFoundError("Required source-locked fixture: " + str(path))
            lib = self.out / "librkte_helm.so"
            self.run(suite, "compile", ["g++", "-O3", "-std=c++17", "-shared", "-fPIC",
                                       ROOT / "validation/rkte_internal10/rkte_helm_eval.cpp", "-o", lib])
            self.env.update({k: str(fixtures) for k in ("RKTE10_DATA", "RKTE13_DATA", "RKTE15_DATA")})
            self.env.update(RKTE11_BLOCKS=str(blocks), RKTE_HELM_LIB=str(lib))
            self.receipt["suites"][suite]["native_sha256"] = sha(lib)
            targets = [str(p.relative_to(ROOT)) for p in sorted((ROOT / "python_frontend/tests").glob("test_rkte_*.py"))]
            self.pytest(suite, targets, ["-k", "not test_actual_campaign"])
        elif suite == "legacy":
            directory, index = self.out / "legacy", 0
            while directory.exists():
                index += 1
                directory = self.out / ("legacy-" + str(index))
            self.receipt["suites"][suite]["directory"] = str(directory)
            shutil.copytree(ROOT / "legacy_ns_urca", directory, ignore=shutil.ignore_patterns("results", "solver", "__pycache__"))
            self.run(suite, "test", ["make", "test"], directory)
            self.run(suite, "check", ["make", "check"], directory)
            analysis = json.loads((directory / "results/analysis.json").read_text())
            self.receipt["suites"][suite]["analysis"] = {k: analysis[k] for k in ("count", "passed", "failures")}
            if analysis["count"] != 1284 or analysis["passed"] != 1284 or analysis["failures"]:
                raise RuntimeError("Legacy finite campaign did not pass all 1,284 checks")
        elif suite == "native-maxwell":
            script = ("import importlib.util,pathlib; "
                      "p=pathlib.Path('fortran_eos/build_support.py').resolve(); "
                      "s=importlib.util.spec_from_file_location('build_support',p); "
                      "b=importlib.util.module_from_spec(s); s.loader.exec_module(b); "
                      "print('NATIVE_SOLVER_DIRECTORY='+str(b.ensure(p.parent.parent,'solver')))")
            log = self.run(suite, "build", [sys.executable, "-c", script])
            build = Path(next(x.split("=", 1)[1] for x in log.read_text().splitlines() if x.startswith("NATIVE_SOLVER_DIRECTORY=")))
            objects = [p for p in sorted((build / "obj").glob("*.o")) if p.stem not in ("case_driver", "cell_solve")]
            with tempfile.TemporaryDirectory(prefix="maxwell-", dir=self.out) as temporary:
                temp = Path(temporary)
                cwd = temp / "oscillation_source/solutions"
                cwd.mkdir(parents=True)
                (temp / "dist").mkdir()
                for name in ("cell_checks", "maxwell_checks", "maxwell_table_checks"):
                    exe = temp / name
                    self.run(suite, "compile-" + name, ["gfortran", "-std=f2018", "-O2", "-ffree-line-length-none",
                             "-fimplicit-none", "-fcheck=all", "-I", build / "mod",
                             ROOT / "oscillation_source/solutions/tests_fortran" / (name + ".f90"), *objects, "-o", exe], temp)
                    self.run(suite, name, [exe], cwd)
            self.receipt["suites"][suite]["build_manifest"] = str(build / "build_manifest.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=(*SUITES, "all"), default="all")
    parser.add_argument("--output", type=Path, default=ROOT / "build/unified")
    parser.add_argument("--maxfail", type=int, default=0, help="pytest diagnostic stop count; zero runs the complete selected suite")
    args = parser.parse_args()
    if args.maxfail < 0:
        parser.error("--maxfail must be nonnegative")
    runner = Runner(args)
    try:
        for suite in SUITES if args.suite == "all" else (args.suite,):
            result = runner.receipt["suites"][suite] = {}
            try:
                runner.execute(suite)
                result["status"] = "passed_with_skips" if result.get("pytest", {}).get("skipped") else "passed"
            except Exception as exc:
                result.update(status="failed", error=str(exc))
                print(f"{suite}: {exc}", file=sys.stderr, flush=True)
    finally:
        after = sources()
        before = runner.receipt["source_sha256"]
        runner.receipt["changed_inputs"] = sorted(k for k in before.keys() | after.keys() if before.get(k) != after.get(k))
        failed = bool(runner.receipt["changed_inputs"]) or any(x.get("status") != "passed" and x.get("status") != "passed_with_skips"
                                                            for x in runner.receipt["suites"].values())
        runner.receipt["status"] = "failed" if failed else ("passed_with_skips" if any(
            x["status"] == "passed_with_skips" for x in runner.receipt["suites"].values()) else "passed")
        path = runner.out / "receipt.json"
        path.write_text(json.dumps(runner.receipt, indent=2) + "\n")
        print("Receipt:", path, "status:", runner.receipt["status"], flush=True)
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
