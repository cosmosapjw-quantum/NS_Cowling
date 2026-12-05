"""Installed application launcher; numerical equations remain in the recovered engines.

Each distribution contains a private copy to allow independent installation/removal.
All computation takes place in an explicit, writable experiment directory.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time


HERE = Path(__file__).resolve().parent
SPEC_PATH = HERE / "application.json"
PAYLOAD = HERE / "payload"
MARKER = ".rkte-workspace.json"


def load_spec():
    return json.loads(SPEC_PATH.read_text(encoding="utf-8"))


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def file_sha256(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def initialise(destination, spec):
    destination = Path(destination).expanduser().resolve()
    if destination.exists() and any(destination.iterdir()):
        raise ValueError(f"Experiment directory is not empty: {destination}. Choose a new directory.")
    shutil.copytree(PAYLOAD, destination, dirs_exist_ok=True)
    write_json(destination / MARKER, {
        "application": spec["id"], "version": spec["version"],
        "source_digest": spec["source_digest"],
    })
    for directory in spec.get("directories", ["build", "data", "results", "logs", "figures"]):
        (destination / directory).mkdir(parents=True, exist_ok=True)
    return destination


def workspace(value, spec):
    path = Path(value).expanduser().resolve()
    marker = path / MARKER
    if not marker.is_file():
        raise ValueError(f"Initialise this experiment first: {spec['command']} init {path}")
    state = json.loads(marker.read_text(encoding="utf-8"))
    if (state.get("application"), state.get("version"), state.get("source_digest")) != (
        spec["id"], spec["version"], spec["source_digest"]
    ):
        raise ValueError("This experiment belongs to a different application or source revision.")
    return path


def environment(step=None):
    env = os.environ.copy()
    # Respect an explicit user choice; avoid nested overthreading by default.
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        env.setdefault(key, "1")
    env["PYTHONNOUSERSITE"] = "1"
    env.update((step or {}).get("env", {}))
    return env


def command_argv(step):
    argv = [str(x) for x in step["argv"]]
    if argv[0] in ("{python}", "python", "python3"):
        argv[0] = sys.executable
    elif argv[0] in ("c++", "g++") and os.environ.get("CXX"):
        # CXX is an executable, not an implicitly interpreted shell fragment.
        argv[0] = os.environ["CXX"]
    return argv


def execute(step, root, category, default_timeout=120):
    argv = command_argv(step)
    cwd = root / step.get("cwd", ".")
    (root / "logs" / "package").mkdir(parents=True, exist_ok=True)
    name = step["name"].replace("/", "_").replace(" ", "_")
    log = root / "logs" / "package" / f"{category}_{name}.log"
    start = time.perf_counter()
    record = {"name": step["name"], "argv": argv, "cwd": str(cwd), "log": str(log)}
    for key in ("kind", "scientific_claim"):
        if key in step:
            record[key] = step[key]
    for output in step.get("outputs", []):
        (cwd / output).parent.mkdir(parents=True, exist_ok=True)
    stdout_path = step.get("stdout")
    if stdout_path:
        (cwd / stdout_path).parent.mkdir(parents=True, exist_ok=True)
    try:
        with log.open("w", encoding="utf-8") as stream:
            if stdout_path:
                with (cwd / stdout_path).open("w", encoding="utf-8") as output:
                    result = subprocess.run(argv, cwd=cwd, env=environment(step), stdout=output,
                                            stderr=stream, timeout=step.get("timeout", default_timeout))
            else:
                result = subprocess.run(argv, cwd=cwd, env=environment(step), stdout=stream,
                                        stderr=subprocess.STDOUT, timeout=step.get("timeout", default_timeout))
        record["exit_code"] = result.returncode
        record["status"] = "passed" if result.returncode == 0 else "failed"
        if result.returncode == 0:
            missing = [p for p in step.get("outputs", []) if not (cwd / p).is_file()]
            if missing:
                record.update(status="failed", exit_code=2, missing_outputs=missing)
    except subprocess.TimeoutExpired:
        record.update(status="timeout", exit_code=124)
    except OSError as error:
        record.update(status="environment_error", exit_code=127, error=str(error))
    record["seconds"] = time.perf_counter() - start
    if record["status"] != "passed" and log.exists():
        record["log_tail"] = log.read_text(encoding="utf-8", errors="replace")[-5000:]
    return record


def build_fingerprint(step, root):
    argv = command_argv(step)
    executable = shutil.which(argv[0]) or argv[0]
    try:
        version = subprocess.check_output([executable, "--version"], stderr=subprocess.STDOUT,
                                          timeout=10).decode(errors="replace").splitlines()[0]
    except (OSError, subprocess.SubprocessError):
        version = "unavailable"
    tool_versions = {}
    for tool in step.get("tools", []):
        invocation = [tool] if isinstance(tool, str) else list(tool)
        invocation = command_argv({"argv": invocation})
        resolved = shutil.which(invocation[0]) or invocation[0]
        try:
            value = subprocess.check_output([resolved, *invocation[1:], "--version"], stderr=subprocess.STDOUT,
                                            timeout=10).decode(errors="replace").splitlines()[0]
        except (OSError, subprocess.SubprocessError):
            value = "unavailable"
        tool_versions[" ".join(invocation)] = {"executable": resolved, "version": value}
    build_environment = {name: os.environ.get(name) for name in ["CC", "CXX", "CFLAGS", "CXXFLAGS", "FC", "FFLAGS", "RUSTFLAGS", "CARGO_ENCODED_RUSTFLAGS", "CARGO_BUILD_TARGET"]}
    digest = hashlib.sha256(json.dumps({"step": step, "argv": argv, "compiler": executable,
                                       "version": version, "tools": tool_versions, "build_environment": build_environment,
                                       "environment": step.get("env", {})},
                                      sort_keys=True).encode())
    inputs = step.get("inputs", [])
    if not inputs:
        inputs = ["**/*.cpp", "**/*.h", "**/*.hpp", "**/*.rs", "**/Cargo.toml", "**/Cargo.lock"]
    paths = set()
    for pattern in inputs:
        paths.update(p for p in root.glob(pattern) if p.is_file() and
                     not any(part in {"target", ".git", "__pycache__"} for part in p.parts))
    for path in sorted(paths):
        digest.update(str(path.relative_to(root)).encode())
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(block)
    return digest.hexdigest()


def build(spec, root, force=False, targets=None):
    unknown = set(targets or []) - {step["name"] for step in spec.get("build", [])}
    if unknown:
        raise ValueError("Unknown build targets: " + ", ".join(sorted(unknown)))
    cache_path = root / "build" / "package-build-cache.json"
    cache = json.loads(cache_path.read_text()) if cache_path.exists() else {}
    records = []
    for step in spec.get("build", []):
        if targets and step["name"] not in targets:
            continue
        start = time.perf_counter()
        fingerprint = build_fingerprint(step, root)
        cwd = root / step.get("cwd", ".")
        outputs = step.get("outputs", [])
        saved = cache.get(step["name"], {})
        reusable = (outputs and not force and saved.get("fingerprint") == fingerprint and
                    all((cwd / output).is_file() for output in outputs))
        if reusable:
            # Hash output executables as well: an interrupted/manual rebuild cannot reuse stale metadata.
            reusable = all(file_sha256(cwd / output) ==
                           saved.get("output_sha256", {}).get(output) for output in outputs)
        if reusable:
            record = {"name": step["name"], "status": "cached", "exit_code": 0,
                      "seconds": time.perf_counter() - start, "fingerprint": fingerprint}
        else:
            record = execute(step, root, "build", default_timeout=600)
            record["fingerprint"] = fingerprint
            if record["status"] == "passed":
                cache[step["name"]] = {
                    "fingerprint": fingerprint,
                    "output_sha256": {output: file_sha256(cwd / output)
                                      for output in outputs},
                }
                write_json(cache_path, cache)
        records.append(record)
        if record["exit_code"] != 0:
            break
    write_json(root / "logs" / "package" / "build.json", records)
    return records


def check(spec, root):
    built = build(spec, root)
    records = []
    if all(record["exit_code"] == 0 for record in built):
        for step in spec.get("check", []):
            record = execute(step, root, "check", default_timeout=180)
            records.append(record)
            if record["exit_code"] != 0:
                break
    result = {"application": spec["id"], "build": built, "checks": records,
              "claim": "Declared finite checks only; this does not certify the full physical model."}
    result["passed"] = bool(records) and len(records) == len(spec.get("check", [])) and all(
        record["exit_code"] == 0 for record in built + records)
    write_json(root / "logs" / "package" / "checks.json", result)
    return result


def main(argv=None):
    spec = load_spec()
    parser = argparse.ArgumentParser(prog=spec["command"], description=spec["scientific_scope"])
    parser.add_argument("--version", action="version", version=spec["version"])
    sub = parser.add_subparsers(dest="action", required=True)
    sub.add_parser("info", help="Show source, physical scope, programs and prerequisites.")
    sub.add_parser("doctor", help="Inspect declared compiler and Python dependencies.")
    init = sub.add_parser("init", help="Copy the installed sources/inputs into a new experiment directory.")
    init.add_argument("destination")
    for name in ("build", "check", "run"):
        item = sub.add_parser(name)
        item.add_argument("--workdir", required=True)
        if name == "build":
            item.add_argument("--force", action="store_true")
            item.add_argument("--target", action="append")
        elif name == "run":
            item.add_argument("program", choices=sorted(spec.get("programs", {})))
            item.add_argument("arguments", nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    try:
        if args.action == "info":
            print(json.dumps(spec, indent=2, ensure_ascii=False)); return 0
        if args.action == "doctor":
            import importlib.util
            tools = {command_argv(step)[0] for step in spec.get("build", [])}
            for step in spec.get("build", []):
                for tool in step.get("tools", []):
                    tools.add(command_argv({"argv": [tool] if isinstance(tool, str) else tool})[0])
            tools = sorted(tools)
            modules = spec.get("python_modules", [])
            result = {"python": sys.version, "platform": sys.platform,
                      "tools": {tool: shutil.which(tool) for tool in tools},
                      "python_modules": {name: importlib.util.find_spec(name) is not None for name in modules},
                      "system_dependencies": spec.get("system_dependencies", [])}
            print(json.dumps(result, indent=2)); return 0
        if args.action == "init":
            print(initialise(args.destination, spec)); return 0
        root = workspace(args.workdir, spec)
        if args.action == "build":
            result = build(spec, root, args.force, args.target)
            print(json.dumps(result, indent=2)); return 0 if all(x["exit_code"] == 0 for x in result) else 1
        if args.action == "check":
            result = check(spec, root)
            print(json.dumps(result, indent=2)); return 0 if result["passed"] else 1
        if args.action == "run":
            built = build(spec, root)
            if any(record["exit_code"] != 0 for record in built):
                print(json.dumps(built, indent=2)); return 1
            arguments = args.arguments[1:] if args.arguments[:1] == ["--"] else args.arguments
            program = spec["programs"][args.program]
            program = {"argv": program} if isinstance(program, list) else program
            step = dict(program, name=args.program)
            step["argv"] = program["argv"] + arguments
            # User-launched scientific campaigns are not silently restricted to smoke-test timeouts.
            step.setdefault("timeout", None)
            result = execute(step, root, "run")
            print(json.dumps(result, indent=2)); return result["exit_code"]
    except (ValueError, OSError, KeyError) as error:
        print(f"{spec['command']}: {error}", file=sys.stderr); return 2


if __name__ == "__main__":
    raise SystemExit(main())
