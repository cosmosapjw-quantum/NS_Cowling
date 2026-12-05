"""The generator wrapper selects the named executable from qualified outputs."""
from pathlib import Path
import json
import os
import shlex
import shutil
import subprocess
import sys

import pytest


ROOT = Path(__file__).resolve().parents[3]
OUTPUTS = (
    "compose_eos_fortran",
    "compose_eos_generate",
    "compose_eos_import_cold_table",
    "nv_hf_probe",
    "nv_profile_verify",
)


@pytest.fixture
def dispatch_checkout(tmp_path, monkeypatch):
    root = tmp_path / "checkout with spaces"
    native = root / "fortran_eos"
    native.mkdir(parents=True)
    wrapper = native / "run-generator.sh"
    shutil.copy2(ROOT / "fortran_eos/run-generator.sh", wrapper)
    helper = native / "build_support.py"
    helper.write_text(
        "from pathlib import Path\n"
        "import json, sys\n"
        "root = Path(__file__).resolve().parents[1]\n"
        "assert sys.argv[1:] == ['ensure', 'eos', '--root', str(root)]\n"
        "config = json.loads(Path(__file__).with_name('returns.json').read_text())\n"
        "print('\\n'.join(config['paths']), flush=True)\n"
        "raise SystemExit(config['exit_code'])\n"
    )
    outputs = root / "cache with spaces"
    outputs.mkdir()
    paths = []
    for name in OUTPUTS:
        path = outputs / name
        path.write_text(
            "#!/bin/sh\n"
            f"printf '%s\\n' {shlex.quote(name)} \"$@\" > \"$DISPATCH_TRACE\"\n"
        )
        path.chmod(0o755)
        paths.append(str(path))
    config_path = native / "returns.json"
    config = {"paths": paths, "exit_code": 0}
    config_path.write_text(json.dumps(config))
    trace = root / "called arguments.txt"
    monkeypatch.delenv("COMPOSE_EOS_NATIVE_BUILD_DIR", raising=False)
    monkeypatch.setenv("COMPOSE_EOS_BUILD_PYTHON", sys.executable)
    monkeypatch.setenv("DISPATCH_TRACE", str(trace))
    return wrapper, config_path, config, trace


def _run(wrapper):
    return subprocess.run(
        ["bash", str(wrapper), "request with spaces.nml", "output with spaces"],
        env=dict(os.environ), capture_output=True, text=True,
    )


def test_generator_selected_by_name_among_all_native_outputs(dispatch_checkout):
    wrapper, _, _, trace = dispatch_checkout
    result = _run(wrapper)
    assert result.returncode == 0, result.stdout + result.stderr
    assert trace.read_text().splitlines() == [
        "compose_eos_generate", "request with spaces.nml", "output with spaces",
    ]


@pytest.mark.parametrize("invalid", ["missing", "duplicate", "not_executable"])
def test_invalid_generator_selection_is_rejected(dispatch_checkout, invalid):
    wrapper, config_path, config, trace = dispatch_checkout
    generator = next(path for path in config["paths"]
                     if Path(path).name == "compose_eos_generate")
    if invalid == "missing":
        config["paths"].remove(generator)
    elif invalid == "duplicate":
        config["paths"].append(generator)
    else:
        Path(generator).chmod(0o644)
    config_path.write_text(json.dumps(config))
    result = _run(wrapper)
    assert result.returncode != 0
    assert "compose_eos_generate" in result.stderr
    assert not trace.exists()


def test_ensure_failure_stops_dispatch_without_execution(dispatch_checkout):
    wrapper, config_path, config, trace = dispatch_checkout
    # Even plausible output paths must not mask a failed ensure subprocess.
    config["exit_code"] = 23
    config_path.write_text(json.dumps(config))
    result = _run(wrapper)
    assert result.returncode == 23
    assert not trace.exists()
