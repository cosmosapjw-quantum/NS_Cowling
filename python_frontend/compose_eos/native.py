"""Build and invoke the Fortran EOS core through a stable subprocess protocol."""
from __future__ import annotations
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

class NativeExecutionError(RuntimeError):
    """A Fortran backend operation failed.

    Carries the structured `category` field emitted by the Fortran layer when
    available (e.g. the maxwell-transition command emits a stable §3/§4
    terminal-outcome identifier alongside the free-form message). This lets
    callers branch on a stable status without parsing exception text.
    """
    def __init__(self, message: str, *, category: str | None = None,
                 operation: str | None = None) -> None:
        super().__init__(message)
        self.category = category
        self.operation = operation

class NativeFeatureUnavailable(NotImplementedError):
    pass

def project_root() -> Path:
    # Explicit override is a deliberate user input; never search cwd or
    # arbitrary checkout ancestors from an installed package.
    override = os.environ.get("COMPOSE_EOS_FORTRAN_ROOT")
    here = Path(__file__).resolve()
    candidates = ([Path(override).expanduser().resolve()] if override else
        ([here.parents[2]] if here.parent.parent.name == "python_frontend" else
         [here.parents[1] / "share" / "compose-eos",
          Path(sys.prefix) / "share" / "compose-eos"]))
    # The RKTE distribution co-installs the original APIs and this exact source payload.
    # Native compilation still uses the upstream immutable user-cache implementation.
    if not override and here.parent.parent.name != "python_frontend":
        try:
            from importlib.resources import files
            candidates.insert(0, Path(str(files("rkte_ns_cowling").joinpath("payload"))))
        except (ImportError, TypeError):
            pass
    for root in candidates:
        if (root / "fortran_eos" / "build.sh").is_file():
            return root
    raise NativeExecutionError("Fortran source unavailable: no package source root",
                               category="SOURCE_UNAVAILABLE",operation="native_build")

def build_support(root=None):
    import importlib.util
    root=project_root() if root is None else Path(root)
    path=root/"fortran_eos"/"build_support.py"
    if not path.is_file():
        raise NativeExecutionError("Fortran source unavailable: "+str(path),
                                   category="SOURCE_UNAVAILABLE",operation="native_build")
    spec=importlib.util.spec_from_file_location("_compose_native_build_support",path)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def ensure_native(target):
    root=project_root();helper=build_support(root)
    try:
        return helper.ensure(root,target)
    except (helper.BuildError,OSError,ValueError) as exc:
        raise NativeExecutionError(str(exc),category=getattr(exc,"category","BLOCKED_ENV"),
                                   operation="native_build") from exc

def executable() -> Path:
    # Explicit legacy override remains available; not a qualified cache hit.
    override = os.environ.get("COMPOSE_EOS_FORTRAN_EXE")
    if override:
        exe = Path(override).expanduser().resolve()
        if exe.is_file() and os.access(exe,os.X_OK):
            return exe
        raise NativeExecutionError(f"COMPOSE_EOS_FORTRAN_EXE is not executable: {exe}",
                                   category="BLOCKED_ENV",operation="native_build")
    return ensure_native("eos") / "compose_eos_fortran"

def run_native(action: str, *args: str | os.PathLike[str]) -> dict[str, Any]:
    exe = executable()
    command = [str(exe), action, *(str(a) for a in args)]
    completed = subprocess.run(command, capture_output=True, text=True)
    lines = [line.strip() for line in completed.stdout.splitlines() if line.strip()]
    payload: dict[str, Any] = {}
    for line in reversed(lines):
        try:
            candidate = json.loads(line)
            if isinstance(candidate, dict):
                payload = candidate
                break
        except json.JSONDecodeError:
            continue
    # the structured category the Fortran layer attaches to structured failures
    # (e.g. maxwell-transition). None when the Fortran layer did not emit one.
    category = payload.get("category")
    op = payload.get("operation", action)
    if completed.returncode:
        raise NativeExecutionError(
            f"Fortran operation {action!r} failed with exit code {completed.returncode}: "
            f"{payload.get('message', completed.stderr.strip() or completed.stdout.strip())}",
            category=category, operation=op,
        )
    if payload.get("status") == "error":
        raise NativeExecutionError(
            str(payload.get("message", "unknown Fortran error")),
            category=category, operation=op,
        )
    return payload


def evaluate_ddrmf(model_id: str, rho_b_fm3: float) -> dict[str, Any]:
    """Evaluate a literature-parameterized cold DD-RMF beta-equilibrium state natively.

    The Fortran backend solves the scalar field, rearrangement self-energy,
    charge-neutral npe/mu branch and two explicitly distinct symmetry-energy
    definitions. Python only validates arguments and decodes the native JSON.
    """
    if not isinstance(model_id, str) or not model_id.strip():
        raise ValueError("model_id must be a non-empty string")
    try:
        density = float(rho_b_fm3)
    except (TypeError, ValueError) as exc:
        raise ValueError("rho_b_fm3 must be a finite positive number") from exc
    if not (density > 0.0):
        raise ValueError("rho_b_fm3 must be finite and positive")
    if density != density or density in (float("inf"), float("-inf")):
        raise ValueError("rho_b_fm3 must be finite and positive")
    return run_native("rmf-evaluate", model_id.strip(), format(density, ".17g"))
