"""Run with python -I check_install.py INSTALLED_TARGET WHEEL from outside the checkout."""
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

target, wheel = (Path(v).resolve(strict=True) for v in sys.argv[1:])
sys.path.insert(0, str(target))
from compose_modes import multifluid, superfluid_coupled, superfluid_radial, superfluid_regions, superfluid_tracking

modules = [multifluid, superfluid_coupled, superfluid_radial, superfluid_regions, superfluid_tracking]
assert all(Path(module.__file__).resolve().is_relative_to(target) for module in modules)
src = target / "share/compose-modes/fortran_modes/src"
with tempfile.TemporaryDirectory() as tmp:
    lib = Path(tmp) / "superfluid.so"
    subprocess.run(["gfortran", "-shared", "-fPIC", str(src/"matter/multifluid.f90"),
                    str(src/"perturbations/superfluid_blocks.f90"), "-o", str(lib)], cwd=tmp, check=True)
    native = multifluid.NativeMultiFluid(lib)
    model = multifluid.MultiFluidEOS((939.,939.), ((1024.,904.),(904.,1384.)), 0., 6e8)
    speeds = native.evaluate(model,[.128,.032])["sound_speed_squared"]
    assert max(abs(speeds-model.state([.128,.032]).sound_speed_squared)) < 1e-12
    assert native.lib.gr_superfluid_contact
star = superfluid_coupled.kr3_background()
probe = superfluid_coupled.CoupledCore(star, superfluid_coupled.CoreMaterial(.04,.2), steps=128)
mode = probe.mode(.11247-.000058j)
assert mode["root_success"] and mode["matrix_residual"] < 1e-10
assert abs(complex(*mode["k"])-(.112434159-.0000566338j)) < 1e-8
print(json.dumps({"wheel":wheel.name, "wheel_sha256":hashlib.sha256(wheel.read_bytes()).hexdigest(),
    "installed_imports":[module.__name__ for module in modules], "native_sound_speed_squared":speeds.tolist(),
    "coupled_pole":mode, "scope":"isolated installed research modules and native source consumers"}, indent=2))
