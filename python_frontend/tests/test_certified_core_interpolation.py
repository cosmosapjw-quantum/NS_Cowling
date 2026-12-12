"""End-to-end tests against unmodified, sealed historical native runs."""
import json
import math
from pathlib import Path
import shutil
import subprocess

import pytest

from compose_eos import interpolate_core
from compose_eos.cli import main

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = ROOT / "data/native_dense_interpolation_20261118/core"


def run(model="GM_GM1"):
    return ARCHIVE / model / model


def test_knot_and_inverse():
    knots = [float(x) for x in (run() / "generated/eos.nb").read_text().split()[2:]]
    points = [knots[0], knots[40], .223, knots[-1]]
    report = interpolate_core(run(), density=points)
    assert report["counts"] == {"OK": 1024}
    states = report["states"]
    assert [s["cell"] for s in states] == [0, 40, states[2]["cell"], 1023]
    assert interpolate_core(run(), density=[knots[40]], side="left")["states"][0]["cell"] == 39
    back = interpolate_core(run(), mu=[s["mu"] for s in states])
    for x, s, inv in zip(points, states, back["states"], strict=True):
        assert s["n"] == x
        assert math.isclose(x, inv["n"], rel_tol=2e-12)
        assert math.isclose(s["mu"] * x, s["pressure"] + s["epsilon"], rel_tol=1e-15)
        assert 0 < s["chi"] <= 1
    assert report["max_euler_relative"] < 1e-11


@pytest.mark.parametrize("model,kind", [
    ("BBB_BHF2", "SOURCE_BREAK"), ("RG_SLY4", "MUON_ONSET"),
    ("RG_KDE0v1", "MUON_ONSET"), ("APR_APR", "PHASE_CHANGE")])
def test_holes_never_bridged(model, kind):
    report = interpolate_core(run(model))
    assert report["coverage"] == "PARTIAL"
    cell = next(c for c in report["cells"] if c["status"] == kind)
    with pytest.raises(ValueError, match=kind):
        interpolate_core(run(model), density=[(cell["n0"] + cell["n1"]) / 2])
    with pytest.raises(ValueError, match=kind):
        interpolate_core(run(model), mu=[cell["mu0"]])


def test_acausal_secant_trap():
    with pytest.raises(ValueError, match="CAUSAL_AREA"):
        interpolate_core(run("APR_APR"), density=[.2, .869])


@pytest.mark.parametrize("x", [math.nextafter(.02, 0), math.nextafter(1., 2.), True,
                               math.nan, math.inf, "0.4"])
def test_invalid(x):
    with pytest.raises(ValueError):
        interpolate_core(run(), density=[x])


@pytest.mark.parametrize("path", ["request.nml", "generated/eos.compo", "generated/states.csv",
                                  "generated/RESULT.json", "DISPATCH.json"])
def test_drift(tmp_path, path):
    dest = shutil.copytree(run(), tmp_path / "run")
    p = dest / path
    p.write_text(p.read_text().replace("GM_GM1", "APR_APR") + "  ")
    with pytest.raises(ValueError):
        interpolate_core(dest, density=[.2])


def test_cli(capsys):
    assert main(["interpolate-core", str(run()), "--density", ".5"]) == 0
    assert json.loads(capsys.readouterr().out)["states"][0]["n"] == .5
    assert main(["interpolate-core", str(run()), "--density", "1.1"]) == 2
    assert "OUTSIDE" in capsys.readouterr().err


def test_analytic_cells(tmp_path):
    src = ROOT / "fortran_eos/src"
    probe = tmp_path / "check.f90"
    probe.write_text("""
program check
 use compose_eos_types, only: wp
 use compose_eos_core_interpolation
 implicit none
 type(core_cell)::c
 real(wp)::y(5)
 call prepare_cell(c,2._wp,4._wp,2._wp,4._wp,1._wp,7._wp)
 if(c%status/='OK')error stop 1
 call evaluate_cell(c,3._wp,'n',y)
 if(any(y/=[3._wp,3.5_wp,5.5_wp,3._wp,1._wp]))error stop 2
 call prepare_cell(c,1._wp,3._wp,1._wp,2._wp,.2_wp,2._wp)
 if(c%status/='CUBIC_CAUSALITY')error stop 3
 call prepare_cell(c,1._wp,2._wp,1._wp,nearest(1._wp,2._wp),.2_wp,.3_wp)
 if(c%status/='UNRESOLVED')error stop 4
end program
""")
    subprocess.run(["gfortran", "-std=f2018", "-ffree-line-length-none", "-fcheck=all",
                    "-ffpe-trap=invalid,zero,overflow", *[src / f"compose_eos_{name}.f90"
                    for name in ("types", "core_native", "core_interpolation")],
                    probe, "-o", "check"], cwd=tmp_path, check=True)
    subprocess.run([tmp_path / "check"], cwd=tmp_path, check=True)


@pytest.mark.parametrize("points", [{.2: True}, {.2, .3}, b"0.2", ""])
def test_ordered_query_only(points):
    with pytest.raises(ValueError, match="iterable"):
        interpolate_core(run(), density=points)


def test_legacy_evidence_type(tmp_path):
    dest = shutil.copytree(run(), tmp_path / "run")
    path = dest / "DISPATCH.json"
    record = json.loads(path.read_bytes())
    record["evidence"]["native_result"]["native_readback"] = 1
    path.write_text(json.dumps(record))
    with pytest.raises(ValueError, match="evidence"):
        interpolate_core(dest)


@pytest.mark.parametrize("name,why", [("eos.compo", "phase"), ("eos.thermo", "lepton")])
def test_semantics_after_rehash(tmp_path, name, why):
    import hashlib

    dest = shutil.copytree(run("APR_APR"), tmp_path / "run")
    path = dest / "DISPATCH.json"
    record = json.loads(path.read_bytes())
    data = dest / "generated" / name
    if name == "eos.compo":
        data.write_text(data.read_text().replace(" 8 4 ", " 6 4 "))
    else:
        lines = data.read_text().splitlines()
        first = lines[1].split()
        first[6] = "0.0"  # Q4 contradicts the nonzero electron density
        lines[1] = " ".join(first)
        data.write_text("\n".join(lines) + "\n")
    record["evidence"]["output_sha256"][name] = hashlib.sha256(data.read_bytes()).hexdigest()
    path.write_text(json.dumps(record))
    with pytest.raises(ValueError, match=why):
        interpolate_core(dest)


@pytest.mark.parametrize("params,reason", [
    ("model='GM_GM1',family='core',n_min=NaN,n_max=1", "nonfinite core"),
    ("model='SPG_M1',family='spg',sigma0=NaN,surface_b=1,n_points=17", "nonfinite SPG"),
    ("model='GPPVA_DD2',family='tf',n_density=3,densities=.1,.2,.3,n_mesh=1,meshes=8",
     "invalid TF mesh or density"),
    # A zero density also blocks allocation if the early workspace check regresses.
    ("model='GPPVA_DD2',family='tf',n_density=3,densities=0,.02,.03,n_mesh=1,meshes=7947",
     "TF mesh exceeds"),
])
def test_native_request_preflight(tmp_path, params, reason):
    from compose_eos.native import ensure_native

    request = tmp_path / "request.nml"
    request.write_text(f"&generation {params} /\n")
    dest = tmp_path / "generated"
    job = subprocess.run([ensure_native("eos") / "compose_eos_generate", request, dest],
                         capture_output=True, text=True, timeout=10)
    assert job.returncode != 0
    assert reason in (dest / "FAILURE.txt").read_text()
    assert not any((dest / name).exists() for name in ("RESULT.json", "attempts.csv", "eos.nb"))
