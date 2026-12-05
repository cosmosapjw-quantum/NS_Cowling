"""Portable CLI and bounded-check driver for the composite NS_Cowling payload."""
from __future__ import annotations
import argparse, importlib, json, os, subprocess, sys
from pathlib import Path
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent

def configure():
    sys.path.insert(0, str(ROOT / "python_frontend"))
    os.environ.setdefault("COMPOSE_EOS_FORTRAN_ROOT", str(ROOT))
    os.environ.setdefault("COMPOSE_MODES_SOURCE_ROOT", str(ROOT))
    os.environ.setdefault("COMPOSE_EOS_NATIVE_CACHE", str(ROOT / "build/native_cache"))
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(key, "1")
    (ROOT / "build").mkdir(exist_ok=True)
    os.environ["PYTHONPATH"] = str(ROOT / "python_frontend")

def build(kind):
    configure()
    if kind in ("eos", "cowling", "solver"):
        from compose_eos.native import ensure_native, build_support, project_root
        dest = ensure_native(kind)
        helper = build_support()
        ident = helper.identity(project_root(), kind)
        if not helper.valid(dest, kind, ident):
            raise RuntimeError("Original native build identity validation failed")
        data = json.loads((dest / "build_manifest.json").read_text())
        result = {"target": kind, "directory": str(dest), "key": data["key"],
                  "artifacts": {key: value["sha256"] for key, value in data["artifacts"].items()}}
    elif kind == "modes":
        from compose_modes.provenance import ensure_build
        result = ensure_build(ROOT / "build/full_gr_native")
    else:
        raise ValueError(kind)
    (ROOT / "build" / (kind + "_native_receipt.json")).write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))
    return 0

RKTE_TESTS = [f"python_frontend/tests/test_rkte_internal{i:02d}.py" for i in range(9,16)] + [
    "python_frontend/tests/test_rkte_angular_nc.py"]
FULL_GR_TESTS = [
    "python_frontend/tests/full_gr/test_conventions.py",
    "python_frontend/tests/full_gr/test_superfluid_flux.py",
    "python_frontend/tests/full_gr/test_superfluid_coupled.py::test_positive_entrainment_schur_complement_and_causal_rejection",
    "python_frontend/tests/full_gr/test_polar_operator.py::test_regular_center_and_artificial_pole",
    "python_frontend/tests/full_gr/test_polar_operator.py::test_fixed_frequency_interior_and_vacuum_handoff",
    "python_frontend/tests/full_gr/test_polar_operator.py::test_explicit_cowling_is_not_full_gr_weak_field",
    "python_frontend/tests/full_gr/test_axial_operator.py::test_axial_wave",
    "python_frontend/tests/full_gr/test_axial_operator.py::test_stationary",
    "python_frontend/tests/full_gr/test_equation_contract.py::test_radial_onshell_nontrivial_metric_and_matter",
]

def check(kind):
    configure()
    if kind == "api":
        from compose_eos.native import project_root
        from compose_modes.provenance import source_root, runtime_identity
        from compose_eos.package_provenance import execution_identity
        from compose_eos.rkte_bridge import load_source
        from compose_eos.rkte_helmholtz_fast import FastHelmholtzEOS
        from compose_eos.rkte_nc_angular import blocks
        from compose_modes import solve_spectrum, compute_response, track_branch
        from compose_cowling.cli import main
        assert project_root().is_dir() and source_root().is_dir()
        assert (project_root() / "fortran_eos/build.sh").is_file()
        identity = runtime_identity()
        origin = execution_identity()
        assert len(origin["execution_source_sha256"]) == 64
        assert origin["execution_source_file_count"] > 0
        if (project_root() / ".git").exists():
            assert origin["execution_source_kind"] == "git_checkout"
            assert len(origin["execution_commit"]) == len(origin["execution_tree"]) == 40
            assert isinstance(origin["execution_worktree_dirty"], bool)
        else:
            assert origin["execution_source_kind"] == "source_export"
            assert origin["execution_commit"] is None and origin["execution_tree"] is None
        for name in ("M2","M3"):
            eos, provenance = load_source(name)
            assert len(provenance["representation_sha256"]) == 64
        print(json.dumps({"check": "original_APIs_and_source_roots", "source_sha256": identity["code_sha256"],
                          "composition": origin, "anchor_inputs": ["M2","M3"]}, indent=2))
        return 0
    if kind == "stellar":
        build("cowling")
        tests = ["python_frontend/tests/test_native_polytrope_cowling_20261119.py"]
        options = []
    elif kind == "rkte":
        fixtures = ROOT / "package_inputs/sfho"
        blocks = ROOT / "package_inputs/internal11/N192_K12_U20.npz"
        lib = ROOT / "build/librkte_helm.so"
        for path in (fixtures/"beta_slices.json", fixtures/"sfho_slices.npy", blocks, lib):
            if not path.is_file():
                raise FileNotFoundError("Required finite-domain input or native kernel: " + str(path))
        for var in ("RKTE10_DATA","RKTE13_DATA","RKTE15_DATA"):
            os.environ[var] = str(fixtures)
        os.environ["RKTE11_BLOCKS"] = str(blocks)
        os.environ["RKTE_HELM_LIB"] = str(lib)
        tests = RKTE_TESTS
        options = ["-k", "not test_actual_campaign"]
    elif kind == "full-gr":
        tests = FULL_GR_TESTS
        options = []
    else:
        raise ValueError(kind)
    report = ROOT / "build/check_reports" / (kind + ".xml")
    report.parent.mkdir(parents=True, exist_ok=True)
    argv = [sys.executable,"-m","pytest","-q","-rs",*tests,*options,"--junitxml="+str(report)]
    completed = subprocess.run(argv, cwd=ROOT, env=os.environ.copy())
    if completed.returncode:
        return completed.returncode
    suites = ET.parse(report).getroot()
    skipped = sum(int(suite.attrib.get("skipped",0)) for suite in suites.iter("testsuite"))
    tests_run = sum(int(suite.attrib.get("tests",0)) for suite in suites.iter("testsuite"))
    if skipped or not tests_run:
        raise RuntimeError(f"Finite checks may not pass by missing-fixture skips: tests={tests_run}, skipped={skipped}")
    print(json.dumps({"scope":kind,"tests":tests_run,"skipped":skipped,
                      "stored_campaign_result_checks_run":False,"report":str(report)}))
    return 0

def main(argv=None):
    raw=list(sys.argv[1:] if argv is None else argv)
    routes={"eos":"compose_eos.cli","cowling":"compose_cowling.cli","modes":"compose_modes.cli",
            "rkte-bridge":"compose_eos.rkte_bridge","rkte-internal-validation":"compose_eos.rkte_internal_validation"}
    if raw and raw[0] in routes:
        configure()
        rest=raw[1:]
        if rest[:1]==["--"]:rest=rest[1:]
        if raw[0] in ("rkte-bridge","rkte-internal-validation"):
            return subprocess.run([sys.executable,"-m",routes[raw[0]],*rest],cwd=ROOT,env=os.environ.copy()).returncode
        return importlib.import_module(routes[raw[0]]).main(rest)
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    b = sub.add_parser("build"); b.add_argument("target", choices=("eos","cowling","solver","modes"))
    c = sub.add_parser("check"); c.add_argument("scope", choices=("api","stellar","rkte","full-gr"))
    sub.add_parser("integration-identity")
    for name in ("eos","cowling","modes","rkte-bridge","rkte-internal-validation"):
        q = sub.add_parser(name,add_help=False);q.add_argument("arguments",nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    configure()
    if args.action=="build": return build(args.target)
    if args.action=="check": return check(args.scope)
    if args.action=="integration-identity":
        from compose_eos.package_provenance import execution_identity
        print(json.dumps(execution_identity(),indent=2));return 0
    rest=args.arguments[1:] if args.arguments[:1]==["--"] else args.arguments
    if args.action in ("eos","cowling","modes"):
        return importlib.import_module("compose_"+args.action+".cli").main(rest)
    module="rkte_bridge" if args.action=="rkte-bridge" else "rkte_internal_validation"
    return importlib.import_module("compose_eos."+module).main(rest)

if __name__=="__main__":
    raise SystemExit(main())

