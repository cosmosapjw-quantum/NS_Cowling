"""Public Python API backed by the native Fortran EOS reader/writer/verifier."""
from __future__ import annotations
import hashlib
import os
import json
import tempfile
from pathlib import Path
from .native import project_root as _package_source_root
from typing import Any
from .eos_data import EOSData
from .physical_domain import physical_domain_report
from .artifact import artifact, source_hashes, sha256, materialize, build_key, python_identity, atomic_json, canonical
from .native import executable, run_native, NativeFeatureUnavailable, NativeExecutionError

def read_compose(directory: str | Path) -> EOSData:
    """Read a cold 1-D CompOSE slice with the Fortran reader."""
    source = Path(directory).expanduser().resolve()
    with tempfile.TemporaryDirectory(prefix="compose-eos-read-") as td:
        target = Path(td) / "internal"
        target.mkdir()
        run_native("read" if os.environ.get("COMPOSE_EOS_FORTRAN_EXE") else "read-internal", source, target)
        return EOSData.from_internal_directory(target, source_dir=str(source))

def write_compose(directory: str | Path, data: EOSData, copy_from: str | Path | None = None, *,
                  composition_tolerance: float = 2e-3) -> None:
    """Write a complete CompOSE table using the Fortran backend."""
    if data.nT > 1 or data.nYq > 1:
        raise NativeFeatureUnavailable(
            "multidimensional CompOSE writer is not implemented; refusing lossy serialization"
        )
    if data.composition_available and not data.composition_file_present:
        raise NativeFeatureUnavailable("composition values cannot be exported without an eos.compo sidecar")
    if any(int(value) != 0 for value in data.Iphase) and not data.composition_file_present:
        raise NativeFeatureUnavailable(
            "cannot export a phase-discontinuous barotrope without phase composition; "
            "non-default Iphase labels require an eos.compo sidecar"
        )
    del copy_from, composition_tolerance
    target = Path(directory).expanduser().resolve()
    target.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="compose-eos-write-") as td:
        internal = Path(td) / "internal"
        data.write_internal_directory(internal)
        run_native("write", internal, target)

def check_consistency(data: EOSData, verbose: bool = True, *,
                      algebraic_tolerance: float = 2e-6,
                      max_log_step_for_derivatives: float = 0.25,
                      cs2_tolerance: float = 1e-6,
                      composition_tolerance: float = 2e-5) -> dict[str, Any]:
    """Run native C1-C11 checks; C7-C9 are finite-difference diagnostics."""
    del verbose
    if (algebraic_tolerance != 2e-6 or max_log_step_for_derivatives != 0.25
        or cs2_tolerance != 1e-6 or composition_tolerance != 2e-5):
        raise NativeFeatureUnavailable("custom C1-C11 tolerances are not yet exposed by the Fortran CLI")
    with tempfile.TemporaryDirectory(prefix="compose-eos-verify-") as td:
        directory = Path(td) / "internal"
        data.write_internal_directory(directory)
        output = Path(td) / "report.json"
        run_native("verify-csv", directory, output)
        raw = json.loads(output.read_text(encoding="utf-8"))
    c1 = {"temperature_mev": data.temperature_mev, "maxQ2": raw["C1_max_Q2"],
          "maxQ6mQ7": raw["C1_max_Q6_minus_Q7"], "maxmul": raw["C1_max_mu_l"],
          "pass_": raw["C1"]["pass"]}
    c2 = {"applicable": raw["C2"]["applicable"], "max_rel": raw["C2_max_relative_residual"],
          "pass_": raw["C2"]["pass"], "basis": "Fortran CompOSE thermodynamic closure"}
    def composition_check(name: str):
        key = "C3_max_absolute_residual" if name == "C3" else "C4_max_absolute_residual"
        item = raw[name]
        return {"status": item["status"], "max_abs": raw[key], "pass_": item.get("pass")}
    c5 = {"maxmul": raw["C1_max_mu_l"], "applicable": raw["C5"]["applicable"],
          "pass_": raw["C5"].get("pass")}
    c6 = {"min_dPdnb": raw["min_dP_dnb"], "min_delta_p": raw["min_delta_P"],
          "pass_": raw["C6"]["pass"]}
    def diagnostic(name: str):
        return {"max_rel": raw[name]["max_rel"], "n_points": raw[name]["n_points"],
                "status": "FINITE_DIFFERENCE_DIAGNOSTIC"}
    c10 = {"min_cs2": raw["min_cs2"], "max_cs2": raw["max_cs2"],
        "min_cs2_first_law": raw["min_cs2_first_law"], "max_cs2_first_law": raw["max_cs2_first_law"],
        "acausal_point_count": raw["acausal_point_count"],
        "acausal_point_count_first_law": raw["acausal_point_count_first_law"],
        "n_points": raw["derivative_points"], "pass_": raw["C10"]["pass"]}
    c11 = {"min_dmubdnb": raw["min_dmu_b_dnb"], "n_points": raw["derivative_points"],
           "pass_": raw["C11"]["pass"]}
    return {"C1":c1,"C2":c2,"C3":composition_check("C3"),"C4":composition_check("C4"),
        "C5":c5,"C6":c6,"C7":diagnostic("C7"),"C8":diagnostic("C8"),"C9":diagnostic("C9"),
        "C10":c10,"C11":c11,
        "overall":{"status":raw["overall"]["status"],"pass_":raw["overall"]["pass"],
            "failed_checks":[x for x in raw["failed_checks"].split(",") if x],
            "finite_primary_arrays":True,
            "note":"C7-C9 are diagnostics; the native hard gate is C1-C6/C10/C11."},
        "native_report":raw}

def compose_input_hashes(directory):
    directory=Path(directory).resolve()
    return {name:sha256(directory/name) if (directory/name).is_file() else None
            for name in ("eos.nb","eos.t","eos.yq","eos.thermo","eos.compo")}

def validate_normalized(path):
    import numpy as np
    a=np.genfromtxt(path,delimiter=",",names=True)
    a=np.atleast_1d(a)
    if len(a)<3: raise ValueError("Normalized EOS has too few rows")
    for k in a.dtype.names:
        if not np.all(np.isfinite(a[k])): raise ValueError("Nonfinite normalized EOS")
    for x,y,factor in (("n_b_fm3","n_b_m3",1e45),("pressure_mev_fm3","pressure_pa",1.602176634e32),
                        ("energy_mev_fm3","energy_j_m3",1.602176634e32),("mu_b_mev","mu_b_j",1.602176634e-13)):
        if not np.allclose(a[x]*factor,a[y],rtol=2e-14,atol=0):
            raise ValueError("Normalized EOS unit conversion mismatch: "+x)
    if not np.all(np.diff(a["n_b_fm3"])>0):
        raise ValueError("Invalid density ordering")
    return len(a)

def normalize_artifact(directory):
    directory=Path(directory).expanduser().resolve()
    root=_package_source_root()
    exe=executable()
    def spec():
        return {"input":compose_input_hashes(directory),"native_sha256":sha256(exe),
                "sources":source_hashes(root,["fortran_eos/src","fortran_eos/app","fortran_eos/build.sh","python_frontend/compose_eos"]),
                "compiler":build_key(exe) if not os.environ.get("COMPOSE_EOS_FORTRAN_EXE") else {"override":str(exe)},
                "python":python_identity(),"options":{"operation":"normalize","units":"CompOSE-MeV-fm/SI","seed":None}}
    def build(d):
        report=run_native("normalize",directory,d/"normalized.csv")
        if report.get("status")!="ok": raise ValueError("Native normalization did not succeed")
        atomic_json(d/"native.json",report)
    def validate(d):
        if validate_normalized(d/"normalized.csv")!=json.loads((d/"native.json").read_text())["n"]:
            raise ValueError("Normalized EOS row count mismatch")
    return artifact("eos-normalized",spec,build,validate,root=root)

def normalize_compose(directory: str | Path, output_csv: str | Path) -> Path:
    result=normalize_artifact(directory)
    target=materialize(result.path/"normalized.csv",Path(output_csv).expanduser().resolve())
    receipt=target.with_suffix(target.suffix+".artifact.json")
    ref=result.ref("normalized.csv")
    if not receipt.is_file() or receipt.read_bytes()!=canonical(ref)+b"\n":atomic_json(receipt,ref)
    return target

# Source-authoritative row selections admitted by E390-01C. Row numbers are
# 1-based positions in the immutable eos.nb source grid, not density thresholds.
_CORE_ONLY_SOURCE_SPECS: dict[str, dict[str, Any]] = {
    "APR_APR": {
        "first_row": 70, "last_row": 172, "source_n": 172,
        "first_core_nb_fm3": 0.085,
        "eos_nb_git_blob_sha1": "bca7ab3da8bf11ef13cde8ba8454c2bc0d616b4f",
        "expected_iphase": -1,
        "boundary_note": "Rows 1-69 are the source-attached BPS+SLy4 crust; preserve the 0.075959 to 0.085 fm^-3 source gap.",
    },
    "BBB_BHF2": {
        "first_row": 70, "last_row": 84, "source_n": 84,
        "first_core_nb_fm3": 0.16,
        "eos_nb_git_blob_sha1": "60725116001613f77384bf97e7cc4889af59145d",
        "expected_iphase": -1,
        "boundary_note": "Rows 1-69 are the source-attached BPS+SLy4 crust; preserve the 0.075959 to 0.16 fm^-3 source gap.",
    },
    "GM_GM1": {
        "first_row": 49, "last_row": 349, "source_n": 349,
        "first_core_nb_fm3": 0.048,
        "eos_nb_git_blob_sha1": "ca4454a9018e78dd24224faeac48c18138634503",
        "expected_iphase": 3,
        "boundary_note": "Use the source composition-support core rows; the CompOSE 1e-3 fm^-3 cutoff lies in the unsampled source gap.",
    },
    "RG_KDE0v1": {
        "first_row": 967, "last_row": 1240, "source_n": 1240,
        "first_core_nb_fm3": 0.04582369,
        "eos_nb_git_blob_sha1": "0af6fbac0213f60d640715674aa33601747d920f",
        "expected_iphase": 3,
        "boundary_note": "Model-local Iphase=3 is homogeneous matter; Iphase=4 rows are inhomogeneous and excluded.",
    },
    "RG_SLY4": {
        "first_row": 144, "last_row": 197, "source_n": 197,
        "first_core_nb_fm3": 0.05248075,
        "eos_nb_git_blob_sha1": "b3e1aa85c0f8e64930b04e67fd86016b64fdccc4",
        "expected_iphase": 3,
        "boundary_note": "Model-local Iphase=3 is homogeneous matter; Iphase=4 rows are inhomogeneous and excluded.",
    },
}


# E390-03B exact source support and model-specific crust-construction provenance.
# eos.nb Git blob identities are source authority; row limits are 1-based.
_CRUST_ONLY_SOURCE_SPECS: dict[str, dict[str, Any]] = {
    "SPG_M1": {"source_n":365,"last_nb_fm3":0.07413102413,"eos_nb_git_blob_sha1":"671e4c2b8fe5e77539cb4854586c153f81be3f31","method":"CLD","method_reference":"Scurto, Pais & Gulminelli, PRD 109, 103015 (2024), arXiv:2402.15548","expected_nadd":0},
    "SPG_M2": {"source_n":377,"last_nb_fm3":0.08912509381,"eos_nb_git_blob_sha1":"f9c032b24a2735547e7bf359906b678be5a63455","method":"CLD","method_reference":"Scurto, Pais & Gulminelli, PRD 109, 103015 (2024), arXiv:2402.15548","expected_nadd":0},
    "SPG_M3": {"source_n":366,"last_nb_fm3":0.07943282347,"eos_nb_git_blob_sha1":"5afee15e44ca5aa84145d0cf9c04889c99547b39","method":"CLD","method_reference":"Scurto, Pais & Gulminelli, PRD 109, 103015 (2024), arXiv:2402.15548","expected_nadd":0},
    "SPG_M4": {"source_n":375,"last_nb_fm3":0.0977237221,"eos_nb_git_blob_sha1":"47d96bf925e646e50a5c71da71ef372c7e4b941f","method":"CLD","method_reference":"Scurto, Pais & Gulminelli, PRD 109, 103015 (2024), arXiv:2402.15548","expected_nadd":0},
    "SPG_M5": {"source_n":363,"last_nb_fm3":0.07079457844,"eos_nb_git_blob_sha1":"c979d1ba6c4642496b0c9177c427899b2412c9ad","method":"CLD","method_reference":"Scurto, Pais & Gulminelli, PRD 109, 103015 (2024), arXiv:2402.15548","expected_nadd":0},
    "GPPVA_DD2": {"source_n":283,"last_nb_fm3":0.067000002,"eos_nb_git_blob_sha1":"d9238f1fdd0e3a580b689253d709cf4493c95358","method":"Thomas-Fermi","method_reference":"Grill et al., PRC 90, 045803 (2014), arXiv:1404.2753","expected_nadd":1},
    "GPPVA_DDME2": {"source_n":288,"last_nb_fm3":0.071999997,"eos_nb_git_blob_sha1":"8a068e43a31f5fd4e94b8091a0cd672ae40dc3a7","method":"Thomas-Fermi","method_reference":"Grill et al., PRC 90, 045803 (2014), arXiv:1404.2753","expected_nadd":1},
    "GPPVA_FSU2": {"source_n":269,"last_nb_fm3":0.054000001,"eos_nb_git_blob_sha1":"abf5acef150c448297fd0b02314c1dff168cfb42","method":"Thomas-Fermi","method_reference":"Grill et al., PRC 90, 045803 (2014), arXiv:1404.2753","expected_nadd":1},
    "GPPVA_FSU2H": {"source_n":300,"last_nb_fm3":0.086999997,"eos_nb_git_blob_sha1":"b5936f64781c2381585683ba69472b8e0d7cb24c","method":"Thomas-Fermi","method_reference":"Grill et al., PRC 90, 045803 (2014), arXiv:1404.2753","expected_nadd":1},
    "GPPVA_FSU2R": {"source_n":296,"last_nb_fm3":0.082999997,"eos_nb_git_blob_sha1":"756b25cc31d84d5c4124e3593fe0e122685e8ac3","method":"Thomas-Fermi","method_reference":"Grill et al., PRC 90, 045803 (2014), arXiv:1404.2753","expected_nadd":1},
    "GPPVA_NL3wrL55": {"source_n":298,"last_nb_fm3":0.082000002,"eos_nb_git_blob_sha1":"f829b08138181ea68c9e99adae5193a7d7308d75","method":"Thomas-Fermi","method_reference":"Grill et al., PRC 90, 045803 (2014), arXiv:1404.2753","expected_nadd":1},
    "GPPVA_TM1e": {"source_n":303,"last_nb_fm3":0.089000002,"eos_nb_git_blob_sha1":"e39714a8993e7aea62c1f880644cc46e60e6307d","method":"Thomas-Fermi","method_reference":"Grill et al., PRC 90, 045803 (2014), arXiv:1404.2753","expected_nadd":1},
    "GPPVA_TW": {'source_n': 289,
     'last_nb_fm3': 0.074000001,
     'eos_nb_git_blob_sha1': '1ae3b88523f9fcbe94ab6198cd2e6e99833b7c86',
     'method': 'Thomas-Fermi',
     'method_reference': 'Grill et al., PRC 90, 045803 (2014), arXiv:1404.2753',
     'expected_nadd': 1,
     'source_file_sha256': {'eos.nb': '8775fff862b03ebca7d3fb23536ae43e5c576e3a1bbed70dd161abbf85f0bd6d',
                            'eos.t': 'f0714e3794e527803c3d4eb7dcdfd7a5c09cfbe4c1938fff83ea9950720e72ad',
                            'eos.yq': 'f0714e3794e527803c3d4eb7dcdfd7a5c09cfbe4c1938fff83ea9950720e72ad',
                            'eos.thermo': '440293cd0a1ee55caaa029ef5b5b1db5240ecc3b697c51a288eb7125bc97de41',
                            'eos.compo': 'df43bf65190dacd23cec46f7a19b8a7bf2eaa473e756a302a22b27f7d6a8b387'},
     'outer_crust_provider': 'UNRESOLVED_BPS_BSk22',
     'bibliography_conflict': 'CompOSE page 212 names BPS; linked PDF names BSk22. The first 217 '
                              'thermodynamic and composition rows match the pinned DD2 outer segment.'},
}


_E390_02_COMPOSITION_AUDIT_PATH = Path("data/receipts/eos390_m0/E390-02_COMPOSITION_CLOSURE_SOURCE_RECONCILIATION_20261113.json")
_E390_02_COMPOSITION_AUDIT_GIT_BLOB_SHA1 = "419c00b3bf75bf13a41a58ce8edd99b91caaafaf"


def _git_blob_sha1(path: Path) -> str:
    raw = path.read_bytes()
    header = f"blob {len(raw)}\0".encode("ascii")
    return hashlib.sha1(header + raw).hexdigest()


def _sha256_files(directory: Path, names: tuple[str, ...]) -> dict[str, str]:
    result: dict[str, str] = {}
    for name in names:
        path = directory / name
        if path.is_file():
            result[name] = hashlib.sha256(path.read_bytes()).hexdigest()
    return result


def build_core_only(
    output_root: str | Path,
    *,
    source_root: str | Path | None = None,
    model_ids: list[str] | tuple[str, ...] | None = None,
) -> list[dict[str, Any]]:
    """Build source-authoritative standalone core-only CompOSE tables natively.

    The builder only selects rows fixed by E390-01C. All thermodynamic and
    composition data are read, sliced and written by Fortran. Python performs
    source identity checks, paths, native invocation, readback comparisons,
    hashes and receipt serialization. Existing output roots are never
    overwritten; failed attempts must use a new versioned path.
    """
    import math
    import numpy as np

    repo_root = _package_source_root()
    inputs = Path(source_root).expanduser().resolve() if source_root is not None else (
        repo_root / "eos_generator" / "eos_data"
    )
    target_root = Path(output_root).expanduser().resolve()
    if target_root.exists():
        raise FileExistsError(
            f"core-only output root already exists; use a fresh attempt path: {target_root}"
        )
    if not inputs.is_dir():
        raise FileNotFoundError(f"core-only source root does not exist: {inputs}")

    selected = list(_CORE_ONLY_SOURCE_SPECS) if model_ids is None else list(model_ids)
    if not selected or len(selected) != len(set(selected)):
        raise ValueError("model_ids must be nonempty and contain no duplicates")
    unknown = [model for model in selected if model not in _CORE_ONLY_SOURCE_SPECS]
    if unknown:
        raise ValueError(f"models are not admitted for core-only construction: {unknown}")

    target_root.mkdir(parents=True, exist_ok=False)
    receipts: list[dict[str, Any]] = []
    for model_id in selected:
        spec = _CORE_ONLY_SOURCE_SPECS[model_id]
        source_dir = inputs / model_id
        nb_path = source_dir / "eos.nb"
        if not source_dir.is_dir() or not nb_path.is_file():
            raise FileNotFoundError(
                f"missing source CompOSE directory or eos.nb for {model_id}: {source_dir}"
            )

        observed_git_blob = _git_blob_sha1(nb_path)
        if observed_git_blob != spec["eos_nb_git_blob_sha1"]:
            raise ValueError(
                f"{model_id} eos.nb Git blob identity mismatch: "
                f"expected {spec['eos_nb_git_blob_sha1']}, observed {observed_git_blob}"
            )

        input_files = _sha256_files(
            source_dir, ("eos.nb", "eos.t", "eos.yq", "eos.thermo", "eos.compo")
        )
        required = {"eos.nb", "eos.t", "eos.yq", "eos.thermo"}
        if not required.issubset(input_files):
            missing = sorted(required - set(input_files))
            raise FileNotFoundError(
                f"{model_id} is missing mandatory CompOSE source files: {missing}"
            )

        source = read_compose(source_dir)
        if source.n != spec["source_n"]:
            raise ValueError(
                f"{model_id} point count differs from E390-01C: "
                f"{source.n} != {spec['source_n']}"
            )
        if source.nT != 1 or source.nYq != 1 or not math.isclose(
            source.temperature_mev, 0.0, rel_tol=0.0, abs_tol=1e-12
        ):
            raise NativeFeatureUnavailable(
                f"{model_id} is not a single cold T=0/Yq slice; "
                "E390-10B multidimensional support is required"
            )

        first = int(spec["first_row"])
        last = int(spec["last_row"])
        if not math.isclose(
            float(source.nb[first - 1]),
            float(spec["first_core_nb_fm3"]),
            rel_tol=2e-10,
            abs_tol=1e-14,
        ):
            raise ValueError(
                f"{model_id} first admitted core density disagrees with E390-01C"
            )
        expected_phase = int(spec["expected_iphase"])
        if expected_phase >= 0:
            if not source.composition_file_present or not np.all(
                source.Iphase[first - 1:last] == expected_phase
            ):
                raise ValueError(
                    f"{model_id} admitted rows do not all carry Iphase={expected_phase}"
                )

        output_dir = target_root / model_id
        output_dir.mkdir(parents=False, exist_ok=False)
        native_report = run_native(
            "extract-core",
            source_dir,
            output_dir,
            str(first),
            str(last),
            str(spec["source_n"]),
            str(expected_phase),
        )
        if native_report.get("native_readback") != "PASS":
            raise NativeExecutionError(
                f"{model_id} native core-only write/readback was not certified"
            )

        core = read_compose(output_dir)
        row_slice = slice(first - 1, last)
        array_names = (
            "nb", "Q1", "Q2", "Q3", "Q4", "Q5", "Q6", "Q7", "q_extra",
            "Iphase", "Yn", "Yp", "Ye", "Ymu", "Aav", "Zav", "Yh",
            "row_status", "Yn_present", "Yp_present", "Ye_present",
            "Ymu_present", "Abar_present", "Zbar_present", "Yh_present",
            "C3_applicable", "C4_applicable",
        )
        for name in array_names:
            if not np.array_equal(
                getattr(core, name), getattr(source, name)[row_slice]
            ):
                raise NativeExecutionError(
                    f"{model_id} readback mismatch in {name}"
                )

        # The core-only scope is cold 1D. Q-extra slot 1 is represented by
        # q_extra and compared above; q_extra_full is only an auxiliary view
        # when Nadd=1. For Nadd>1 all additional slots are required and checked.
        for name in ("q_full", "q_extra_full"):
            required_tensor = (name == "q_full" and source.nYq > 1) or (
                name == "q_extra_full" and source.q_extra_count > 1
            )
            if not required_tensor:
                continue
            expected_tensor = np.asarray(getattr(source, name))
            actual_tensor = np.asarray(getattr(core, name))
            expected_slice = expected_tensor[..., row_slice]
            if actual_tensor.shape != expected_slice.shape or not np.array_equal(
                actual_tensor, expected_slice
            ):
                raise NativeExecutionError(
                    f"{model_id} readback mismatch in {name}"
                )

        if core.n != last - first + 1:
            raise NativeExecutionError(f"{model_id} core row count mismatch")
        if core.inb_start != source.inb_start + first - 1:
            raise NativeExecutionError(
                f"{model_id} original CompOSE density-row keys were not preserved"
            )
        scalar_names = (
            "mn", "mp", "Il", "temperature_mev", "charge_fraction_grid",
            "q_extra_count", "composition_file_present",
            "nT", "nYq", "t_first", "t_last",
            "yq_first", "yq_last", "selected_iT", "selected_iYq",
        )
        for name in scalar_names:
            if getattr(core, name) != getattr(source, name):
                raise NativeExecutionError(
                    f"{model_id} readback metadata mismatch in {name}"
                )
        expected_composition_available = bool(np.any(
            core.Yn_present | core.Yp_present | core.Ye_present | core.Ymu_present |
            core.Abar_present | core.Zbar_present | core.Yh_present
        ))
        if core.composition_available != expected_composition_available:
            raise NativeExecutionError(
                f"{model_id} composition_available is inconsistent with the sliced row-presence masks"
            )
        expected_beta_equilibrated = bool(np.max(np.abs(core.Q5)) < 1e-8)
        if core.beta_equilibrated != expected_beta_equilibrated:
            raise NativeExecutionError(
                f"{model_id} beta_equilibrated is inconsistent with the selected Q5 slice"
            )
        # For a one-point cold slice, CompOSE's mandatory eos.t/eos.yq files
        # are represented by the exact scalar value plus source index bounds
        # checked above. The optional NumPy axis views need only compare when
        # both readers materialize them; multi-point axes are fail-closed here.
        for name in ("t_axis", "yq_axis"):
            source_axis = np.asarray(getattr(source, name))
            core_axis = np.asarray(getattr(core, name))
            axis_size = source.nT if name == "t_axis" else source.nYq
            if axis_size > 1 and (source_axis.size == 0 or core_axis.size == 0):
                raise NativeExecutionError(f"{model_id} multi-point {name} was not materialized")
            if source_axis.size and core_axis.size and not np.array_equal(core_axis, source_axis):
                raise NativeExecutionError(f"{model_id} {name} values changed")

        # Diagnostics only: no physical repair, clipping, or source modification.
        physical_report = check_consistency(core)
        domain_report = physical_domain_report(core)
        output_names = (
            "eos.nb", "eos.t", "eos.yq", "eos.thermo", "eos.compo"
        )
        output_hashes = _sha256_files(output_dir, output_names)
        receipt: dict[str, Any] = {
            "schema": "ns-cowling.component-construction-receipt",
            "schema_version": "1.0.0",
            "node_id": "E390-03A",
            "model_id": model_id,
            "component_role": "core_only",
            "status": "CORE_ONLY_CONSTRUCTED_NATIVE_READBACK_PASS",
            "source": {
                "directory": str(source_dir),
                "eos_nb_git_blob_sha1_expected": spec["eos_nb_git_blob_sha1"],
                "eos_nb_git_blob_sha1_observed": observed_git_blob,
                "input_file_sha256": input_files,
            },
            "selection": {
                "row_index_convention": "1-based eos.nb data-row position",
                "first_row": first,
                "last_row": last,
                "source_point_count": spec["source_n"],
                "output_point_count": core.n,
                "first_core_nb_fm3": float(core.nb[0]),
                "last_core_nb_fm3": float(core.nb[-1]),
                "expected_iphase": None if expected_phase < 0 else expected_phase,
                "boundary_note": spec["boundary_note"],
                "source_density_row_labels_preserved": True,
                "no_interpolation_or_extrapolation": True,
                "excluded_rows": [1, first - 1] if first > 1 else [],
            },
            "transform_chain": [
                "native_fortran_compose_reader",
                "native_fortran_exact_row_projection",
                "native_fortran_compose_writer",
                "native_fortran_compose_readback",
            ],
            "physical_domain": domain_report,
            "checks": {
                "source_identity": "PASS",
                "native_readback": "PASS",
                "Q1_Q7_and_Qextra_exact_row_preservation": "PASS",
                "Iphase_and_row_composition_presence_exact_preservation": "PASS",
                "density_row_key_preservation": "PASS",
                "T_Yq_axis_value_preservation": "PASS",
                "physical_validation": physical_report["overall"],
            },
            "output": {
                "directory": str(output_dir),
                "file_sha256": output_hashes,
                "n": core.n,
                "inb_start": core.inb_start,
                "composition_file_present": core.composition_file_present,
                "composition_available": core.composition_available,
                "source_parent_composition_available": source.composition_available,
                "composition_availability_scope": "selected core-only rows; recomputed from row presence masks",
                "source_parent_beta_equilibrated": source.beta_equilibrated,
                "beta_equilibrium_scope": "selected core-only rows; recomputed from Q5",
                "nadd": core.q_extra_count,
            },
            "non_claims": [
                "No core EOS interpolation, reconstruction, smoothing or extrapolation was performed.",
                "No missing particle/group abundance was replaced by zero.",
                "No composition solver, crust construction or crust-core matching method was executed.",
                "No TOV/Cowling stability or oscillation claim follows from this component extraction.",
                "eos.micro and eos.mr are not handled by the current EOSData reader/writer path.",
            ],
        }
        receipt_path = output_dir / "E390-03A_RECEIPT.json"
        receipt_path.write_text(
            json.dumps(receipt, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        receipts.append(receipt)

    manifest = {
        "schema": "ns-cowling.core-only-component-manifest",
        "schema_version": "1.0.0",
        "node_id": "E390-03A",
        "status": "ALL_REQUESTED_COMPONENTS_CONSTRUCTED_AND_NATIVE_READBACK_VERIFIED",
        "source_root": str(inputs),
        "output_root": str(target_root),
        "components": [
            {
                "model_id": item["model_id"],
                "directory": item["output"]["directory"],
                "receipt": str(
                    Path(item["output"]["directory"]) / "E390-03A_RECEIPT.json"
                ),
                "output_file_sha256": item["output"]["file_sha256"],
                "physical_validation": item["checks"]["physical_validation"],
            }
            for item in receipts
        ],
        "non_claims": [
            "This manifest does not certify the 390 matched EOS products.",
            "Physical validation failures remain failures; extraction never repairs the source EOS.",
        ],
    }
    (target_root / "core_only_manifest.v1.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return receipts


def build_crust_only(
    output_root: str | Path,
    *,
    source_root: str | Path | None = None,
    model_ids: list[str] | tuple[str, ...] | None = None,
) -> list[dict[str, Any]]:
    """Build the 13 source-admitted crust-only CompOSE components natively.

    The source tables contain outer-crust and model-specific CLD or
    Thomas-Fermi inner-crust segments. Per-model receipts retain the
    outer-provider attribution, including TW's unresolved bibliography. This operation is
    an exact native Fortran projection over the full source support: it does
    not re-solve either microphysical method or reconstruct composition.
    """
    import math
    import numpy as np

    repo_root = _package_source_root()
    inputs = Path(source_root).expanduser().resolve() if source_root is not None else (
        repo_root / "eos_generator" / "eos_data"
    )
    target_root = Path(output_root).expanduser().resolve()
    if target_root.exists():
        raise FileExistsError(
            f"crust-only output root already exists; use a fresh attempt path: {target_root}"
        )
    if not inputs.is_dir():
        raise FileNotFoundError(f"crust-only source root does not exist: {inputs}")

    composition_audit_path = repo_root / _E390_02_COMPOSITION_AUDIT_PATH
    if not composition_audit_path.is_file():
        raise FileNotFoundError(
            f"required E390-02 provider-composition adjudication is missing: {composition_audit_path}"
        )
    composition_audit_git_blob = _git_blob_sha1(composition_audit_path)
    if composition_audit_git_blob != _E390_02_COMPOSITION_AUDIT_GIT_BLOB_SHA1:
        raise ValueError(
            "E390-02 provider-composition adjudication identity mismatch: "
            f"{composition_audit_git_blob}"
        )
    composition_audit = json.loads(composition_audit_path.read_text(encoding="utf-8"))
    if composition_audit.get("status") != (
        "BLOCKED_PROVIDER_SEMANTICS_UNRESOLVED_NORMALIZED_CLOSURE_IS_RECONSTRUCTION"
    ):
        raise ValueError("E390-02 provider-composition adjudication is not in its expected blocked state")
    composition_semantics = {
        "status": "BLOCKED_PROVIDER_SEMANTICS_UNRESOLVED",
        "standard_compose_mapping": {
            "YI": "combined number fraction of the nuclear group, sum_j(Y_j)",
            "Xh": "group baryon fraction, Abar*YI",
            "reader_mapping": "Yh=Abar*YI",
            "writer_mapping": "YI=Yh/Abar",
            "authority": "CompOSE Reference Manual v3.01, Sec. 4.2.3, Eqs. 4.20-4.22",
        },
        "provider_adjudication": {
            "receipt": str(_E390_02_COMPOSITION_AUDIT_PATH),
            "git_blob_sha1": composition_audit_git_blob,
            "status": composition_audit["status"],
            "normative_reference": composition_audit["normative_reference"],
            "aggregate_findings": composition_audit["aggregate_findings"],
            "normalizer": composition_audit["normalizer"],
        },
        "reader_derived_status_provenance": {
            "field": "EOSData.row_status",
            "is_serialized_eos_compo_source_field": False,
            "meaning": "computed by the native reader under the standard CompOSE YI interpretation; it is not an original row field in eos.compo",
            "policy": "retain the derived diagnostic exactly on native readback; do not relabel it as provider-stored status or silently clear FAIL",
        },
        "scope": "Raw eos.compo records are preserved for E390-03 composition reconstruction; no provider group-field remapping is asserted here.",
        "matching_gate": "Do not use raw provider composition as a validated matched-product composition until E390-03 adjudicates/reconstructs it.",
    }

    selected = list(_CRUST_ONLY_SOURCE_SPECS) if model_ids is None else list(model_ids)
    if not selected or len(selected) != len(set(selected)):
        raise ValueError("model_ids must be nonempty and contain no duplicates")
    unknown = [model for model in selected if model not in _CRUST_ONLY_SOURCE_SPECS]
    if unknown:
        raise ValueError(
            "models are not admitted for crust-only construction "
            f"{unknown}"
        )

    target_root.mkdir(parents=True, exist_ok=False)
    receipts: list[dict[str, Any]] = []
    coverage: dict[str, Any] = {
        "schema": "ns-cowling.e390-03b-crust-coverage",
        "schema_version": "1.0.0",
        "node_id": "E390-03B",
        "density_unit": "fm^-3",
        "row_index_convention": "1-based eos.nb data-row position",
        "neutron_drip": {
            "source_boundary_rows": [217, 218],
            "published_nB_fm3": 2.69e-4,
            "source_BSk22_boundary_nB_fm3": 2.69021e-4,
            "source": "Pearson et al., MNRAS 481, 2994 (2018), Table 7",
            "note": "The physical neutron-drip boundary is distinct from the BSk22-to-inner-crust provider splice at 2e-3 fm^-3.",
        },
        "provider_splice": {
            "nominal_nB_fm3": 2.0e-3,
            "source_sampling_policy": "retain exact source rows; do not fill any unsampled interval between neutron drip and the first inner-crust row",
        },
        "phase_semantics": {
            "eos_compo_Iphase": {"0": "outer crust", "7": "inner crust"},
            "eos_thermo_q_extra": {
                "0": "outer-crust geometry",
                "1": "droplets",
                "2": "rods",
                "3": "slabs",
                "4": "tubes",
                "5": "bubbles",
                "6": "homogeneous core",
            },
            "warning": "Iphase and q_extra are independent categorical fields and are never merged, interpolated or numerically remapped.",
        },
        "composition_semantics": composition_semantics,
        "components": [],
        "blocked": {},
        "bibliography_conflicts": {"GPPVA_TW": _CRUST_ONLY_SOURCE_SPECS["GPPVA_TW"]["bibliography_conflict"]},
    }

    for model_id in selected:
        spec = _CRUST_ONLY_SOURCE_SPECS[model_id]
        source_dir = inputs / model_id
        nb_path = source_dir / "eos.nb"
        if not source_dir.is_dir() or not nb_path.is_file():
            raise FileNotFoundError(
                f"missing source CompOSE directory or eos.nb for {model_id}: {source_dir}"
            )
        observed_git_blob = _git_blob_sha1(nb_path)
        if observed_git_blob != spec["eos_nb_git_blob_sha1"]:
            raise ValueError(
                f"{model_id} eos.nb Git blob identity mismatch: "
                f"expected {spec['eos_nb_git_blob_sha1']}, observed {observed_git_blob}"
            )
        input_names = ("eos.nb", "eos.t", "eos.yq", "eos.thermo", "eos.compo")
        input_hashes = _sha256_files(source_dir, input_names)
        if set(input_hashes) != set(input_names):
            missing = sorted(set(input_names) - set(input_hashes))
            raise FileNotFoundError(f"{model_id} missing mandatory source files: {missing}")

        if "source_file_sha256" in spec and input_hashes != spec["source_file_sha256"]:
            raise ValueError(f"{model_id} pinned source file identity mismatch")
        source = read_compose(source_dir)
        if model_id == "GPPVA_TW":
            reference = read_compose(inputs / "GPPVA_DD2")
            for field in ("nb", "Q1", "Q2", "Q3", "Q4", "Q5", "Q6", "Q7",
                          "Iphase", "Yn", "Yp", "Ye", "Ymu", "Aav", "Zav", "Yh",
                          "Yn_present", "Yp_present", "Ye_present", "Ymu_present",
                          "Abar_present", "Zbar_present", "Yh_present"):
                if not np.array_equal(getattr(source, field)[:217], getattr(reference, field)[:217]):
                    raise ValueError(f"GPPVA_TW outer-source identity differs from DD2 in {field}")
        if source.n != spec["source_n"]:
            raise ValueError(
                f"{model_id} source point count differs from E390-01C: "
                f"{source.n} != {spec['source_n']}"
            )
        if source.nT != 1 or source.nYq != 1 or not math.isclose(
            source.temperature_mev, 0.0, rel_tol=0.0, abs_tol=1e-12
        ):
            raise NativeFeatureUnavailable(
                f"{model_id} is not a single cold T=0/Yq slice"
            )
        if not source.composition_file_present:
            raise ValueError(f"{model_id} source eos.compo is required for phase admission")
        if len(source.nb) != spec["source_n"] or not np.all(np.diff(source.nb) > 0.0):
            raise ValueError(f"{model_id} source density support is not strictly increasing")
        if not math.isclose(float(source.nb[0]), 4.67962e-10, rel_tol=2e-8, abs_tol=1e-18):
            raise ValueError(f"{model_id} source lower density endpoint differs from E390-01C")
        if not math.isclose(float(source.nb[-1]), spec["last_nb_fm3"], rel_tol=2e-8, abs_tol=1e-12):
            raise ValueError(f"{model_id} source upper density endpoint differs from E390-01C")
        if not np.all(source.Iphase[:217] == 0) or not np.all(source.Iphase[217:] == 7):
            raise ValueError(
                f"{model_id} Iphase rows do not match the adjudicated 1-217 outer / 218-N inner dictionary"
            )
        if not math.isclose(float(source.nb[216]), 2.69021e-4, rel_tol=0.0, abs_tol=2e-9):
            raise ValueError(f"{model_id} row 217 does not match the BSk22 neutron-drip marker")
        if float(source.nb[217]) < 2.0e-3:
            raise ValueError(
                f"{model_id} has unadjudicated sampled support between neutron drip and the 2e-3 provider splice"
            )
        if source.q_extra_count != spec["expected_nadd"]:
            raise ValueError(
                f"{model_id} Nadd mismatch: {source.q_extra_count} != {spec['expected_nadd']}"
            )
        qextra_counts: dict[str, int] = {}
        if source.q_extra_count == 1:
            codes, counts = np.unique(source.q_extra, return_counts=True)
            if not set(int(x) for x in codes).issubset({0, 1, 2, 3}):
                raise ValueError(f"{model_id} has q_extra categories outside the adjudicated source set")
            qextra_counts = {str(int(code)): int(count) for code, count in zip(codes, counts)}
        iphase_codes, iphase_counts = np.unique(source.Iphase, return_counts=True)
        iphase_counts_map = {
            str(int(code)): int(count) for code, count in zip(iphase_codes, iphase_counts)
        }
        row_status_codes, row_status_values = np.unique(source.row_status, return_counts=True)
        row_status_counts_map = {
            str(int(code)): int(count) for code, count in zip(row_status_codes, row_status_values)
        }
        row_status_fail_rows = [
            int(index + 1) for index, value in enumerate(source.row_status) if int(value) == 3
        ]

        output_dir = target_root / model_id
        output_dir.mkdir(parents=False, exist_ok=False)
        native_report = run_native(
            "extract-crust", source_dir, output_dir,
            str(source.n), "217", "0", "7",
        )
        if native_report.get("native_readback") != "PASS":
            raise NativeExecutionError(
                f"{model_id} native crust-only write/readback was not certified"
            )

        crust = read_compose(output_dir)
        row_slice = slice(0, source.n)
        array_names = (
            "nb", "Q1", "Q2", "Q3", "Q4", "Q5", "Q6", "Q7", "q_extra",
            "Iphase", "Yn", "Yp", "Ye", "Ymu", "Aav", "Zav", "Yh",
            "row_status", "Yn_present", "Yp_present", "Ye_present",
            "Ymu_present", "Abar_present", "Zbar_present", "Yh_present",
            "C3_applicable", "C4_applicable",
        )
        for name in array_names:
            if not np.array_equal(
                getattr(crust, name), getattr(source, name)[row_slice]
            ):
                raise NativeExecutionError(f"{model_id} native readback mismatch in {name}")
        for name in ("q_full", "q_extra_full"):
            required_tensor = (name == "q_full" and source.nYq > 1) or (
                name == "q_extra_full" and source.q_extra_count > 1
            )
            if not required_tensor:
                continue
            expected_tensor = np.asarray(getattr(source, name))
            actual_tensor = np.asarray(getattr(crust, name))
            if actual_tensor.shape != expected_tensor.shape or not np.array_equal(
                actual_tensor, expected_tensor
            ):
                raise NativeExecutionError(f"{model_id} native readback mismatch in {name}")
        if crust.n != source.n or crust.inb_start != source.inb_start:
            raise NativeExecutionError(f"{model_id} source density support or row labels changed")
        scalar_names = (
            "mn", "mp", "Il", "temperature_mev", "charge_fraction_grid",
            "q_extra_count", "composition_file_present", "nT", "nYq",
            "t_first", "t_last", "yq_first", "yq_last", "selected_iT", "selected_iYq",
        )
        for name in scalar_names:
            if getattr(crust, name) != getattr(source, name):
                raise NativeExecutionError(f"{model_id} native readback metadata mismatch in {name}")
        expected_composition_available = bool(np.any(
            crust.Yn_present | crust.Yp_present | crust.Ye_present | crust.Ymu_present |
            crust.Abar_present | crust.Zbar_present | crust.Yh_present
        ))
        if crust.composition_available != expected_composition_available:
            raise NativeExecutionError(f"{model_id} composition availability summary changed")
        expected_beta_equilibrated = bool(np.max(np.abs(crust.Q5)) < 1e-8)
        if crust.beta_equilibrated != expected_beta_equilibrated:
            raise NativeExecutionError(f"{model_id} beta-equilibrium summary changed")

        physical_report = check_consistency(crust)
        domain_report = physical_domain_report(crust)
        output_names = ("eos.nb", "eos.t", "eos.yq", "eos.thermo", "eos.compo")
        output_hashes = _sha256_files(output_dir, output_names)
        if set(output_hashes) != set(output_names):
            raise NativeExecutionError(f"{model_id} output CompOSE file set is incomplete")

        method = spec["method"]
        receipt: dict[str, Any] = {
            "schema": "ns-cowling.component-construction-receipt",
            "schema_version": "1.0.0",
            "node_id": "E390-03B",
            "model_id": model_id,
            "component_role": "crust_only",
            "status": "CRUST_ONLY_CONSTRUCTED_NATIVE_READBACK_PASS",
            "source": {
                "directory": str(source_dir),
                "eos_nb_git_blob_sha1_expected": spec["eos_nb_git_blob_sha1"],
                "eos_nb_git_blob_sha1_observed": observed_git_blob,
                "input_file_sha256": input_hashes,
            },
            "construction_provenance": {
                "outer_crust_provider": spec.get("outer_crust_provider", "BSk22"),
                "bibliography_conflict": spec.get("bibliography_conflict"),
                "inner_crust_method": method,
                "inner_crust_reference": spec["method_reference"],
                "provider_splice_nB_fm3": 2.0e-3,
                "source_thermodynamic_rows": "preserved exactly from the provider table generated through the admitted literature route",
                "new_CLD_or_Thomas_Fermi_solve": False,
                "composition_reconstruction": "DEFERRED_TO_E390-03; raw eos.compo values and per-row presence masks are preserved",
            },
            "selection": {
                "row_index_convention": "1-based eos.nb data-row position",
                "first_row": 1,
                "outer_crust_rows": [1, 217],
                "inner_crust_rows": [218, source.n],
                "last_row": source.n,
                "source_point_count": source.n,
                "output_point_count": crust.n,
                "first_nb_fm3": float(crust.nb[0]),
                "last_nb_fm3": float(crust.nb[-1]),
                "neutron_drip_boundary": {
                    "last_outer_row": 217,
                    "first_inner_row": 218,
                    "last_outer_nb_fm3": float(crust.nb[216]),
                    "first_inner_nb_fm3": float(crust.nb[217]),
                    "physical_reference_nb_fm3": 2.69e-4,
                },
                "source_grid_has_no_rows_between_drip_and_provider_splice": True,
                "source_density_row_labels_preserved": True,
                "no_interpolation_or_extrapolation": True,
                "no_homogeneous_core_tail_imported": True,
            },
            "reader_derived_composition_status": {
                "counts": row_status_counts_map,
                "fail_rows_1based": row_status_fail_rows,
                "provenance": "computed by the native CompOSE reader; not serialized as a source eos.compo field",
                "policy": "retained exactly across native readback; FAIL is not treated as raw-provider annotation and is not silently cleared",
            },
            "composition_semantics": composition_semantics,
            "physical_diagnostics": {
                "overall_C1_to_C11": physical_report["overall"],
                "C1": physical_report["C1"],
                "C2": physical_report["C2"],
                "C3": physical_report["C3"],
                "C4": physical_report["C4"],
                "C5": physical_report["C5"],
                "C6": physical_report["C6"],
                "C7": physical_report["C7"],
                "C8": physical_report["C8"],
                "C9": physical_report["C9"],
                "C10": physical_report["C10"],
                "C11": physical_report["C11"],
                "interpretation": "C1-C11 output is reported as returned by the native verifier. C3/C4 NOT_AVAILABLE means the standard-reader composition mapping did not produce rows eligible for independent closure checking; it is not a closure PASS.",
            },
            "categorical_fields": {
                "Iphase_counts": iphase_counts_map,
                "q_extra_counts": qextra_counts,
                "q_extra_count": int(crust.q_extra_count),
                "q_extra_semantics": "categorical pasta geometry; distinct from eos.compo Iphase; values copied verbatim",
            },
            "transform_chain": [
                "native_fortran_compose_reader",
                "native_fortran_exact_full_support_projection",
                "native_fortran_compose_writer",
                "native_fortran_compose_readback",
            ],
            "physical_domain": domain_report,
            "checks": {
                "source_identity": "PASS",
                "reader_derived_status_stable_on_native_readback": "PASS",
                "exact_source_support": "PASS",
                "outer_inner_phase_boundary": "PASS",
                "BSk22_neutron_drip_boundary": "PASS",
                "Q1_Q7_and_Qextra_exact_row_preservation": "PASS",
                "Iphase_and_row_composition_presence_exact_preservation": "PASS",
                "C3_C4_masks_exact_preservation": "PASS",
                "native_readback": "PASS",
                "output_sha256": "PASS",
                "physical_validation": physical_report["overall"],
            },
            "output": {
                "directory": str(output_dir),
                "file_sha256": output_hashes,
                "n": crust.n,
                "inb_start": crust.inb_start,
                "composition_file_present": crust.composition_file_present,
                "composition_available": crust.composition_available,
                "nadd": crust.q_extra_count,
            },
            "non_claims": [
                "No new CLD or Thomas-Fermi minimization was run; the source thermo rows carry that provider provenance.",
                "No composition solver or abundance reconstruction was run; this is reserved for E390-03.",
                "No interpolation, extrapolation, smoothing, renormalization, clipping or physical repair was performed.",
                "No homogeneous high-density core tail was imported.",
                "No core-crust matching, TOV/Cowling integration or oscillation calculation was executed.",
                "eos.micro and eos.mr are not handled by this CompOSE frontend path.",
            ],
        }
        (output_dir / "E390-03B_RECEIPT.json").write_text(
            json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
        receipts.append(receipt)
        coverage["components"].append({
            "model_id": model_id,
            "source_point_count": source.n,
            "source_rows": [1, source.n],
            "outer_crust_rows": [1, 217],
            "inner_crust_rows": [218, source.n],
            "outer_crust_provider": spec.get("outer_crust_provider", "BSk22"),
            "bibliography_conflict": spec.get("bibliography_conflict"),
            "inner_crust_method": method,
            "inner_crust_reference": spec["method_reference"],
            "neutron_drip_last_outer_nb_fm3": float(source.nb[216]),
            "neutron_drip_first_inner_nb_fm3": float(source.nb[217]),
            "provider_splice_first_source_row_at_or_above_2e-3": int(np.searchsorted(source.nb, 2e-3, side="left") + 1),
            "terminal_nb_fm3": float(source.nb[-1]),
            "Iphase_counts": iphase_counts_map,
            "reader_derived_status_counts": row_status_counts_map,
            "reader_derived_status_fail_rows_1based": row_status_fail_rows,
            "q_extra_count": int(source.q_extra_count),
            "q_extra_counts": qextra_counts,
            "construction_status": receipt["status"],
            "physical_validation": physical_report["overall"],
            "composition_semantics_status": composition_semantics["status"],
            "C3_status": physical_report["C3"]["status"],
            "C4_status": physical_report["C4"]["status"],
        })

    coverage["status"] = "ALL_ADMITTED_CRUST_COMPONENTS_CONSTRUCTED_NATIVE_READBACK_VERIFIED"
    coverage["admitted_model_count"] = len(receipts)
    coverage["total_output_rows"] = int(sum(item["output"]["n"] for item in receipts))
    (target_root / "crust_coverage_report.v1.json").write_text(
        json.dumps(coverage, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    manifest = {
        "schema": "ns-cowling.crust-only-component-manifest",
        "schema_version": "1.0.0",
        "node_id": "E390-03B",
        "status": "ALL_ADMITTED_CRUST_COMPONENTS_CONSTRUCTED_NATIVE_READBACK_VERIFIED",
        "admitted_model_count": len(receipts),
        "total_output_rows": int(sum(item["output"]["n"] for item in receipts)),
        "blocked_models": coverage["blocked"],
        "bibliography_conflicts": coverage["bibliography_conflicts"],
        "composition_semantics_status": composition_semantics["status"],
        "coverage_report": str(target_root / "crust_coverage_report.v1.json"),
        "components": [
            {
                "model_id": item["model_id"],
                "directory": item["output"]["directory"],
                "receipt": str(Path(item["output"]["directory"]) / "E390-03B_RECEIPT.json"),
                "output_file_sha256": item["output"]["file_sha256"],
                "physical_validation": item["checks"]["physical_validation"],
            }
            for item in receipts
        ],
        "non_claims": [
            "The manifest certifies source-faithful construction and native readback, not physical admissibility.",
            "The provider group-composition semantics remain blocked; the reader-derived row_status is not a raw eos.compo source field.",
            "C3/C4 NOT_AVAILABLE is not a closure PASS. Matched-product composition must wait for E390-03 reconstruction/adjudication.",
            "It does not certify any matched core-crust EOS or the 390 smooth-method matrix.",
            "GPPVA_TW preserves source rows and the unresolved BPS/BSk22 bibliography conflict.",
        ],
    }
    (target_root / "crust_only_manifest.v1.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return receipts


def find_density_gap(data: EOSData, min_ratio: float = 5.0) -> int:
    """DEPRECATED (E390-02C): the density-gap selector now lives in the native
    Fortran fill-gap operation, not in Python NumPy. This shim is retained only
    for callers that read the gap index without filling; it delegates to the
    native selector via a no-op fill probe and decodes the native report.

    Prefer fill_density_gap(..., return_report=True) which returns the chosen
    igap and best_ratio from the Fortran selector. This function raises if no
    gap meets min_ratio, mirroring the prior Python behaviour.
    """
    import warnings
    warnings.warn(
        "find_density_gap is deprecated (E390-02C); the gap selector is owned "
        "by the native Fortran fill-gap operation. Use fill_density_gap with "
        "return_report=True to obtain the native-selected igap.",
        DeprecationWarning,
        stacklevel=2,
    )
    # Run a zero-fill native probe that selects the gap and reports igap/best_ratio
    # without modifying the table. n_fill=1, fit_points=2 are the smallest valid
    # values; the selector runs before any filling, so the report is authoritative.
    with tempfile.TemporaryDirectory(prefix="compose-eos-gap-probe-") as td:
        root = Path(td)
        source = root / "source"
        target = root / "filled"
        source.mkdir(); target.mkdir()
        data.write_internal_directory(source)
        command = ["fill-gap", source, target, "1", "2"]
        if min_ratio != 5.0:
            command.append(repr(float(min_ratio)))
        report = run_native(*command)
    igap = report.get("igap")
    if igap is None:
        # legacy binary without igap reporting; fall back to a defensive error
        # since the gap index cannot be verified without re-running the selector.
        raise NativeExecutionError(
            "native fill-gap did not report igap (legacy Fortran binary); "
            "rebuild the Fortran backend to enable E390-02C gap-selector reporting"
        )
    best = report.get("best_ratio", 0.0)
    if best < min_ratio:
        raise ValueError(f"no density gap found (max ratio {best:.6g} < {min_ratio})")
    # The Fortran selector reports a 1-based index (Fortran do j=1,n-1); convert
    # to a 0-based index to match Python NumPy array conventions and the prior
    # Python argmax behaviour that callers depend on.
    return int(igap) - 1


def fill_density_gap(data: EOSData, n_fill: int = 60, fit_points: int = 12, *,
                     gap_phase: int | None = None,
                     min_ratio: float = 5.0,
                     return_report: bool = False):
    """Fill the largest density gap with a native First-Law master-function bridge.

    Source knots outside the gap are copied unchanged.  The inserted segment is
    built from F(ln n_B), with Q1=dF/dln(n_B), mu_B=F+Q1 and Q7=Q6.
    No legacy-Python numerical fallback is used.

    E390-02C: the density-gap index selection and the phase-boundary safety
    check are performed by the native Fortran fill-gap operation, not by a
    Python NumPy argmax pre-pass. min_ratio (default 5.0) is forwarded to the
    native selector; the native report carries the chosen igap and best_ratio.
    The reported igap is a 1-based Fortran index (the native selector loops
    j=1,n-1); Python callers indexing into 0-based NumPy arrays must subtract 1.
    Set return_report=True to receive (EOSData, report_dict) where report_dict
    contains the native-selected igap (1-based) and best_ratio.
    """
    if not isinstance(n_fill, int) or isinstance(n_fill, bool) or n_fill < 1:
        raise ValueError("n_fill must be >= 1")
    if not isinstance(fit_points, int) or isinstance(fit_points, bool) or fit_points < 2:
        raise ValueError("fit_points must be >= 2")
    if not isinstance(min_ratio, (int, float)) or isinstance(min_ratio, bool) or min_ratio <= 1.0:
        raise ValueError("min_ratio must exceed one")
    with tempfile.TemporaryDirectory(prefix="compose-eos-fill-gap-") as td:
        root = Path(td)
        source = root / "source"
        target = root / "filled"
        source.mkdir()
        target.mkdir()
        data.write_internal_directory(source)
        # Build the native command. Order: fill-gap <source> <target> n_fill fit_points
        # [gap_phase] [min_ratio]. min_ratio is forwarded so the native Fortran
        # selector (compose_eos_reconstruct.f90 fill_density_gap) owns the
        # threshold; Python no longer pre-computes the gap index via argmax.
        command = ["fill-gap", source, target, str(n_fill), str(fit_points)]
        # Append gap_phase (integer) before min_ratio so the Fortran arg-order
        # disambiguation (int vs real) resolves correctly.
        if gap_phase is not None:
            command.append(str(int(gap_phase)))
        if float(min_ratio) != 5.0:
            command.append(repr(float(min_ratio)))
        report = run_native(*command)
        result = EOSData.from_internal_directory(target, source_dir=data.source_dir)
    if return_report:
        return result, report
    return result


def select_slice(data: EOSData, iT: int, iYq: int) -> EOSData:
    """Select a materialized thermodynamic cell by one-based local indices.

    The returned surface has the original CompOSE row labels and physical
    coordinates. A change of cell cannot transport single-cell composition.
    Historical synthetic tensors without axis declarations support index-only
    access; an unknown changed coordinate is NaN, never the previous value.
    This operation does not qualify the result as a cold barotrope.
    """
    import numpy as np
    from .eos_data import _check_axis, _selected_local

    q_full = np.asarray(data.q_full)
    if not q_full.size:
        raise ValueError("q_full is not materialized on this EOSData")
    if q_full.ndim != 4 or q_full.shape[2:] != (7, data.n):
        raise ValueError(f"q_full has shape {q_full.shape}; expected (nT, nYq, 7, n)")
    nT, nYq, _, n = q_full.shape
    if (nT, nYq) != (data.nT, data.nYq):
        raise ValueError(f"q_full axis lengths {nT}x{nYq} disagree with data.nT={data.nT}, data.nYq={data.nYq}")
    if any(isinstance(k, (bool, np.bool_)) or not isinstance(k, (int, np.integer)) for k in (iT, iYq)):
        raise ValueError("iT/iYq must be integer cell indices")
    iT, iYq = int(iT), int(iYq)
    if not (1 <= iT <= nT and 1 <= iYq <= nYq):
        raise ValueError(f"iT/iYq out of range: iT={iT} (1..{nT}), iYq={iYq} (1..{nYq})")

    def axis(name, count, first, last, selected, label, scalar, target):
        values = _check_axis(data, name)
        current = _selected_local(count, first, last, selected)
        if last >= first and selected != label:
            raise ValueError(f"{name} axis selection disagrees with row label")
        if (count == 1 or last >= first) and not np.isfinite(scalar):
            raise ValueError(f"nonfinite {name} axis coordinate")
        if count == 1:
            # The singleton thermo label can differ from the grid origin.
            return current, label, scalar
        if last < first:
            return current, target, scalar if target == current else np.nan
        if target != current and not values.size:
            raise ValueError(f"missing {name} coordinate for requested slice")
        return current, first + target - 1, float(values[target - 1]) if values.size else scalar

    old_t, label_t, temperature = axis("t", nT, data.t_first, data.t_last, data.selected_iT,
                                       data.iT, data.temperature_mev, iT)
    old_y, label_y, charge = axis("yq", nYq, data.yq_first, data.yq_last, data.selected_iYq,
                                 data.iYq, data.charge_fraction_grid, iYq)
    if (iT, iYq) != (old_t, old_y):
        markers = ("Iphase", "row_status", "Yn_present", "Yp_present", "Ye_present",
                   "Ymu_present", "Abar_present", "Zbar_present", "Yh_present",
                   "C3_applicable", "C4_applicable")
        if (data.composition_file_present or data.composition_available
                or any(np.any(getattr(data, field)) for field in markers)):
            raise ValueError("composition is materialized only for the original slice")

    cell = q_full[iT - 1, iYq - 1]
    if not np.all(np.isfinite(cell)):
        raise ValueError("nonfinite thermodynamic cell")
    extras = np.asarray(data.q_extra_full)
    if not 0 <= data.q_extra_count <= data.nadd_max:
        raise ValueError("invalid extra count")
    if data.nadd_max or extras.size:
        if extras.shape != (data.nadd_max, nT, nYq, n):
            raise ValueError(f"q_extra_full has shape {extras.shape}; expected (nadd_max, nT, nYq, n)")
        if not np.all(np.isfinite(extras[:, iT - 1, iYq - 1])):
            raise ValueError("nonfinite extra cell")

    out = data.copy()
    for index, q in enumerate(cell, 1):
        setattr(out, f"Q{index}", q.copy())
    out.q_extra = extras[0, iT - 1, iYq - 1].copy() if data.q_extra_count else np.zeros(n)
    out.iT = out.selected_iT = label_t
    out.iYq = out.selected_iYq = label_y
    out.temperature_mev, out.charge_fraction_grid = temperature, charge
    # Match read_compose's classification of the dimensionless Q5 column.
    out.beta_equilibrated = bool(np.max(np.abs(out.Q5)) < 1.e-8)
    return out


def causal_completion(data: EOSData, *, cs2: float = 1.0,
                      n_max: float | None = None, n_points: int = 200,
                      return_metadata: bool = False):
    """Append a native constant-sound-speed tail at the first resolved cs2=1 crossing.

    This creates an explicit high-density model alternative, not a unique repair
    of the microscopic source EOS. The output intentionally omits composition.
    Set return_metadata=True to receive (EOSData, native_report).
    """
    import math
    if not isinstance(data, EOSData):
        raise TypeError("data must be an EOSData instance")
    if not isinstance(n_points, int) or isinstance(n_points, bool) or n_points < 4:
        raise ValueError("n_points must be an integer >= 4")
    sound_speed = float(cs2)
    if not math.isfinite(sound_speed) or not (0.0 < sound_speed <= 1.0):
        raise ValueError("cs2 must be finite and in (0, 1]")
    if n_max is None:
        n_max_arg = 0.0
    else:
        n_max_arg = float(n_max)
        if not math.isfinite(n_max_arg) or n_max_arg <= 0.0:
            raise ValueError("n_max must be finite and positive when specified")

    with tempfile.TemporaryDirectory(prefix="compose-eos-causal-completion-") as td:
        root = Path(td)
        source = root / "source"
        target = root / "completed"
        source.mkdir()
        target.mkdir()
        data.write_internal_directory(source)
        payload = run_native(
            "causal-complete", source, target,
            format(sound_speed, ".17g"), format(n_max_arg, ".17g"), str(n_points)
        )
        completed = EOSData.from_internal_directory(target, source_dir=data.source_dir)
    if return_metadata:
        return completed, payload
    return completed


def _thermo_only_view(data: EOSData) -> EOSData:
    """Copy a table and explicitly discard abundance data only.

    Zero abundance placeholders have false presence masks: they are not
    physical zero fractions. All thermodynamic columns, phase labels, extra
    quantities, axes and source-support identity remain unchanged.
    """
    if not isinstance(data, EOSData):
        raise TypeError("data must be an EOSData instance")
    result = data.copy()
    for name in ("Yn", "Yp", "Ye", "Ymu", "Aav", "Zav", "Yh"):
        getattr(result, name).fill(0.0)
    for name in ("Yn_present", "Yp_present", "Ye_present", "Ymu_present",
                 "Abar_present", "Zbar_present", "Yh_present", "C3_applicable", "C4_applicable"):
        getattr(result, name).fill(False)
    result.row_status.fill(0)
    result.composition_file_present = False
    result.composition_available = False
    return result


def diagnose_maxwell_phase(data: EOSData, *, drop_composition: bool = False) -> dict[str, Any]:
    """Diagnose every original interval using the native Maxwell validator.

    This read-only source diagnostic is independent of a matching partner and
    returns no repaired or interpolated EOS. Two-knot tests identify contiguous
    valid support; production matching still requires at least three knots and
    independently repeats every physical gate. Phase boundaries remain explicit
    invalid interpolation intervals. The per-interval beta flag is the same Q5
    summary used by the selected-slice reader; the source flag is also reported.
    """
    import csv
    if not isinstance(data, EOSData):
        raise TypeError("data must be an EOSData instance")
    if not isinstance(drop_composition, bool):
        raise TypeError("drop_composition must be bool")
    source = _thermo_only_view(data) if drop_composition else data
    with tempfile.TemporaryDirectory(prefix="compose-eos-phase-diagnostic-") as td:
        root = Path(td)
        internal = root / "input"
        internal.mkdir()
        source.write_internal_directory(internal)
        csv_path = root / "intervals.csv"
        payload = run_native("maxwell-phase-diagnostic", internal, csv_path)
        rows = list(csv.DictReader(csv_path.open(newline="", encoding="utf-8")))
    intervals = []
    for row in rows:
        item = dict(row)
        for key in ("left_row_zero_based", "right_row_zero_based"):
            item[key] = int(row[key])
        item["valid"] = bool(int(row["valid"]))
        for key in ("n_left_fm3", "n_right_fm3", "max_euler_residual", "min_cs2", "max_cs2"):
            item[key] = float(row[key])
        intervals.append(item)
    if len(intervals) != max(data.n-1, 0):
        raise NativeExecutionError("native Maxwell diagnostic interval count differs from source grid")
    return {**payload, "drop_composition_requested": drop_composition,
            "intervals": intervals, "source_mutated": False,
            "scope": "source_local_original_intervals_no_partner_conditioned_truncation"}


def construct_maxwell_transition(phase_low: EOSData, phase_high: EOSData, *,
                                  assume_local_charge_neutrality: bool = False,
                                  drop_composition: bool = False,
                                  return_report: bool = False):
    """Construct a genuine single-conserved-charge Maxwell transition natively.

    Inputs are two cold, beta-equilibrated single-phase barotropes. Composition
    is rejected by default; drop_composition=True explicitly copies thermo-only
    views while retaining physical columns, phase labels and support provenance.
    All thermodynamic interpolation, stability and causality checks
    are performed by the Fortran backend. The Python layer only serializes the
    input/output tables and exposes the native report.
    """
    if not isinstance(phase_low, EOSData) or not isinstance(phase_high, EOSData):
        raise TypeError("phase_low and phase_high must both be EOSData instances")
    if not isinstance(assume_local_charge_neutrality, bool):
        raise TypeError("assume_local_charge_neutrality must be bool")
    if not isinstance(drop_composition, bool):
        raise TypeError("drop_composition must be bool")
    if not assume_local_charge_neutrality:
        raise ValueError(
            "confirm that both input phases are locally charge neutral by passing "
            "assume_local_charge_neutrality=True; the thermo-only data cannot prove this from composition"
        )
    source_support = {"low": _matching_source_support(phase_low),
                      "high": _matching_source_support(phase_high)}
    composition_inputs = {
        "low": bool(phase_low.composition_file_present or phase_low.composition_available),
        "high": bool(phase_high.composition_file_present or phase_high.composition_available),
    }
    low_input = _thermo_only_view(phase_low) if drop_composition else phase_low
    high_input = _thermo_only_view(phase_high) if drop_composition else phase_high
    with tempfile.TemporaryDirectory(prefix="compose-eos-maxwell-") as td:
        root = Path(td)
        low_dir, high_dir, target_dir = root / "low", root / "high", root / "maxwell"
        low_dir.mkdir()
        high_dir.mkdir()
        target_dir.mkdir()
        low_input.write_internal_directory(low_dir)
        high_input.write_internal_directory(high_dir)
        payload = run_native("maxwell-transition", low_dir, high_dir, target_dir, "true")
        matched = EOSData.from_internal_directory(target_dir, source_dir=phase_low.source_dir)
    consistency = check_consistency(matched)
    if not consistency["overall"]["pass_"]:
        failed = ", ".join(consistency["overall"]["failed_checks"])
        raise NativeExecutionError(
            "Fortran Maxwell output failed the independent C1-C6/C10-C11 verifier: " + failed
        )
    report = dict(payload)
    report["source_support"] = source_support
    report["construction"] = "single_conserved_charge_local_neutrality_maxwell"
    report["local_charge_neutrality"] = "caller_confirmed"
    report["composition_preserved"] = False
    report["drop_composition_requested"] = drop_composition
    report["composition_dropped"] = drop_composition and any(composition_inputs.values())
    report["composition_input_present"] = composition_inputs
    report["compose_export_allowed"] = True
    report["composition_scope"] = "thermo_only_phase_labels_no_abundances"
    report["consistency"] = consistency
    report["is_exact_maxwell"] = True
    report["seidov_criterion_evaluated"] = False
    report["tov_interface_support"] = "not_verified"
    return (matched, report) if return_report else matched


def reconstruct_master(data: EOSData, smooth: bool = True,
                       smooth_sigma: float = 0.05,
                       fix_dissolution: bool = True,
                       dissolution_tol: float = 0.015, *,
                       recompute_extra_cs2: bool = False,
                       return_report: bool = False):
    """Reconstruct a cold beta-equilibrated EOS from its free-energy master function.

    The numerical transformation is performed by the native Fortran backend.
    Smoothing is a local weighted-cubic regularisation in log(n_B), not a
    compatibility claim for SciPy's global UnivariateSpline. If composition
    is available, the backend enforces baryon/charge conservation and solves
    electron-muon Fermi-gas equilibrium. Composition-free tables retain their
    supplied Q4 and composition placeholders.
    """
    import math
    if not isinstance(data, EOSData):
        raise TypeError("data must be an EOSData instance")
    if not isinstance(smooth, bool) or not isinstance(fix_dissolution, bool):
        raise TypeError("smooth and fix_dissolution must be bool")
    if not isinstance(recompute_extra_cs2, bool):
        raise TypeError("recompute_extra_cs2 must be bool")
    sigma = float(smooth_sigma)
    tolerance = float(dissolution_tol)
    if not math.isfinite(sigma) or (smooth and not (0.0 < sigma <= 0.5)):
        raise ValueError("smooth_sigma must be finite and lie in (0, 0.5] when smooth=True")
    if not math.isfinite(tolerance) or tolerance < 0.0:
        raise ValueError("dissolution_tol must be finite and non-negative")
    if data.n < 5:
        raise ValueError("reconstruct_master requires at least five source points")
    with tempfile.TemporaryDirectory(prefix="compose-eos-reconstruct-master-") as td:
        root = Path(td)
        source, target = root / "source", root / "rebuilt"
        source.mkdir()
        target.mkdir()
        data.write_internal_directory(source)
        payload = run_native(
            "reconstruct-master", source, target,
            "true" if smooth else "false", format(sigma, ".17g"),
            "true" if fix_dissolution else "false", format(tolerance, ".17g"),
            "true" if recompute_extra_cs2 else "false",
        )
        rebuilt = EOSData.from_internal_directory(target, source_dir=data.source_dir)
    consistency = check_consistency(rebuilt)
    if not consistency["overall"]["pass_"]:
        failed = ", ".join(consistency["overall"]["failed_checks"])
        raise NativeExecutionError(
            "native reconstructed EOS failed independent C1-C6/C10-C11 checks: " + failed
        )
    report = dict(payload)
    report["master_function"] = "F(log(n_B))"
    report["interpolation"] = "local_weighted_cubic_then_PCHIP" if smooth else "PCHIP_of_source_F"
    report["first_law_closure"] = "Q1=dF/dln(n_B); mu_B=F+Q1; P=n_B Q1; epsilon=n_B F"
    report["composition_provenance"] = (
        "reconstructed_beta_equilibrium" if data.composition_available
        else "source_composition_absent_and_not_invented"
    )
    report["composition_preserved"] = bool(data.composition_available)
    report["q_extra_recomputed_as_cs2"] = recompute_extra_cs2
    report["consistency"] = consistency
    return (rebuilt, report) if return_report else rebuilt


def _matching_support_record(source_dir: str | Path | None) -> dict[str, Any]:
    """Read an explicit generator support declaration without inferring physics."""
    if source_dir is None:
        return {}
    directory = Path(source_dir)
    path = directory / "SUPPORT.json"
    if (not path.is_file() and directory.name in ("outer", "lower_source_fit")
            and (directory.parent / "crust_segments.json").is_file()):
        path = directory.parent / "SUPPORT.json"
    seals = []
    seal_path = path.parent / "RESULT.json"
    if seal_path.is_file():
        seals.append(json.loads(seal_path.read_bytes()))
    # The public dispatcher keeps the verified inventory outside native RESULT.
    # Use the structural generated/ relationship, since archived runs may move.
    dispatch_path = path.parent.parent / "DISPATCH.json"
    if path.parent.name == "generated" and dispatch_path.is_file():
        dispatch = json.loads(dispatch_path.read_bytes())
        if not isinstance(dispatch, dict):
            raise ValueError("matching source support dispatch seal must be an object")
        seals.append(dispatch.get("evidence", {}))
    expected = []
    for seal in seals:
        if not isinstance(seal, dict):
            raise ValueError("matching source support seal must be an object")
        hashes = seal.get("output_sha256", {})
        if not isinstance(hashes, dict):
            raise ValueError("matching source support sha256 inventory is invalid")
        if "SUPPORT.json" in hashes:
            digest = hashes["SUPPORT.json"]
            if not isinstance(digest, str) or len(digest) != 64:
                raise ValueError("matching source support sha256 is invalid")
            expected.append(digest)
            if not path.is_file():
                raise ValueError("matching source support is missing despite its sha256 seal")
    if not path.is_file():
        return {}
    raw = path.read_bytes()
    if any(hashlib.sha256(raw).hexdigest() != digest for digest in expected):
        raise ValueError("matching source support sha256 mismatch")
    record = json.loads(raw)
    if not isinstance(record, dict):
        raise ValueError("matching source support must be a JSON object")
    return {"support_path": str(path.resolve()),
            "support_sha256": hashlib.sha256(raw).hexdigest(), "declaration": record}


def _matching_source_support(data: EOSData) -> dict[str, Any]:
    """Confine declared UNAPPROVED boundaries to a contiguous single branch.

    This is an input-support check, not a continuous interpolation certificate.
    The native endpoint stencils and window search may use all supplied rows;
    callers must select a contiguous branch before passing that table here.
    Phase IDs are compared only for equality; their numeric values are opaque.
    Historical inputs without an explicit declaration keep their prior scope.
    """
    import math
    support = _matching_support_record(data.source_dir)
    if not support:
        return {"status": "NOT_DECLARED"}
    record = support["declaration"]
    if record.get("cross_phase_interpolation") == "UNAPPROVED":
        if len(data.Iphase) != data.n or any(value != data.Iphase[0] for value in data.Iphase):
            raise ValueError("matching source support forbids cross-phase interpolation; select one contiguous phase branch")
    if record.get("cross_segment_interpolation") == "UNAPPROVED":
        try:
            tokens = (Path(data.source_dir) / "eos.nb").read_text().split()
            first, last = int(tokens[0]), int(tokens[1])
            grid = [float(value.replace("D", "E").replace("d", "e")) for value in tokens[2:]]
            if len(grid) != last - first + 1 or not grid or any(not math.isfinite(v) for v in grid):
                raise ValueError("invalid density axis")
            indices = []
            for value in data.nb:
                hits = [i for i, original in enumerate(grid)
                        if math.isclose(float(value), original, rel_tol=5e-13, abs_tol=0.0)]
                if len(hits) != 1:
                    raise ValueError("density is not one source row")
                indices.append(hits[0])
            if not indices or any(b != a + 1 for a, b in zip(indices, indices[1:])):
                raise ValueError("rows are not one contiguous source slice")
        except (OSError, IndexError, TypeError, ValueError, OverflowError) as exc:
            raise ValueError("matching source support requires one contiguous original source segment") from exc
        support["selected_source_rows_zero_based"] = [indices[0], indices[-1]]
    return {"status": "DECLARED_BOUNDARIES_RESPECTED", **support}


def _validate_moment_profile(payload):
    """Check the serialized shape against both moments and the native endpoints."""
    import math

    def scalar(x):
        return type(x) in (float, int) and math.isfinite(x)

    profile = payload.get("moment_profile")
    if not isinstance(profile, dict):
        raise NativeExecutionError("missing causal moment certificate")
    u, g = profile.get("u"), profile.get("g")
    if (not isinstance(u, list) or not isinstance(g, list)
            or len(u) not in (4, 6, 7) or len(u) != len(g)
            or not all(map(scalar, u + g)) or min(g) <= 0
            or u[0] != 0 or u[-1] != 1 or any(a >= b for a, b in zip(u, u[1:]))):
        raise NativeExecutionError("invalid causal moment breakpoints or rates")
    fields = ("mu1", "mu2", "P1", "P2", "n1", "n2", "cs2_min", "cs2_max",
              "cs2_left", "cs2_right", "cs2_source_left", "cs2_source_right")
    residual = payload.get("first_law_relative_residual")
    if not scalar(residual) or not 0 <= residual <= 5e-9:
        raise NativeExecutionError("invalid bridge first-law residual")
    lo, hi = profile.get("cs2_lower"), profile.get("cs2_upper")
    if (not all(scalar(payload.get(k)) and payload[k] > 0 for k in fields)
            or not scalar(lo) or not scalar(hi)
            or not 0 < lo <= payload["cs2_min"] <= payload["cs2_max"] <= hi < 1):
        raise NativeExecutionError("invalid causal moment endpoint or speed enclosure")
    m1, m2 = payload["mu1"], payload["mu2"]
    n1, n2 = payload["n1"], payload["n2"]
    dp = payload["P2"]-payload["P1"]
    if not (0 < n1 < n2 and 0 < m1 < m2 and dp > 0):
        raise NativeExecutionError("invalid causal moment endpoint order")
    for index, n, mu, side in (("1", n1, m1, "left"), ("2", n2, m2, "right")):
        energy = payload.get("F"+index)
        if (not scalar(energy) or energy <= 0 or
                not math.isclose(energy+payload["P"+index]/n, mu, rel_tol=1e-13) or
                not payload["cs2_min"] <= payload["cs2_"+side] <= payload["cs2_max"]):
            raise NativeExecutionError("inconsistent moment energy or speed range")
    capped = payload["method"] == "capped_moment"
    if capped:
        floor, cap, power = (profile.get(k) for k in ("peak_floor", "peak_cap", "power"))
        if (not all(scalar(x) for x in (floor, cap, power)) or not 0 < floor < cap < 1
                or hi > cap or not math.isclose(power*cap, 1., rel_tol=1e-14)
                or not math.isclose(cap, min(1.01*floor, (1+floor)/2), rel_tol=1e-14)
                or hi < floor-1e-13):
            raise NativeExecutionError("invalid peak cap or exponent")
        ell = math.log1p((m2-m1)/m1)
        left = max(payload["cs2_source_left"], payload["cs2_source_right"],
                   ell/math.log1p((n2-n1)/n1))
        right = 1.
        for _ in range(64):
            mid = (left+right)/2
            r = 1 + 1/mid
            if n1*m1*math.expm1(r*ell)/r <= dp <= -n2*m2*math.expm1(-r*ell)/r:
                right = mid
            else:
                left = mid
        if not math.isclose(left, floor, rel_tol=1e-9, abs_tol=1e-13):
            raise NativeExecutionError("inconsistent peak infimum")
        if power*ell > math.log(n2)-math.log(n1)+1e-11:
            raise NativeExecutionError("infeasible moment density ratio")
        scale = math.exp(power*ell)
        q1, q2 = n1, n2/scale
        span = m1*math.expm1((power+1)*ell)/(power+1)
    else:
        q1, q2 = n1/m1, n2/m2
        span = (m2-m1)*(m2+m1)/2
    if not (span > 0 and dp > 0 and q2 > q1 > 0):
        raise NativeExecutionError("invalid causal moment endpoint order")
    area = math.fsum((b-a)*(l+r)/2 for a, b, l, r in zip(u, u[1:], g, g[1:]))
    moment = math.fsum((b-a)*((1-a)*(2*l+r)+(1-b)*(l+2*r))/6
                       for a, b, l, r in zip(u, u[1:], g, g[1:]))
    work = span*(q1+(q2-q1)*moment)
    if abs(area-1) > 1e-9 or not math.isclose(work, dp, rel_tol=1e-9):
        raise NativeExecutionError("invalid causal moment normalization or pressure work")
    for side, mu, q, rate in (("left", m1, q1, g[0]), ("right", m2, q2, g[-1])):
        if capped:
            factor = 1. if side == "left" else scale
            speed = 1/(power+mu*factor*(q2-q1)*rate/(span*q))
        else:
            speed = q/(q+mu**2*(q2-q1)*rate/span)
        if (not math.isclose(speed, payload["cs2_"+side], rel_tol=1e-9, abs_tol=1e-13)
                or payload["cs2_"+side] != payload["cs2_source_"+side]):
            raise NativeExecutionError("invalid causal moment endpoint speed")


def match_crust_core(d_cr: EOSData | None = None, d_co: EOSData | None = None,
                    cr_name: str = "", co_name: str = "",
                    method: str = "quintic_P", n_bridge: int = 40, *,
                    core_compo_mode: str = "strict_thermo_only",
                    drop_composition: bool = False, require_causal_cells: bool = False,
                    density_window_fm3: tuple[float, float] | None = None):
    """Join cold crust/core barotropes with a native smooth or CSS bridge.

    The native v1 implementation is deliberately strict-thermo-only. Any input
    carrying an eos.compo file or usable composition requires the caller to opt
    in to dropping that information with drop_composition=True.
    Both inputs must describe the same lepton-content convention and actual
    charge-fraction value. Axis indices alone do not identify physical slices.
    causal_moment matches both endpoint speeds using a positive integral
    profile. capped_moment bounds peak dP/d(epsilon) to within 1% of the
    infimum for the selected endpoints. Each family can select different
    endpoints. require_causal_cells rejects any unresolved/violating exported
    interval before native output. This necessary test does not certify a
    downstream interpolator. A declared CSS coexistence pair is separate.
    density_window_fm3=(lo, hi) confines both source endpoints to the closed
    density interval in fm^-3, including fallback searches.
    """
    import math
    if d_cr is None or d_co is None:
        raise NativeFeatureUnavailable(
            "match_crust_core requires both crust and core EOSData inputs; "
            "the native smooth thermo-only matching API is available when both are supplied."
        )
    if not isinstance(d_cr, EOSData) or not isinstance(d_co, EOSData):
        raise TypeError("d_cr and d_co must both be EOSData instances")
    if method == "maxwell":
        raise NativeFeatureUnavailable(
            "method='maxwell' is disabled until the sharp composition-aware transition is integrated into match_crust_core; "
            "the legacy smooth pressure plateau is not a first-order transition"
        )
    if not isinstance(require_causal_cells, bool):
        raise TypeError("require_causal_cells must be bool")
    window_args = ()
    if density_window_fm3 is not None:
        from numbers import Real
        if (not isinstance(density_window_fm3, (tuple, list)) or len(density_window_fm3) != 2
                or any(isinstance(v, bool) or not isinstance(v, Real) for v in density_window_fm3)):
            raise TypeError("density_window_fm3 requires two real numbers")
        lo, hi = map(float, density_window_fm3)
        if not 0 < lo < hi < math.inf:
            raise ValueError("density_window_fm3 requires finite 0 < lo < hi")
        density_window_fm3 = lo, hi
        window_args = ("--density-window", repr(lo), repr(hi))
    methods = {"causal_moment", "capped_moment", "first_law_constrained_hermite_pressure_bridge",
               "css", "cubic_F", "cubic_P", "quintic_F", "quintic_P"}
    if method not in methods:
        raise ValueError(f"method must be one of {sorted(methods)}")
    if not isinstance(n_bridge, int) or isinstance(n_bridge, bool) or n_bridge < 8:
        raise ValueError("n_bridge must be an integer >= 8")
    if core_compo_mode != "strict_thermo_only":
        raise NativeFeatureUnavailable(
            "The native matcher currently supports only core_compo_mode='strict_thermo_only'; "
            "literature_beta_eq reconstruction is not ported."
        )
    if not isinstance(drop_composition, bool):
        raise TypeError("drop_composition must be bool")
    crust_has_composition = bool(d_cr.composition_file_present or d_cr.composition_available)
    core_has_composition = bool(d_co.composition_file_present or d_co.composition_available)
    carries_composition = crust_has_composition or core_has_composition
    if carries_composition and not drop_composition:
        raise ValueError(
            "one or both EOS inputs carry composition data; pass drop_composition=True "
            "to explicitly discard it in the matched output"
        )
    if not math.isfinite(float(d_cr.temperature_mev)) or not math.isfinite(float(d_co.temperature_mev)):
        raise ValueError("input temperatures must be finite")
    if abs(float(d_cr.temperature_mev)) > 1e-12 or abs(float(d_co.temperature_mev)) > 1e-12:
        raise ValueError("native matching requires T=0 inputs")
    if not d_cr.beta_equilibrated or not d_co.beta_equilibrated:
        raise ValueError("native matching requires beta-equilibrated inputs")
    if (not math.isfinite(float(d_cr.charge_fraction_grid))
            or not math.isfinite(float(d_co.charge_fraction_grid))):
        raise ValueError("matching charge-fraction values must be finite")
    if (d_cr.Il not in (0, 1) or d_co.Il not in (0, 1)
            or d_cr.Il != d_co.Il
            or abs(float(d_cr.charge_fraction_grid) - float(d_co.charge_fraction_grid)) > 1e-12):
        raise ValueError(
            "matching inputs must use the same CompOSE lepton-content and charge-fraction conventions"
        )
    source_support = {}
    for label, data in (("crust", d_cr), ("core", d_co)):
        import numpy as np
        tags = np.asarray(data.Iphase)
        if (tags.shape != (data.n,) or tags.dtype.kind not in "iu"
                or np.any(tags < -2147483648) or np.any(tags > 2147483647)):
            raise ValueError(f"{label} Iphase must be a one-dimensional vector of exact native-range integers")
        if not all(len(getattr(data, name)) == data.n for name in
                   ("Q1", "Q2", "Q3", "Q4", "Q5", "Q6", "Q7", "Iphase")):
            raise ValueError(f"{label} EOS arrays have inconsistent lengths")
        if not all(math.isfinite(float(v)) for v in data.nb):
            raise ValueError(f"{label} density grid contains nonfinite values")
        source_support[label] = _matching_source_support(data)

    with tempfile.TemporaryDirectory(prefix="compose-eos-match-core-") as td:
        root = Path(td)
        crust_dir, core_dir, target_dir = root / "crust", root / "core", root / "matched"
        crust_dir.mkdir()
        core_dir.mkdir()
        target_dir.mkdir()
        d_cr.write_internal_directory(crust_dir)
        d_co.write_internal_directory(core_dir)
        payload = run_native(
            "match-core", crust_dir, core_dir, target_dir, method, str(n_bridge),
            "true" if drop_composition else "false",
            *window_args,
            *(("--require-causal-cells",) if require_causal_cells else ()),
        )
        matched = EOSData.from_internal_directory(target_dir, source_dir=d_cr.source_dir)

    # Bind retained labels to source ranges independently of the native receipt.
    # This is categorical transport validation, not an interpolation approval.
    if (not all(type(payload.get(k)) is int for k in ("i1", "i2", "n", "n_bridge"))
            or not 2 <= payload["i1"] < d_cr.n or not 0 <= payload["i2"] < d_co.n-2
            or payload["n"] != matched.n or payload.get("method") != method
            or payload.get("is_exact_maxwell") is not (method == "css")):
        raise NativeExecutionError("invalid native matching indices or method")
    left, right = payload["i1"] + 1, payload["i2"]
    filtered = payload.get("window_density_filtered")
    seen = payload.get("window_pairs_examined")
    rejected = payload.get("window_candidates_rejected")
    export_rejected = payload.get("window_export_rejected")
    requested = list(density_window_fm3) if density_window_fm3 is not None else None
    if ("density_window_fm3" not in payload or payload["density_window_fm3"] != requested
            or type(filtered) is not int or type(seen) is not int or not 0 <= filtered < seen
            or type(rejected) is not int or type(export_rejected) is not int
            or not 0 <= export_rejected <= rejected < seen-filtered
            or payload.get("window_candidates_constructed") != rejected+1
            or (method not in ("causal_moment", "capped_moment") and export_rejected)
            or (requested is None and filtered)
            or payload.get("n1") != d_cr.nb[left-1] or payload.get("n2") != d_co.nb[right]
            or (requested is not None and not requested[0] <= payload["n1"] < payload["n2"] <= requested[1])):
        raise NativeExecutionError("native density window or endpoint mismatch")
    core_start = matched.n - (d_co.n - right)
    labels = [int(tag) for tag in matched.Iphase]
    if (labels != payload.get("output_phase_ids")
            or labels[:left] != list(d_cr.Iphase[:left])
            or labels[core_start:] != list(d_co.Iphase[right:])
            or any(tag != payload["bridge_phase_id"] for tag in labels[left:core_start])):
        raise NativeExecutionError("native matching did not preserve the retained source phase layout")
    phase_provenance = {
        "status": "RETAINED_SOURCE_LABELS_VERIFIED",
        "crust_source_rows": [0, left - 1], "crust_output_rows": [0, left - 1],
        "core_source_rows": [right, d_co.n - 1], "core_output_rows": [core_start, matched.n - 1],
        "bridge_phase_id": int(payload["bridge_phase_id"]),
        "interpolation_across_source_boundaries": "NOT_AUTHORIZED_BY_LABEL_RETENTION",
        "composition": "phase_only_no_abundances",
    }

    audit = payload.get("cell_audit")
    if (not isinstance(audit, dict)
            or payload.get("n_bridge") != n_bridge
            or core_start - left != n_bridge + int(method == "css")):
        raise NativeExecutionError("missing or inconsistent native matching receipt")
    for region, size, start in (("crust", left-1, 0),
                                ("bridge", n_bridge+1, left-1+int(method == "css")),
                                ("core", d_co.n-right-1, core_start)):
        fields = audit.get(region)
        keys = ("total", "violations", "unresolved", "first_bad_index")
        if not isinstance(fields, dict) or not all(type(fields.get(k)) is int for k in keys):
            raise NativeExecutionError(f"missing native causal cell counts for {region}")
        total, violations, unresolved, first = (fields[k] for k in keys)
        bad = violations + unresolved
        if (total != size or min(violations, unresolved) < 0 or bad > size
                or (first != -1 if bad == 0 else not start <= first < start+size)):
            raise NativeExecutionError(f"inconsistent native causal cell counts for {region}")
    resolved = all(audit[r]["first_bad_index"] == -1 for r in ("crust", "bridge", "core"))
    if require_causal_cells and not resolved:
        raise NativeExecutionError("native causal cell audit did not pass")
    if method in ("causal_moment", "capped_moment"):
        if audit["bridge"]["first_bad_index"] != -1:
            raise NativeExecutionError("unresolved causal moment bridge")
        _validate_moment_profile(payload)
        # The pressure work is insensitive to a common pressure shift. Bind
        # both ends separately to the selected rows and their re-encoding.
        for idx, src, k, dest in (("1", d_cr, left-1, left-1), ("2", d_co, right, core_start)):
            n, q1 = float(src.nb[k]), float(src.Q1[k])
            energy = (1.+float(src.Q6[k]))*src.mn
            if (payload["P"+idx] != n*q1 or payload["F"+idx] != energy
                    or payload["mu"+idx] != energy+q1
                    or matched.nb[dest] != n or matched.Q1[dest] != q1
                    or not math.isclose((1.+matched.Q6[dest])*matched.mn, energy, rel_tol=1e-13)):
                raise NativeExecutionError("moment endpoint differs from the retained source")

    # Preserve the legacy tuple return while adding the complete native report
    # and an independently generated C1-C11 consistency record.
    consistency = check_consistency(matched)
    dm_crust = float(payload["dm_mass_gauge_meV"])
    f1, f2 = float(payload["F1"]), float(payload["F2"])
    p1, p2 = float(payload["P1"]), float(payload["P2"])
    mu1, mu2 = float(payload["mu1"]), float(payload["mu2"])
    info = {
        "crust": cr_name, "core": co_name, "method": method,
        "i1": int(payload["i1"]), "i2": int(payload["i2"]), "n_bridge": n_bridge,
        "n1": float(payload["n1"]), "n2": float(payload["n2"]),
        "dnb": float(payload["n2"] - payload["n1"]),
        "P1": p1, "P2": p2, "dP": p2 - p1,
        "mu1": mu1, "mu2": mu2, "dmu": mu2 - mu1,
        "eps1": float(payload["n1"] * f1), "eps2": float(payload["n2"] * f2),
        "deps": float(payload["n2"] * f2 - payload["n1"] * f1),
        "is_exact_maxwell": bool(payload["is_exact_maxwell"]),
        "density_jump_fm3": float(payload["css_transition_delta_nb"]),
        "phase_transition_order": "first_order" if bool(payload["is_exact_maxwell"]) else None,
        "phase_transition_class": (
            "crust_bridge_first_order_density_jump"
            if bool(payload["is_exact_maxwell"]) else "not_assigned_no_density_jump"
        ),
        "css_single_sound_speed": float(payload["css_single_sound_speed"]),
        "css_transition_nb_low": float(payload["css_transition_nb_low"]),
        "css_transition_nb_high": float(payload["css_transition_nb_high"]),
        "css_transition_delta_eps": float(payload["css_transition_delta_eps"]),
        "css_transition_epsilon_low": float(payload["css_transition_epsilon_low"]),
        "css_transition_epsilon_high": float(payload["css_transition_epsilon_high"]),
        "css_transition_pressure": float(payload["css_transition_pressure"]),
        "css_transition_mu": float(payload["css_transition_mu"]),
        "css_transition_low_index": int(payload["css_transition_low_index"]),
        "css_transition_high_index": int(payload["css_transition_high_index"]),
        "css_core_bridge_index": int(payload["css_core_bridge_index"]),
        "seidov_applicable": bool(payload["seidov_applicable"]),
        "seidov_critical_delta_eps": float(payload["seidov_critical_delta_eps"]),
        "seidov_ratio": float(payload["seidov_ratio"]),
        "seidov_small_core_stable": bool(payload["seidov_small_core_stable"]),
        "construction_kind": payload["construction_kind"],
        "regularity_class": (
            "first_order_crust_bridge_jump_C0_core_join"
            if bool(payload["is_exact_maxwell"]) else payload["construction_kind"]
        ),
        "cs2_1": float(payload["cs2_source_left"]),
        "cs2_2": float(payload["cs2_source_right"]),
        "cs2_left_br": float(payload["cs2_left"]),
        "cs2_right_br": float(payload["cs2_right"]),
        "dcs2_left": (
            None if bool(payload["is_exact_maxwell"])
            else abs(float(payload["cs2_left"]) - float(payload["cs2_source_left"]))
        ),
        "dcs2_left_semantics": (
            "not_applicable_across_first_order_density_jump"
            if bool(payload["is_exact_maxwell"]) else "smooth_left_endpoint_derivative_difference"
        ),
        "dcs2_right": abs(float(payload["cs2_right"]) - float(payload["cs2_source_right"])),
        "cs2_min_bridge": float(payload["cs2_min"]),
        "cs2_max_bridge": float(payload["cs2_max"]),
        "first_law_relative_residual": float(payload["first_law_relative_residual"]),
        "pressure_span_bridge": float(payload["pressure_span"]),
        "spline_mode": payload["spline_mode"],
        "dm_crust": dm_crust, "dm_core": 0.0,
        "normalization_reference_delta_mev": float(d_co.mn - d_cr.mn),
        "mass_normalization_semantics": "physical_energy_preserving_Q_rescaling",
        "core_compo_mode": core_compo_mode,
        "composition_provenance": "none_strict_thermo_only",
        "core_composition_input_status": "explicitly_dropped" if core_has_composition else "input_eos_compo_absent",
        "core_composition_input_usable": False,
        "composition_dropped": bool(payload["composition_dropped"]),
        "phase_provenance": phase_provenance,
        "source_support": source_support,
        "diagnostic_only": not (resolved and bool(consistency["overall"]["pass_"])),
        "cell_audit": audit, "causal_cells_resolved": resolved,
        "require_causal_cells": require_causal_cells,
        "density_window_fm3": density_window_fm3,
        "window_search": {key.removeprefix("window_"): payload[key] for key in (
            "window_density_filtered", "window_export_rejected",
            "window_pairs_total", "window_pairs_examined", "window_candidates_constructed",
            "window_candidates_rejected", "window_preferred_candidates", "window_fallback_used",
            "window_search_exhausted") if key in payload},
        "consistency": consistency,
        "native_report": payload,
    }
    return matched, info
