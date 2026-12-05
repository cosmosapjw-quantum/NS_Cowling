"""Run on an installed wheel from any cwd. Arguments: repo, empty run directory, result."""
import copy
import hashlib
import json
import sys
from pathlib import Path

import compose_modes
from compose_modes.run import inspect_run, run_request
from impedance import run as reference_run


def z(q):
    return complex(q["real"], q["imag"])


def main(repo, output_dir):
    if output_dir.exists():
        raise ValueError("use a fresh directory")
    module = Path(compose_modes.__file__).resolve()
    if not module.is_relative_to(Path(sys.prefix).resolve()):
        raise RuntimeError("installed package outside venv")
    fixture = repo / "examples/full_gr/mixed_request.json"
    config = json.loads(fixture.read_text())
    config["cases"] = [c for c in config["cases"] if c["case_id"] in
                       ("axial_empty", "axial_pole", "axial_response")]
    variants = copy.deepcopy(config["cases"])
    for c in variants:
        a = c["accuracy"]
        a.update(mesh=48, rtol=2e-9, operator_budget=190000,
                 frequency_budget=128, timeout_seconds=300)
        if c["case_id"] == "axial_response":
            a["method"] = "complex_contour"
        else:
            a["count_n"] = 8
        c["case_id"] += "_refined"
    config["cases"].extend(variants)
    batches = []
    for case in config["cases"]:
        request = dict(schema=config["schema"], cases=[case])
        target = output_dir / case["case_id"]
        batch = run_request(request, target)
        if inspect_run(target) != batch:
            raise RuntimeError("committed result did not replay")
        batches.extend(batch["results"])
    refs = reference_run()
    report = {"fixture_sha256": hashlib.sha256(fixture.read_bytes()).hexdigest(),
              "config": config, "installed_import": str(module), "cases": []}
    for rec in batches:
        r = rec["result"]
        p = r["provenance"]
        c = {"id": rec["case_id"], "execution": r["execution"],
             "source_sha256": p.get("source", {}).get("code_sha256"),
             "binary_sha256": (p.get("build") or {}).get("sha256"), "passed": False}
        if r["regions"]:
            region = r["regions"][0]
            ev = region["evidence"]
            counts = [ev["report"]["counts"]["parent"]]
            if ev["alternate_empty_count"] is not None:
                counts.append(ev["alternate_empty_count"])
            expected = int("pole" in c["id"])
            c.update(region_status=region["status"], count=region["count"],
                     recovered=region["recovered"], paths=[{
                         "status": t["status"], "zeros": t.get("zero_count"),
                         "levels": [{k: level[k] for k in ("N", "winding", "max_phase", "boundary_ratio")}
                                    for level in t["levels"]]} for t in counts])
            c["passed"] = (region["status"] == "COUNT_MATCHED_NUMERICALLY"
                           and region["count"] == region["recovered"] == expected
                           and len(counts) == (1 if expected else 2)
                           and all(t["status"] == "COUNT_STABLE_NUMERICALLY"
                                   and t["zero_count"] == expected for t in counts))
        if r["response"]:
            comparisons = []
            for row in r["response"]:
                k = z(row["k"])
                series = [complex(*v["master"]) for v in refs if complex(*v["k"]) == k]
                val = z(row["surface_master"])
                comparisons.append(dict(k=row["k"], value=row["surface_master"],
                                        jump_defect=row["residual"],
                                        abs_error=abs(val-series[-1]),
                                        fine_ref_shift=abs(series[-1]-series[-2])))
            c["comparisons"] = comparisons
            # Diagnostic tolerance for dimensionless amplitude, declared in this probe.
            c["passed"] = len(comparisons) == 2 and all(
                max(v["abs_error"], v["fine_ref_shift"], v["jump_defect"]) < 1e-7
                for v in comparisons)
        report["cases"].append(c)
    report["passed"] = all(c["passed"] and c["execution"]["status"] == "COMPLETED"
                           for c in report["cases"]) and len(report["cases"]) == 6
    return report


if __name__ == "__main__":
    result = main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
    Path(sys.argv[3]).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    sys.exit(0 if result["passed"] else 1)
