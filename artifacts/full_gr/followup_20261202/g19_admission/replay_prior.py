"""Installed reproduction of the seven previously admitted G19 checks and COM."""
import argparse
import json
import sys
from pathlib import Path

import compose_modes
from compose_modes import run_request, inspect_run

parser = argparse.ArgumentParser()
parser.add_argument("root", type=Path)
parser.add_argument("run", type=Path)
args = parser.parse_args()
root = args.root.resolve()
if not Path(compose_modes.__file__).is_relative_to(Path(sys.prefix)) or Path(compose_modes.__file__).is_relative_to(root):
    raise RuntimeError("run from an isolated installation")
a = root / "artifacts/full_gr/followup_20261202"
load = lambda path: json.loads(path.read_text())
matrix = load(root / "specs/full_gr/spherical_release_matrix.json")
ids = ("radial_stable", "radial_unstable", "radial_neutral", "polar_pole", "axial_pole", "axial_incomplete")
cases = [c for c in matrix["public"]["cases"] if c["case_id"] in ids]
cases.append(matrix["restart"]["initial"])
req = load(a / "g19_dipole/request.json")
cases.extend(req["cases"] if "cases" in req else [req])
config = dict(schema=matrix["public"]["schema"], cases=cases)
if args.run.exists():
    raise ValueError("fresh run required")
batch = run_request(config, args.run)
readback = inspect_run(args.run)
if batch != readback or batch["exit_code"] or len(batch["results"]) != 8:
    raise ValueError("incomplete fresh replay: " + str(batch["counts"]))
result = {"config":config, "installed_import":str(Path(compose_modes.__file__).resolve()),
          "counts":batch["counts"], "results":[]}
for item in batch["results"]:
    r = item["result"]
    p = r["provenance"]
    assert r["execution"]["status"] == "COMPLETED"
    record = dict(case_id=item["case_id"], execution=r["execution"], background=p["background"],
                  source_sha256=p["source"]["code_sha256"], kernel_sha256=p["build"]["sha256"],
                  modes=r["modes"], regions=[{k:v for k,v in reg.items() if k != "evidence"} for reg in r["regions"]],
                  zero_subspaces=r["zero_subspaces"])
    result["results"].append(record)
    print(record["case_id"],record["execution"], flush=True)
(a / "g19_admission/prior_installed.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
