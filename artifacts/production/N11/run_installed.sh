#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
A="$ROOT/artifacts/production/N11"
EXT="$1"
test -d "$EXT"
WH="$HOME/ns_cowling_wt/backups/production-v1-20261130/N10_f2e2baaf/wheelhouse"
python3 -m venv "$EXT/venv"
PY="$EXT/venv/bin/python"
export PYTHONNOUSERSITE=1 PIP_DISABLE_PIP_VERSION_CHECK=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH COMPOSE_EOS_FORTRAN_ROOT COMPOSE_EOS_FORTRAN_EXE COMPOSE_EOS_NATIVE_BUILD_DIR
"$PY" -m pip install --no-index --no-cache-dir --find-links "$WH" --require-hashes -r "$ROOT/requirements/production-reference.lock" >"$A/installed_deps.log" 2>&1
"$PY" -m pip install --no-index --no-deps --no-cache-dir "$A/scratch/dist/"*.whl >"$A/installed_wheel.log" 2>&1
"$PY" -m pip check >"$A/installed_pip_check.log" 2>&1
mkdir -p "$EXT/input" "$EXT/cwd"
python3 - "$ROOT" "$EXT" <<'PY'
import sys,json,hashlib,shutil
from pathlib import Path
r,e=map(Path,sys.argv[1:])
cases=[]
for name in ("smooth","sharp","slow"):
    p=r/"examples/production"/(name+"_request.json");c=json.loads(p.read_text())["cases"][0]
    src=(p.parent/c["source"]["path"]).resolve();dst=e/"input"/src.name
    if not dst.exists():shutil.copy2(src,dst)
    assert hashlib.sha256(src.read_bytes()).hexdigest()==hashlib.sha256(dst.read_bytes()).hexdigest()
    c["source"]["path"]=str(dst);cases.append(c)
(e/"config.json").write_text(json.dumps(dict(schema="ns_cowling.production.run.v1",cases=cases),indent=2)+"\n")
shutil.copy2(r/"artifacts/production/N11/source_identity.json",e/"source_identity.json")
PY
chmod -R a-w "$EXT/venv/share/compose-eos"
export COMPOSE_EOS_NATIVE_CACHE="$EXT/cache"
cd "$EXT/cwd"
"$PY" -I - <<'PY' > "$A/installed_import.json"
import json,sys
from pathlib import Path
from compose_eos.native import project_root
import compose_cowling
p=project_root()
assert p==Path(sys.prefix)/"share/compose-eos"
assert Path(compose_cowling.__file__).is_relative_to(Path(sys.prefix))
assert not (p/"build").exists()
print(json.dumps(dict(prefix=sys.prefix,package=compose_cowling.__file__,source_root=str(p)),indent=2))
PY
"$EXT/venv/bin/compose-cowling" run --config "$EXT/config.json" --output-dir "$EXT/run" --source-receipt "$EXT/source_identity.json" > "$A/installed_run.log" 2>"$A/installed_run.stderr"
echo 0 > "$A/installed_run.exit"
"$EXT/venv/bin/compose-cowling" resume --run-dir "$EXT/run" >"$A/installed_resume.log" 2>"$A/installed_resume.stderr"
echo 0 > "$A/installed_resume.exit"
python3 - "$EXT" "$A" <<'PY'
import sys,json,hashlib
from pathlib import Path
e,a=map(Path,sys.argv[1:])
d=json.loads((e/"run/generations/g000001/batch_result.json").read_text());q=json.loads((e/"run/latest.json").read_text())
assert d["exit_code"]==q["exit_code"]==0 and d["counts"]["accepted"]==3
assert q["counts"]["executed"]==0 and q["counts"]["reused"]==3
for x in d["case_results"]:
    p=e/"run"/x["attempt"];m=json.loads((p/"commit.json").read_text())
    assert all(hashlib.sha256((p/n).read_bytes()).hexdigest()==v for n,v in m["files"].items())
    w=json.loads((p/"worker_result.json").read_text())["evidence"];assert Path(w["loaded_library"]).is_relative_to(e/"cache")
    assert x["result"]["solver_commit"]==json.loads((e/"source_identity.json").read_text())["solver_commit"]
    assert json.loads((p/"receipt.json").read_text())["source_identity"]["verification"]=="external_checkout_receipt_verified_against_runtime_bytes"
(a/"installed_results.json").write_text(json.dumps(dict(status="PASS_SCOPED",run=d,resume=q,run_dir=str(e/"run"),source_root=json.loads((a/"installed_import.json").read_text())),indent=2)+"\n")
print("INSTALLED",d["counts"],"RESUME",q["counts"])
PY
