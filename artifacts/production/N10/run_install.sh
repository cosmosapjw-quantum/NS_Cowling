#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
A="$ROOT/artifacts/production/N10"
EXT="$1"
test -d "$EXT"
mkdir -p "$EXT/fixture" "$EXT/cwd" "$EXT/fixture/scripts" "$EXT/fixture/artifacts/production/baseline_replay"
cp "$ROOT/artifacts/production/N10/installed_smoke.py" "$EXT/installed_smoke.py"
cp "$ROOT/scripts/run_c17_extended_density.py" "$EXT/fixture/scripts/"
cp "$ROOT/artifacts/production/baseline_replay/replay_anchors.py" "$EXT/fixture/artifacts/production/baseline_replay/"
for p in data/eos_missing_data_recalc_20261119/artifacts/EOS_ALL_REQUESTED_SOURCE_LOCKED_NESTED_20261119.zip data/cowling_c17_extended_branch_20261122/REAL_P2_INITIAL/M2.json data/cowling_c17_extended_branch_20261122/REAL_P2_INITIAL/M3.json data/cowling_c17_extended_branch_20261122/REAL_P2_INITIAL/M2_all_scan_points.json.gz data/cowling_c17_extended_branch_20261122/REAL_P2_INITIAL/M3_all_scan_points.json.gz; do
 mkdir -p "$EXT/fixture/$(dirname "$p")"
 cp "$ROOT/$p" "$EXT/fixture/$p"
 cmp "$ROOT/$p" "$EXT/fixture/$p"
done
cp -a "$ROOT/eos_generator/eos_data_normalized/BBB_BHF2" "$EXT/fixture/BBB_BHF2"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH COMPOSE_EOS_FORTRAN_ROOT COMPOSE_EOS_FORTRAN_EXE COMPOSE_EOS_NATIVE_BUILD_DIR
export PYTHONNOUSERSITE=1 PIP_DISABLE_PIP_VERSION_CHECK=1
WH="$A/scratch/wheelhouse";DIST="$A/scratch/dist"
cd "$EXT/cwd"
for kind in wheel sdist; do
 envdir="$EXT/$kind"
 python3 -m venv "$envdir"
 py="$envdir/bin/python"
 "$py" -m pip install --no-cache-dir --no-index --find-links "$WH" numpy==2.4.2 scipy==1.17.0 setuptools==68.1.2 wheel==0.42.0 > "$A/$kind-deps.log" 2>&1
 if [[ "$kind" == wheel ]]; then pkg="$(find "$DIST" -maxdepth 1 -name '*.whl')"; else pkg="$(find "$DIST" -maxdepth 1 -name '*.tar.gz')"; fi
 "$py" -m pip install --no-cache-dir --no-index --no-deps --no-build-isolation "$pkg" >"$A/$kind-install.log" 2>&1
 "$py" -m pip check >"$A/$kind-pip-check.log" 2>&1
 "$py" -m pip freeze --all >"$A/$kind-freeze.txt"
 # Read-only installed sources; cache outside prefix.
 chmod -R a-w "$envdir/share/compose-eos"
 export COMPOSE_EOS_NATIVE_CACHE="$EXT/cache-$kind"
 /usr/bin/time -p -o "$A/$kind-smoke.time" timeout 360 "$py" -I "$EXT/installed_smoke.py" "$EXT/fixture" "$A/$kind-smoke.json" --installed --legacy >"$A/$kind-smoke.log" 2>&1
 echo 0 >"$A/$kind-smoke.exit"
 /usr/bin/time -p -o "$A/$kind-anchor.time" timeout 180 "$py" -I "$EXT/fixture/artifacts/production/baseline_replay/replay_anchors.py" "$A/$kind-anchor" >"$A/$kind-anchor.log" 2>&1
 echo 0 >"$A/$kind-anchor.exit"
 "$py" -I - <<'PY' >"$A/$kind-installed-files.json"
import json,hashlib,sys
from pathlib import Path
from compose_eos.native import project_root
p=project_root()
print(json.dumps({str(x.relative_to(p)):hashlib.sha256(x.read_bytes()).hexdigest() for x in sorted(p.rglob("*")) if x.is_file() and "__pycache__" not in x.parts},indent=2))
PY
 echo "INSTALL_SMOKE_COMPLETE $kind"
done
