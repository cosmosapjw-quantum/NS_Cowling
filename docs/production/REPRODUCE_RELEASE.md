# Reproduce the N13 candidate

Run these commands from the extracted candidate root, not the repository. The candidate is for local research use. System prerequisites: Linux x86_64 CPython 3.12.3, gfortran 13.3.0, system BLAS/LAPACK, GNU binutils, Bash. The archive includes exact pinned dependency wheels for this local profile, built package wheel and sdist, and input data; do not redistribute until rights are cleared.

```sh
python3 verify_packet.py
python3 -m venv venv
venv/bin/python -m pip install --no-index --require-hashes --find-links wheelhouse -r requirements/production-reference.lock
venv/bin/python -m pip install --no-index --no-deps distributions/*.whl
venv/bin/python -m pip check
chmod -R a-w venv/share/compose-eos
export COMPOSE_EOS_NATIVE_CACHE="$PWD/native-cache"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH COMPOSE_EOS_FORTRAN_ROOT COMPOSE_EOS_FORTRAN_EXE COMPOSE_EOS_NATIVE_BUILD_DIR
venv/bin/compose-cowling run --config examples/production/smooth_request.json --output-dir runs/smooth --source-receipt source_identity.json
venv/bin/compose-cowling run --config examples/production/sharp_request.json --output-dir runs/rapid --source-receipt source_identity.json
venv/bin/compose-cowling run --config examples/production/slow_request.json --output-dir runs/slow --source-receipt source_identity.json
venv/bin/compose-cowling run --config examples/production/analytic_request.json --output-dir runs/analytic --source-receipt source_identity.json
venv/bin/compose-cowling resume --run-dir runs/rapid
```

For the mixed request, expected exit 4. Wrong unit expected exit 2; explicit unavailable compiler expected exit 3. For an interrupted output example, after a completed test run, rename its commit.json to a test-withheld name (do not erase evidence), then resume. The new attempt must execute and retain the original attempt. A second identical resume must reuse it. See reproduce_candidate.py, which executes the documented sequence and negative controls, checks actual identities/physics, and records every exit. Use a fresh extraction for a new execution. Independent build binary bytes can differ (staging paths), compare exact scientific payload separately from the byte hash of the archive and actual binary.

Historical replay from the exact checkout (not the wheel; original script and inputs reside in repository): `COMPOSE_EOS_NATIVE_CACHE=/absolute/private/cache bash scripts/bench_c20_native_tov_pchip.sh 2 /absolute/new/replay`. Compare with `python3 scripts/audit_c20_tov_migration.py --baseline data/cowling_c17_extended_branch_20261122/REAL_P2_INITIAL --current /absolute/new/replay --output /absolute/new/comparison.json`. The strict comparator is expected to report differences for this source epoch; do not overwrite baseline. N13 raw difference ledger and diagnostic are preserved separately.

The packet's payload_manifest.json verifies immutable members. Fresh run receipts and final release_manifest.json are separate from the archive to avoid circular hashes. Their actual source/build/result identities and archive SHA256 are recorded in the final handoff.
