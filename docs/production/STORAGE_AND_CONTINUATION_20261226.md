# Reusable stellar calculations and local mode continuation

The comparison base is `3b18ec18f8b67b3fc8cf441372695383cbbf999c`. The [run summary](storage_reuse_20261226.json), [paired ledger](storage_cohort_20261226.jsonl) and [CompOSE receipt](compose_reuse_20261226.json) separate implementation checks from physical acceptance.

## Two previously unassigned pressure modes

The [new experiment](../../artifacts/production/continuation_20261226/replay.py) uses the archived source contracts, one ideal interface, fixed surface enthalpy 3e-8 and the existing N06 diagnostics and N07 selector. The historical N11/N13 jobs still describe the original controls. Their negative outcomes remain reproducible. The following decisions apply to the new, source-local continuation only.

| Case | Central density factors | Conversion | Finest root in Hz | Absolute difference from N09 in Hz | Minimum phase overlap | Largest relative step |
|---|---|---|---:|---:|---:|---:|
| B11 | 0.60, 0.575, 0.55 | rapid | 3038.301272 | 0.013023 | 0.997468 | 6.719% |
| B13 | 0.95, 0.90, 0.85, 0.80, 0.75 | slow | 2314.297339 | 0.005100 | 0.967422 | 11.067% |

B11 needed a midpoint because a direct step from 0.60 to 0.55 exceeded 12%. B13 needed an uninterrupted chain from the admitted 0.95 anchor. We tightened the TOV, shooting and root tolerances, and refined the geometry and scan spacing. Each of three settings scans the entire local interval within 12% of the predecessor and then bisects the sampling grid. Each sampled grid had one sign bracket. Numerical admission, one W and one V node, stable phase signatures and high and low phase W overlaps of at least 0.95 were required. The profile checks used 180, 360 and 720 points, the original normalized residual limit of 1e-5 and the junction limit of 1e-9. All 72 profiles passed. The largest frequency spread across controls at any step was 0.001067 Hz or less. The independent comparisons use stored 4096-element N09 Galerkin results, with the 1024 and 2048 levels retained. We did not rerun Galerkin assembly.

The result resolves these two local branch assignments under the stated controls. A finite scan cannot exclude missed zero pairs or tangencies. It gives no global mode-count theorem, migration equality, EOS admission, full-GR calibration or change to the frozen release. The benchmark verifier rejects six corrupted records per case, including broken lineage, a missing predecessor, a second candidate, a changed node count, a failed residual and an overlap below threshold.

## Stages and compatibility

Use the checkout's `python_frontend` on PYTHONPATH or its installed entry points. Choose a private local `NS_COWLING_CACHE_ROOT` outside synchronization. Its default is `~/.cache/ns-cowling-shared-v2`. The qualified native cache remains separate. The four stages are as follows.

1. `compose-research normalize COMPOSE_DIRECTORY` hashes the source files and checks finite data, density ordering, row counts and SI conversions. The internal reader avoids an unnecessary second normalized CSV.
2. `compose-research coefficients TABLE.csv --options OPTIONS.json` builds interpolation cells. The private NSCOEFF2 format retains the right endpoint slope used at exact knots. For a cubic in the normalized coordinate t the derivative at t=1 is (a1 + 2a2 + 3a3)/h. Serializing the constructed slope preserves its original rounding.
3. `compose-research star TABLE.csv --options OPTIONS.json` records the stellar state and one profile. The native NSSTAR02 state binds the EOS tag, central and surface conditions, solver, tolerances, step cap and radius limit. Fixed-pressure runs canonicalize inactive mass brackets.
4. `compose-research shot` and `compose-research spectrum` accept the same table and options. They reuse the background state by path and digest. Shots can disable mode profiles. Coupled ODE integration still runs for new frequencies. The matched research spectrum requires f and p1 topology. The general Python bracket API also supports higher overtones and returns `node_identity_pass`. Check it before interpreting slot names as physical labels.

The native tag is supplied by the verified wrapper. These local binary files require the same kind, endianness, executable and source identity. Never treat a bare restart as a trusted portable interchange. Each successful artifact includes a manifest, hashes and provenance. The lock guards publication, and revalidation fails closed if input bytes change. Preserve invalid entries for diagnosis. Directory references refer to the local cache. Explicit `--materialize` on prepare and build-adapters exports compatibility files. Treat exported table and sidecar as a pair. Use the separate versioned `run` and `resume` contract for existing production requests. The historical release copier requires explicit opt-in and a peak estimate.

## Evidence and reproduction

The 234 distinct normalized tables cover 109,776 intervals. An unchanged binary built at the base commit and the candidate ran with the same frozen central pressure, SI cutoff at the first pressure, matched quadrupole shooting and archived f and p1 frequencies bracketed within 0.001 Hz either way. Every paired native JSON result matched. All 234 background and 936 mode profile pairs matched by SHA-256. Each row hashes the concatenated binary SHA-256 digests in f inner, f outer, p1 inner, p1 outer, background order. Archive differences are bounded by 2.29e-8 Hz for f and 3.82e-8 Hz for p1. The maximum absolute surface residuals were 3.34e-16 and 3.47e-17 or less. The full backgrounds totalled 461,786,190 bytes. This quantity measures an avoided copy per extra complete scan. It is not a disk-reclamation measurement. The calculation tests replay, not blind discovery or a new mass closure for every star.

The fixed-mass control used the recorded December 21 settings. Native baseline and staged outputs again agreed. Against the older December 21 executable's archived result the frequencies agreed but background hashes differed, with mass relative change below 1e-15. The JSON retains the signed differences. On the fixed-pressure replay the second call preserved 34 existing files including content, inode and modification time. No cache file or payload byte was added. The interrupted mode stage resumed from its verified parents. A different physical table at the same path invalidated all downstream products.

The original and preprocessed 18-table sets agreed in SI values over 6,214 rows. The 10 positive and 8 negative C1–C11 decisions were preserved. The real64 and real128 rebuild probe covers the reader and writer modules only. The versioned native solver remains at its configured precision. The G22-enabled full-GR run, legacy campaign, RKTE and native Maxwell receipts are summarized separately. Three historical RKTE campaign tests were deselected by the unified runner. The frontend selection is recorded explicitly. Wheel and sdist build/install checks were not performed.

Run from the source tree, with a fresh scratch directory and a prebuilt baseline executable. Check the storage policy in AGENTS.md first. The Git-tracked receipts can be checked in place. For fresh numerical repeats place the six new files in a separate directory. Compare numerical fields with the stored receipts instead of overwriting them.

```bash
export PYTHONPATH="$PWD/python_frontend:$PWD:$PWD/scripts:$PWD/python_frontend/tests/full_gr"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
candidate=$(python3 -c "from compose_eos.native import ensure_native; print(ensure_native('solver')/'cell_solve')")
python3 scripts/verify_storage_cohort.py --baseline "$BASELINE" --candidate "$candidate" --scratch "$OUT/pairs" --jobs 5 > "$OUT/cohort.jsonl"
python3 scripts/verify_storage_reuse.py --work "$OUT/control" --output "$OUT/control.json"
python3 scripts/verify_compose_reuse.py --output "$OUT/compose.json"
study=artifacts/production/continuation_20261226
for case in B11 B13; do
    for level in 0 1 2; do
        python3 "$study/replay.py" "$case" "$level" "$OUT/$case.$level.json" || exit 1
    done
done
python3 "$study/verify.py"
```
