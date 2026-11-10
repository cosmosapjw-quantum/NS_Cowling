# Local LA0–LA9 validation report (synthetic scope only)

Base: `ae4ffbea75d5b778e0679abf05b8deb6ed1d0aef` (live `research/maxwell-abel-closure-compensation-v1`), child branch `research/maxwell-abel-closure-compensation-v1-local`. Not a source-backed TOV/Cowling result.

## DAG status
| Node | Status |
|---|---|
| LA0 | PASS (user-approved dirty-checkout exception; isolated clean worktree) |
| LA1 | PASS at source level for RHS/trace/interface (see native_python_closure_comparison.md); q definition in `background_at_q` not inspected |
| LA2 | NOT_RUN — no native/actual profile export (profile_manifest.json) |
| LA3 | PASS synthetic: 57 passed, 2 skipped (`--run-slow`), 59 collected; inventory, stdout, SHA reconciled in this run only |
| LA4 | PASS synthetic: two-sided spread ≤8.7e-12 at rtol 1e-12; surface residual agreement ≤1.1e-14. Actual fixture NOT_RUN |
| LA5 | PASS synthetic (T=I, one-sided states coincide, pipeline vs smooth reference 4e-15) |
| LA6 | PASS synthetic continuation, 1 root/conversion in scan window, slow and rapid separate, round-trip error ≤1.8e-12 rad/s; no mode labels |
| LA7 | PARTIAL: Python-internal RK4 vs DOP853 and formula transcription only; native-vs-Python NOT_RUN |
| LA8 | Closed with NOT_RUN items recorded |
| LA9 | PASS synthetic: trace-first and closure drift agree with observed to 3.6e-13; J≠1 negative controls discriminate (omit 0.13, double 0.15 vs 1e-12) |

## Failures found and fixed (M1/M2)
1. ENVIRONMENT_OR_BUILD_FAILURE: `getattr(np,"trapezoid",np.trapz)` evaluates `np.trapz` eagerly, which NumPy 2.4.2 removed → 13 baseline failures (compensated_abel.py, diagnostics.py). Fixed with lazy `hasattr` fallback; arithmetic unchanged.
2. PROVENANCE_FAILURE/test bug: `test_weighted_wronskian.py` missing `two_sided_matching_concomitant` import → NameError. Import added.
3. Packaging: tests import `mode_identity` and `maxwell_mode_identity` but the directory is `research/maxwell_mode_identity`; tests run via two symlink aliases in scratch (outside repo). Baseline before fixes: 14 failed, 42 passed, 2 skipped (stdout preserved).
4. PROFILE_SERIALIZATION_FAILURE: complex W/V jumps were serialized as real projections only. Red test captured (complex_jump_RED.txt), then added `interface_{W,V}_jump_{real,imag,abs}_*` fields; legacy fields unchanged; strict JSON (`allow_nan=False`) passes; no thresholding.

## Test count reconciliation
Historical 42 vs 43 not repeated. Current run: 59 collected = 57 passed + 2 skipped; the 2 skips need `--run-slow` and were NOT run (so not PASS).

## Non-claims
No physical f/p1/g labels; no finite-rate or dissipative law; no source-backed result; chi_ad≠chi_eq reduction not applied to actual source; normalized determinant angle not claimed holomorphic; runner uses synthetic center line and a non-physical J≠1 map only for negative controls. Complex-omega cases use bilinear (non-conjugated) determinant on raw E. Protected files (C7X, EOS, manifests, source-authority Fortran): unchanged (git diff vs base touches only research/maxwell_mode_identity).
