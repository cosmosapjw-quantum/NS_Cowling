# N11: public API, CLI, provenance and restart

Status: PASS_SCOPED. Numerical operators, native root admission and N07 identity gates are unchanged. This is an integration node, not a new accuracy certification or general mode-order theorem.

## Reproduction

From the checkout with the N10 qualified environment:
```sh
export PYTHONPATH=python_frontend
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -m compose_cowling.cli run --config examples/production/smooth_request.json --output-dir /tmp/cowling-n11-new
python3 -m compose_cowling.cli resume --run-dir /tmp/cowling-n11-new
```
The output directory for a new run must be unused. See the sharp, slow, mixed and analytic requests in the same examples directory. A mixed request is expected to return exit 4, not 0, if one case has unresolved identity. For Python callers use `run_request(config, output_dir=..., base_dir=...)` (paths relative to base_dir), `run_file` or `resume_run`. For an installed CLI, supply `--source-receipt` using an exported matching checkout identity; runtime files are verified against it. Do not fabricate a Git commit for an installed wheel. The actual installed run used the N10 dependency wheelhouse with hash checking and a read-only native source root.

## Research decisions R1-R10

| Stage | Result |
|---|---|
| R1 | Scope: new execution envelope around N01/N02/N06/N07/N10, no new physics or branch seed. |
| R2 | Existing contracts and numerical operators are authoritative; RFC 8259 and JSON Schema draft 2020-12 guide JSON transport; W3C PROV-DM and Sandve et al. (2013) support explicit input/process/result identity. |
| R3 | Distinguish root existence, accepted background, accepted identity and runtime failure. Undefined observables remain null with reasons. |
| R4 | Choose isolated native worker over in-process dispatch for each new case; no Python ODE fallback. |
| R5 | Canonical configuration, exact input bytes, representation, live source code, physical authority, environment and actual loaded binary jointly identify a run. Archive identity and representation identity are distinct. |
| R6 | Same-context serial review; independent native reviewer dispatch not exposed. Check positive and negative paths rather than infer general physical identity. |
| R7 | 13 known authority cases and 17 admitted labels projected and checked against original N02/N07/N08 and smooth receipts. |
| R8 | B13 p1 unresolved despite numerical candidate; preserve existing f acceptance. Three known smooth/rapid/slow cases admitted under unchanged gates. |
| R9 | Commit marker last, exact file hashes, atomic replacement and generation history. No missing-artifact reuse. |
| R10 | Actual checkout and installed execution parity, restart matrix and regression support scoped closure; remaining performance and release nodes are separate. |

## Implementation C1-C10

| Stage | Result |
|---|---|
| C1 | N11 isolated worktree from N10; reproduce missing run API test. |
| C2 | Strict versioned envelope and semantic validation; JSON Schema for checkout consumers. |
| C3 | Source resolver, exact input snapshot, checked archive member chain and central/cutoff controls. |
| C4 | Native worker uses existing TOV and mode routines, finite scans and 180/360/720 profile refinement. |
| C5 | Authority projection and preexisting mode identity constraints; no new accepted unknown branch. |
| C6 | Public API/CLI, fresh subprocess, actual binary receipt, typed failures and uncertainty dispositions. |
| C7 | Transactional attempt generation, marker validation, stale and interrupted recovery. |
| C8 | 23 new tests plus integrated 351-test run, actual installed wheel run and resume. |
| C9 | Serial bounded review; compare exact physics and validate marker members, schemas, code and binary hashes. No independent reviewer claim. |
| C10 | Execution commit, evidence archive, fixed DAG status overlay and handoff; publish only scoped results. |

## Request/result boundaries

- Envelope: ns_cowling.production.run.v1; each case has case_id, source locator, request. N01 physical request remains unchanged. Explicit density/pressure/enthalpy/energy central quantities; finite cutoff, closure and interface law checked. Sharp phase match uses existing native 0.5 fraction; N01 smooth field is fixed placeholder, actual controls recorded.
- Native table path uses NativeSourceEOS and solve_tov_contract; analytic N08 fixture evaluates algebraic EOS callback with native TOV/oscillation integration. Analytic fixture is not an additional tabular-source certification.
- _run_worker.py retains candidate evidence, mode identity disposition and actual controls. Finite scan and profile refinements do not prove completeness. Only known qualified same-model seeds and strict N07 signature/overlap/step gates can admit labels. Authority projection verified against original receipts by verify_authority.py.
- Result schema ns_cowling.production.result.v1 separates physical, execution and provenance fields. Only the local root-polishing estimate is evaluated in this run. Other uncertainty fields are UNKNOWN or NOT_EVALUATED, not zero and not a new total N09 error.
- Exit 0: accepted; 2: request/schema; 3: environment; 4: physical/identity unresolved or rejected. Mixed precedence 2 > 3 > 4 > 0. Failed attempts and accepted portions remain visible.
- Every completed attempt is bound to actual input/config/source/physics/build/environment identity; marker hashes 13 members. Fresh execution uses a subprocess; run-directory flock serializes mutations. A missing marker, missing member, changed input bytes, tolerance or compiler profile cannot reuse stale evidence. Identical request can reuse only completed validated matching artifacts.
- Results in this node were computed at implementation commit 2aa410a3f3b2f31651f6fd7610b11af593cbbc12, tree f779e374eeb4363a19e7638b3b191b42dd940217. A subsequent documentation/evidence-only commit preserves that identity rather than pretending the receipt was produced by a commit containing itself. Actual installed sources match 98 live logical source files; an external source receipt is not a signed attestation.

## Evidence and limitations

See artifacts/production/N11/end_to_end_results.json, test_summaries/, final.log and run_evidence.tar.gz. The Git archive preserves actual process and result receipts; duplicated raw input.bin and representation.json snapshots are omitted only in that archive, with every omitted hash recorded. The local complete evidence archive contains all 519 files; test-withheld marker and deliberately removed result are stored under their test relocation names. Native binary bytes, actual manifests, wheel/sdist and complete evidence are backed up separately. Earlier failed red test and intermediate results remain distinguishable from final execution.

No new claim of generic identity, all-EOS accuracy, or release certification. Existing prepare/build-adapters/audit-direct/verify-existing dispatch and implementations remain unchanged; CLI help and a 234-row synthetic metadata-only verify-existing fixture exercised. The old historical release layout itself is absent, so the full legacy campaign was not rerun. N11 installs the wheel in an isolated environment; sdist closure is tested but N11 sdist installation is not repeated (N10 performed both). JSON schemas are published in checkout, semantic validation is installed. No public vendor redistribution clearance inferred. Wolfram context request timed out; no CAS result claimed. Native independent subagent not exposed, serial fallback recorded.

References: RFC 8259 https://www.rfc-editor.org/rfc/rfc8259 ; JSON Schema validation https://json-schema.org/draft/2020-12/json-schema-validation ; PROV-DM https://www.w3.org/TR/prov-dm/ ; Sandve et al., Ten Simple Rules for Reproducible Computational Research (2013), https://doi.org/10.1371/journal.pcbi.1003285.
