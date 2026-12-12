# Mass-dependent Cowling research DAG (2026-11-09)

## Authority

- Repository: cosmosapjw-quantum/NS_Cowling
- Research branch: research/mass-dependent-cowling-v1
- Base SHA at branch creation: a09ec30d74b363652d2d1aefe990557c468679dd
- PR #3 remains open/draft/unmerged and is not modified.
- Frozen smooth cohort: 13 crusts × 3 admitted cores × 6 smooth methods = 234 rows / 39 paired core-crust combinations.
- Old spectra have only the fixed target mass 1.3300106263 solar masses; reuse audit says zero modes were recomputed.
- Historical method token maxwell is a smooth bridge, not a sharp density jump.

## Dependency graph

\[
\text{frozen cohort and provenance}
\to TOV\ M(P_c)
\to \text{connected rising branch}
\to \text{adjacent-}P_c\text{ target bracket}
\to \text{native mass-root solve}
\to \text{Cowling roots and W/V identity}
\to \text{six-method paired maps}
\to \text{refinement and benchmarks}
\to \text{publication decision}.
\]

Mechanism and inference extensions branch from the verified mass-dependent spectrum. They are not silently included in the present implementation.

## Node ledger

| ID | Node | Status | Exit evidence |
|---|---|---|---|
| MD-00 | Freeze 234-row cohort, projected EOS tables, release summary and checksums | PASS_READ_ONLY | 13 crusts, 3 core families, 6 smooth methods. All old spectra at 1.3300106 solar masses. |
| MD-01 | Stable-branch extractor and paired estimands | IMPLEMENTED_CI_PENDING | Tests cover first turning point, failed-sample barriers, adjacent target brackets and no-imputation six-method pairing. |
| MD-02 | Exact-backend TOV-only sequence and explicit numerical limits | IMPLEMENTED_CI_PENDING | `solve_cowling_tov_star` calls `cell_solve task=star` with v5 `r0=10 m`, `rtol=1e-9`, `step_cap=0.05`; configurable radius limit defaults to historical 1e6 m and is set to 1e8 m for the exploratory scan. Explicit Pc brackets remain optional and preserve the old default. |
| MD-03 | Six-model high-tail pilot: BBB_BHF2 × GPPVA_FSU2, all six methods and eight masses | RETRY_PENDING | Run 42598463512 failed due a non-comparable TOV backend and the 1e6-m radius cap. Run 42599325312 passed helper tests but stopped at a `solve_model` radius-limit keyword/signature mismatch before native compilation/TOV. The signature correction is pending; baseline parity and branch coverage remain untested with the shared backend. |
| MD-04 | Full 234-EOS × eight-mass execution | NOT_RUN | Manual workflow dispatch with cohort=full; 48 log-pressure TOV samples per EOS. |
| MD-05 | Mass-response and coverage analysis across 39 fixed pairs | NOT_RUN | Complete-pair denominators, paired ranges, per-core/per-crust maps, method sign reversals and peak mass locations. |
| MD-06 | ODE/step/root refinement versus effect size | NOT_RUN | Frequency movement no larger than 0.1 of the smallest reported paired effect. |
| MD-07 | Direct recognized matching-prescription baselines | NOT_STARTED | Simple concatenation as a non-physical control; linear P(epsilon); Canullán-Pascual thermodynamic P(epsilon) interpolation; CUTER-like/documented thermodynamic crust reconstruction. |
| MD-08 | Independent Cowling/full-GR benchmark | NOT_STARTED | Representative low-, reference- and high-mass points; Cowling systematic offsets separate from matching shifts. |
| MD-09 | Eigenfunction/acoustic-cavity mechanism | NOT_STARTED | Matching-region overlap and acoustic travel time; variational kernel only after boundary/matching derivation. |
| MD-10 | Maximum mass, crust thickness/mass and tidal Lambda | PARTIAL_BLOCKED | TOV M,R sequences are in scope. Resolved turning point is only an Mmax candidate; crust event data and Love-number solver are not in this increment. |
| MD-11 | Source-backed CompOSE EOS and NICER/tidal inference | BLOCKED_UPSTREAM | Requires source provenance, thermodynamic admission and structural/tidal observables. |
| MD-12 | Publication claim gate | NOT_READY | JKPS/EPJA after MD-03–08, direct baselines and cohort coverage; A&A/MNRAS after MD-10–11; PRD only with new theory/full-GR result. |

## Analysis contract

For y in {f,p1}:
\[
\Delta_m^{(y)}(M;c,s)=100\left[y_m(M;c,s)/\bar y_6(M;c,s)-1\right].
\]
Only complete six-method cells enter paired summaries. No imputation. Report complete-pair count at every mass. The 234 rows are a finite crossed design, not independent microscopic EOS samples or a posterior.

## Stop and reject conditions

- Reject a target mass not bracketed within the connected rising-M(Pc) branch.
- Do not label a truncated branch endpoint as Mmax.
- A failed TOV sample is a branch barrier; do not bridge it.
- Reject a spectrum row with failed mass closure, failed shooting residual or unresolved/wrong W/V identity.
- Reject incomplete six-method cells from paired estimands; do not impute.
- Do not infer published-method novelty from the six smooth bridges alone; direct matching-prescription baselines are a separate gate.
- A converged Cowling root is not a full-GR QNM and supplies no damping time.
- The legacy maxwell method label is a smooth bridge, not a sharp density-jump construction.
- Do not claim crust mass/thickness, tidal deformability, observational inference or a sensitivity kernel from the current increment.

## Immediate next action

Re-run the six-model pilot after the same-cell TOV-only backend, configurable radius limit and validator correction are pushed. Inspect baseline M/R parity and all sequence samples first. Do not dispatch the full cohort unless the pilot has valid 1.0- and 1.33-solar-mass paired cells and the M/R, mass-residual, shooting-residual and node gates pass. Runs 42598463512 and 42599325312 have zero valid spectra and must not be cited as scientific results.


## Source-identity qualification

MD-02b reproduces the 35 paths and their order from the v5 compile manifest and hashes the current branch source bytes into a runtime build key. The release summary records source_zip_sha256 b2c0dcaf6a5b07956cf8d33c39651d4ade32f44b4c49b33aa08fd84fb458185b, but the Dropbox source archive was not independently downloaded/hashed in this session. Therefore source byte identity versus the archived release is UNVERIFIED; do not call it byte-identical. The next runner manifest records both the reference archive hash and current runtime build key.


## Additional theory/mock node (2026-11-09)

| ID | Node | Status at code-push preparation | Exit evidence |
|---|---|---|---|
| MD-13 | Smooth Cowling forward first variation plus fixed-mass composition | DERIVED_AND_ANALYSIS_MOCK_CHECKED; EXACT-HEAD_CI_PENDING | Matrix tangent S_zeta'=A S_zeta+A_zeta y; simple-root derivative -D_zeta/D_omega; deterministic synthetic ODE root/finite-difference comparison. No physical EOS kernel claim. |
| MD-14 | Whole-domain thermodynamic q-path mock admission | ANALYTIC_EXTREMA_CHECK_ADDED; EXACT-HEAD_CI_PENDING | Polynomial extrema over t in [0,1], q_min=4/5, (dq/dt)_min=137/550; exact pressure-integral endpoint constraint. |

The selected research-loop scope for this increment is R2/R4/R5/R7 plus C5/C6: literature triage, hypothesis/model refinement, analytic derivation, deterministic mock experiment, implementation and exact-head checks. Native subagent dispatch was unavailable and was not run. The next physical acceptance gate remains MD-03, the six-model pilot; MD-04 full-cohort execution is not authorized by a failed or unverified pilot.


## Branch-topology and radial-stability audit (2026-11-09)

| ID | Node | Status | Exit evidence |
|---|---|---|---|
| MD-03 | Six-model 24-point pilot | FAILED_PHYSICAL_GATE | Exact v5 baseline M/R passes at machine precision; first rising-proxy peak is only 0.7432–0.7434 Msun; zero admitted spectra; validator correctly rejects the required 1.0 Msun paired cell. Actions 42610037961, artifact 13668724637. |
| MD-15 | All monotonic M(Pc) candidate segments | IMPLEMENTED_CI_PENDING | New extractor partitions contiguous TOV blocks into rising/falling/flat segments, shares local turning points, preserves failed/missing-index barriers and marks every segment radial_stability_status=unresolved_requires_radial_mode_spectrum. |
| MD-16 | Direct radial eigenvalue branch classification | NOT_IMPLEMENTED_BLOCKS_SECONDARY_BRANCH_USE | Requires a radial Sturm-Liouville solver, explicit Gamma_1 closure, centre/surface boundary conditions, and interface transfer law where a true discontinuity exists. |

The 24-point artifact reveals a common low-compactness first maximum (about 0.743 Msun, R about 1232 km) followed by a large M/R excursion and a later rising interval reaching about 1.915 Msun. This is an observed coarse-grid topology only. It is neither a certified first-branch maximum mass nor proof of stability recovery. A new 96-point scan is staged to test resolution. No full 234-EOS run is authorized.

The radial stability gate is the nodeless fundamental eigenvalue omega_0^2, not the sign of dM/dPc alone. The selected perturbative closure must be declared: Gamma_eq=(epsilon+P)/P*dP/d epsilon for instantaneous barotropic equilibrium, or Gamma_1=(epsilon+P)/P*(partial P/partial epsilon)_(s,Y_i) for frozen composition. These need not coincide. The current finite-positive-pressure surface cutoff also needs a physical continuation or a derived finite-cutoff boundary condition before radial eigenvalues can be trusted.

The detailed equations, pilot table, acceptance gates and references are in docs/MASS_SEQUENCE_BRANCH_STABILITY_AUDIT_20261109.md.


## 96-point pilot execution and 192-point refinement (2026-11-09)

| ID | Node | Status | Exit evidence |
|---|---|---|---|
| MD-15 | Candidate-segment extractor | PASS_IMPLEMENTATION_VERIFIED | Actions 42611801783: mass-sequence tests 10 passed; all six 96-point TOV scans completed with 96/96 valid samples; segment records preserve all turns/gaps and stability=unresolved. |
| MD-17 | Six-model 96-point topology pilot | PASS_EXECUTION_HOLD_SCIENCE | Baseline M/R reproduction passes for all six; 0/48 f/p1 rows and no 1.0 Msun paired cell. First peak shifted materially from the 24-point scan. Artifact 13670407745, SHA-256 ecafc110e8b9d0196dfb4bb341da2ee54273f5d61767cca7c36e502a40737b7d. |
| MD-18 | Six-model 192-point topology refinement | QUEUED_BY_NEXT_PUSH | Compare first-turning-point M/R/Pc and all method-dependent turns against the 96-point values. Do not run spectra or label stability. |

At 96 points, the first sampled maximum ranges from 0.7650195 to 0.7651069 Msun at Pc = 0.226758–0.227326 MeV fm^-3, R = 1879.8–1889.0 km. The maxwell compatibility method, which is a smooth zero-density-jump bridge, exhibits an additional candidate max/min pair inside its low-cs2 bridge. This is an observed sequence feature, not a stable branch label. Full details and the 24-to-96 nonconvergence observation are in docs/MASS_SEQUENCE_BRANCH_STABILITY_AUDIT_20261109.md.


## 192-point pilot and independent TOV benchmark (2026-11-09)

| ID | Node | Status | Exit evidence |
|---|---|---|---|
| MD-18 | Six-model 192-point topology pilot | PASS_EXECUTION_HOLD_SCIENCE | 1152/1152 TOV integrations valid; all six frozen-v5 M/R anchors pass; 0/48 f/p1 rows; no 1.0 Msun paired cell. Artifact 13673520039, SHA-256 e460c295af38a70444e6139fb82aa037b3be4718e29d172db7be31d358abbff5. |
| MD-19 | Same-EOS independent SciPy TOV reference | IMPLEMENTED_CI_PENDING | New DOP853 direct-r SI TOV solver rebuilds native-knot cubic-Hermite P(mu), then compares M/R with v5 cell_solve at five selected Pc values. Acceptance: max relative M/R difference <= 1e-6. |
| MD-20 | 384-point six-model topology refinement | QUEUED_BY_NEXT_PUSH | Resolve remaining first-minimum radius and maxwell-bridge fold location movement. No radial stability labels or spectra. |

The 96-to-192 first-max mass shift is small (about 2.2e-4 relative), but first-max radius moves by about 1.6% and the first-minimum radius by more than a factor of two in the css row. This is not a converged mass-radius topology. The maxwell compatibility bridge's extra fold persists, with its intermediate maximum moving from Pc about 1.1164 to 1.0415 MeV fm^-3 and its intermediate minimum from Pc about 1.8976 to 1.9619 MeV fm^-3. This remains a smooth bridge, not a density-jump Maxwell construction. See docs/MASS_SEQUENCE_BRANCH_STABILITY_AUDIT_20261109.md.


## 384-point pilot and independent TOV diagnostic repair (2026-11-09)

| ID | Node | Status | Evidence |
|---|---|---|---|
| MD-20 | 384-point native six-model TOV topology | PASS_EXECUTION_HOLD_SCIENCE | 2304/2304 TOV integrations valid; all six frozen v5 M/R anchors pass; 0/48 f/p1 roots. First maximum mass is stable to about 2.6e-5 relative from 192 points; first-minimum radius remains unconverged. Actions 42616463263, artifact 13671829050. |
| MD-19a | Initial same-EOS SciPy TOV reference | CONCERN_NUMERICAL_TOLERANCE | 4 native-Hermite EOS tests pass. Five DOP853 vs v5 cases produced max relative mass 3.60164e-7 and radius 1.46572e-6; the 1e-6 radius criterion narrowly failed. |
| MD-19b | Per-case SciPy/native refinement receipt | REPAIR_PUSHED_CI_PENDING | The comparison code now saves per-case coarse/tight SciPy and baseline/tight Fortran results before acceptance. SciPy rtol/max-step and Fortran q-step are refined. 1e-6 remains unchanged. |

The first maximum is nearly converged in mass but not in radius; the following minimum remains badly radius-sensitive. The maxwell-labelled smooth bridge retains its extra local fold pair. These sequence pieces remain kinematic only, and no radial-stability label is assigned.


## Exact-head structural TOV result and reporting repair (2026-11-09)

| ID | Node | Status | Evidence / next condition |
|---|---|---|---|
| MD-19b | Same-EOS independent SciPy TOV acceptance | PASS_NUMERICAL / ACTION_REPORTING_FAILURE | Five-point refined comparison: max relative M=1.6233e-8, R=1.1433e-7, both below unchanged 1e-6. Per-case receipt is preserved in artifact 13673098470. |
| MD-21 | CLI receipt-schema regression repair | IMPLEMENTED_CI_PENDING | The post-compute CLI used obsolete v1 metric keys and raised KeyError; printer now uses the persisted v2 nested schema and a regression test covers the CLI boundary. |
| MD-22 | Six-method mass-pair validator | SCIENCE_HOLD | 0/48 admitted spectra and 0 complete paired cells; first rising-proxy endpoint is about 0.7653 Msun, below the 1.0 Msun target. Do not widen target coverage or extrapolate. |
| MD-23 | Direct radial fundamental-mode stability | NEXT_PHYSICAL_GATE | Implement/verify the nodeless radial eigenvalue omega_0^2 problem with declared perturbative closure and a valid surface condition before allowing modes on secondary rising intervals. |

Run 42617251360 completed 2304/2304 TOV integrations and all frozen-v5 anchor checks. The independent same-interpolation SciPy DOP853 comparison passed its numerical 1e-6 acceptance, but the job status was failure because the CLI summary indexed obsolete keys after writing the passing receipt. The mass-pair validator was skipped by that step failure; even after repairing the reporting bug, it is expected to hold because the selected pilot still has 0/48 modes and no complete 1.0 Msun six-method cell. Overall workflow green is not the exit criterion; physical stability and mode identity remain the controlling gates.


## Surface boundary and radial-stability gate (2026-11-09)

| ID | Node | Status | Evidence / next condition |
|---|---|---|---|
| MD-24 | Shared low-density continuation diagnostic | HISTORICAL_DIAGNOSTIC_ONLY / NO_MODEL_SELECTED | The R13 tangent/curvature tails satisfy a mathematical barotropic closure but are synthetic EOS extensions. They are retained only as historical diagnostics and are excluded from the primary EOS-preserving analysis. |
| MD-25 | Synthetic EOS extension to (P=0) | SUPERSEDED_FOR_PRIMARY_PATH | Do not extend or append EOS rows in the primary study. A physical P=0 continuation is blocked until a sourced low-density crust EOS and a compatible surface boundary are specified. |
| MD-26 | Direct radial fundamental eigenvalue | BLOCKED_ON_PHYSICAL_LOW_DENSITY_EOS_AND_SURFACE_BC | Solve for nodeless (omega_0^2) only after a physical low-density EOS and justified surface boundary condition are available; retain centre regularity, node count and eigenvalue convergence. Initial (Gamma_1=Gamma_{eq}) supports only barotropic-equilibrium stability. |
| MD-27 | Full-star mass-dependent Cowling modes on classified stable segments | BLOCKED_ON_MD-26_AND_PHYSICAL_SURFACE | Require a converged radial-stability label, a physical surface condition, and validated f/p1 root identity before complete-star target-mass scans. |

The R13 surface analysis found the first five ((n_b,P,\\epsilon,\\mu_b)) knots to match across the six projected EOS files and explored synthetic tangent/curvature tails. Those tails remain historical mathematical diagnostics only. Their common starting knots do not justify selecting an artificial crust or surface continuation, and no such continuation is admitted in the current primary analysis. R14 instead measures truncation at exact native pressure knots without altering the supplied EOS.


## Exact-head outcome after CLI repair (2026-11-09)

| ID | Node | Status | Evidence |
|---|---|---|---|
| MD-21 | SciPy TOV receipt-schema CLI repair | PASS_CODE_AND_REGRESSION | Actions 42618432567: 5/5 independent-Hermite/CLI tests pass; CLI prints all v2 receipt groups with no KeyError. |
| MD-22 | Six-method mass-pair validator | SCIENCE_HOLD | Validator intentionally fails: required 1.0 Msun mass has no complete six-method pair; 0/48 roots and 0 complete cells. |
| MD-24 | Shared low-density continuation diagnostic | HISTORICAL_DIAGNOSTIC_ONLY / NO_MODEL_SELECTED | The R13 tangent/curvature tails satisfy a mathematical barotropic closure but are synthetic EOS extensions. They are retained only as historical diagnostics and are excluded from the primary EOS-preserving analysis. |
| MD-25 | Thermodynamic extension to (P=0) | SUPERSEDED_FOR_PRIMARY_PATH | R13 synthetic tails are diagnostic only. A physical P=0 model requires a sourced low-density EOS; do not append a synthetic tail to the primary table. |
| MD-26 | Direct radial fundamental eigenvalue | BLOCKED_ON_PHYSICAL_LOW_DENSITY_EOS_AND_SURFACE_BC | Solve for nodeless (omega_0^2) only after a physical low-density EOS and justified surface boundary condition are available; retain centre regularity, node count and eigenvalue convergence. Initial (Gamma_1=Gamma_{eq}) supports only barotropic-equilibrium stability. |
| MD-27 | Full-star f/p1 on classified stable segments | BLOCKED_ON_MD-26_AND_PHYSICAL_SURFACE | No complete-star mass-dependent Cowling roots until radial eigenvalue/node, sourced low-density EOS and physical surface boundary gates pass. |

Actions run 42618432567 was executed on code HEAD `2e4dc9982238bd937a92019dd46580b37923998f`. All code and numerical TOV steps passed, including the receipt-schema regression and refined SciPy/native structural comparison. The workflow ended in failure only at the physical 1.0 Msun pairing validator: the first rising-branch proxy ends at approximately 0.7653 Msun, so all 48 requested mass rows are outside it. Artifact 13675450289 has verified SHA-256 `30922c2fafd5260d3c03d6852057530555cd997a64962d5b59d3f8af966af2ee`. A subsequent docs-only commit records the result and the surface-continuation diagnostic; the code tested by the run is unchanged.


## EOS-preserving native-table boundary audit R14 (2026-11-09)

| ID | Node | Status | Evidence / next condition |
|---|---|---|---|
| MD-28 | Native pressure-knot selector and source-integrity guards | PASS_CODE_AND_TESTS | Existing CSV rows are read in source order; pressure must be strictly increasing; cutoff selection returns only exact source-row P, epsilon, n_b and mu_b values; no source file is written. |
| MD-29 | Six-method native finite-pressure TOV cutoff scan | PASS_EXACT_HEAD_48_OF_48 | Actions 42640660436 on exact HEAD `aff4e6ad2789555648f2e564a96bbabd952ee4ac`: 48/48 native TOV integrations, zero failures, all six 323-row source EOS SHA-256 values unchanged, all six row-1 frozen M/R baselines reproduced within 2e-5. |
| MD-30 | Native TOV background-profile preservation | PASS_48_OF_48 | All 48 backend-exported finite-domain background CSVs have verified SHA-256 and row count. They do not extend below the selected positive-pressure endpoint. |
| MD-31 | Physical P=0 completion and full-star radial boundary | BLOCKED_ON_SOURCED_LOW_DENSITY_EOS | No crust EOS, synthetic tail, or vacuum continuation is selected in the primary analysis. A physical P=0 surface and radial boundary condition remain unavailable from the current input tables alone. |
| MD-32 | Finite-domain radial/Cowling diagnostic | DESIGN_DECISION_REQUIRED | May be explored only if explicitly named a truncated-domain eigenproblem with a mathematically justified positive-pressure boundary condition. Do not label its roots as complete-star f/p modes. |

The source cohort is GPPVA_FSU2 x BBB_BHF2 with methods css, cubic_F, cubic_P, maxwell, quintic_F and quintic_P. All six raw projected CSVs have 323 rows and identical first native thermodynamic knots. The minimum pressure is (9.000000079422\times10^{-12}\;\mathrm{MeV\,fm^{-3}}>0), so even the native table-edge endpoint is not the vacuum surface.

The eight selected source rows are 1, 3, 4, 6, 7, 11, 15 and 20 (actual log-pressure offsets 0, 0.311229, 0.467474, 0.779805, 0.936080, 1.560687, 1.994697 and 3.049259 dex). Each method uses its exact source row at the same index and its frozen reference central pressure. No EOS rows are appended, rewritten, reordered or interpolated as new table entries.

At source row 20 relative to row 1, the enclosed mass change is about (-4.54\times10^{-10}) and the radius of that finite-pressure isobar changes by about (-0.2137\%\), approximately (-24.1\,\mathrm{m}). The result says that the mass integral is effectively saturated within this sampled low-pressure part of the supplied tables, while the coordinate location of the selected isobar still moves. It does not estimate the missing outer-crust thickness or the P=0 radius.

The R13 synthetic tail branch is retained for reproducibility but is withdrawn as the primary surface strategy. The legacy synthetic-surface workflow is manual-dispatch only. MD-25 is superseded; MD-26 and MD-27 remain blocked until the physical low-density EOS and boundary issue is resolved. The R14 artifact has ID `13684872040`, size 18,300,545 bytes and SHA-256 `e124339e932636e9e08c92298b2e1269aca3fac4980230083a28a3451421d8f3`.


## R15 full-cohort finite-pressure low-density cutoff diagnostic (2026-11-10)

This R15 track is an EOS-preserving TOV-only truncation diagnostic on the existing 234 projected tables. It does not replace the mass-dependent f/p1 programme and does not close the P=0/radial-stability gates.

| ID | Node | Status | Evidence / boundary |
|---|---|---|---|
| R15-01 | Full projected-cohort native-density preflight | PASS_234_OF_234 | Actions [42650145210](https://github.com/cosmosapjw-quantum/NS_Cowling/actions/runs/42650145210): 234/234 projected table hashes match the frozen spectrum summary and remain unchanged; source-row order is preserved; 1,872/1,872 native cutoff knots selected; no TOV integrations in this preflight. |
| R15-02 | Full 39-pair × 6-method × 8-cutoff TOV scan | PASS_1872_OF_1872 | Actions [42650666976](https://github.com/cosmosapjw-quantum/NS_Cowling/actions/runs/42650666976), code HEAD `16f44113464987c2043d1b6c70a028f936af16e8`: 1,872 cases all `ok`; 234/234 source tables unchanged; 234/234 native-edge baselines reproduce to near machine precision; 312/312 complete six-method pair×cutoff cells; zero failures and zero synthetic EOS. |
| R15-03 | Background-profile provenance and downloadable evidence | PASS_1872_OF_1872 | Repack Actions [42651779185](https://github.com/cosmosapjw-quantum/NS_Cowling/actions/runs/42651779185): original 752-MB artifact revalidated inside GitHub, then split into four profile shards plus core/index. All 1,872 profile SHA-256 and data-row counts were independently checked after download; all six ZIP digests and archive integrity checks pass. |
| R15-04 | Paired cutoff response summary | PASS_DESCRIPTIVE_SCOPE | At row 217, mean internal-isobar mass change is -0.00301608% and radius change -3.934502% relative to the same method/table row-1 isobar. Core-family mean radius responses: BBB_BHF2 -3.475964%, GM_GM1 -4.622658%, RG_SLY4 -3.704885%. Six-method spread is much smaller than the core-conditioned contrast for this selected finite-pressure diagnostic. |
| R15-05 | Row-217→218 native cubic-Hermite representation audit | PASS_234_OF_234 | Actions [42654562160](https://github.com/cosmosapjw-quantum/NS_Cowling/actions/runs/42654562160): all 234 cells have positive P'' and nonnegative whole-cell causal margin under the exact Fortran endpoint tests; chi=c_s^2/c^2 is monotone increasing with zero interior stationary points; global chi range 1.830688e-4–2.950720e-3; endpoint first-law closure max 2.392e-16. No source changes or TOV runs. |

### Interpretation limits

The eight cutoffs use source rows `(1, 9, 17, 23, 52, 73, 116, 217)`, shared by all 234 projected tables. The last cutoff remains at (P_{\rm cut}>0); row 1 is also a finite-positive-pressure internal isobar. The reported values are (M(r_{\rm cut})) and (r_{\rm cut}), not full-star M/R. R15 therefore does not provide a physical surface-radius correction, outer-crust mass/thickness, crust-core transition location, radial-stability eigenvalue, or complete-star Cowling modes.

The legacy `maxwell` matching token remains a smooth bridge in this cohort and is not a sharp first-order Maxwell interface.

### Updated next-gate ordering

1. R17 constrained reconstruction comparison: retain the current q-preserving exact-integral projection as baseline A; define alternative movable variables and data-fidelity objectives explicitly, then map source-pressure-knot and Hermite failures to upstream source/phase provenance before any TOV/mode propagation.
2. MD-31 remains blocked: source-backed low-density crust EOS to (P=0) and a physical surface are not available from this cohort.
3. MD-32 remains a separate design choice: a finite-positive-pressure eigenproblem is admissible only if explicitly formulated as a truncated-domain problem with a justified boundary condition.
4. MD-26 radial (\omega_0^2) and MD-27 full-star mass-dependent Cowling f/p1 remain blocked until a sourced low-density EOS and a validated surface/perturbation boundary condition exist. The initial (Gamma_1=\Gamma_{eq}) route would support only barotropic-equilibrium stability; it is not frozen-composition stability.

Full result report: `docs/R15_FULL_COHORT_TOV_RESULTS_20261110.md`. Full input preflight: `docs/R15_FULL_COHORT_NATIVE_DENSITY_PREFLIGHT_20261110.md`. Representative row boundary diagnostic: `docs/R15_ROW217_218_BOUNDARY_DIAGNOSTIC_20261110.md`. Whole-cell Hermite audit: `docs/R15_NATIVE_HERMITE_ROW217_218_AUDIT_20261110.md`. R16 projection/convexity audit: `docs/R16_NORMALIZED_TO_PROJECTED_AUDIT_20261110.md`.

## R16 full-cohort normalized-to-projected audit (2026-11-10)

| ID | Node | Status | Evidence / interpretation |
|---|---|---|---|
| R16-01 | Reproduce frozen q-isotonic projection | PASS_234_OF_234 | Actions [42666868668](https://github.com/cosmosapjw-quantum/NS_Cowling/actions/runs/42666868668), code HEAD `858c5d5639e0140e53c6f27b6e504eb261c05b01`: independent PAV/q-linear/exact-pressure-integral reconstruction matches all 234 projected CSVs with max relative mismatch 0.0; source and projected hashes unchanged. |
| R16-02 | Raw vs projected whole-cell Hermite admissibility | PASS_PROJECTED_109776 / SOURCE_REJECTED_24505 | Across 109,776 cells, raw normalized input rejects 24,465 by strict convexity and 24,505 by stability/causal margin (40 stable-but-acausal); projected solver input rejects none. This is an input-representation comparison, not a verdict on the upstream physical model. |
| R16-03 | Sparse row-217→218 contrast | PASS_DIAGNOSTIC | Raw source cell fails in 144/234 tables: all 8 GPPVA families (18/18 tables each); it passes in the 5 SPG families. Projected row-217→218 cell passes 234/234. |
| R16-04 | Pressure-knot convexity obstruction | PASS_447_SECANT_DROPS | There are 447 downward adjacent pressure-secant transitions across 234 normalized tables; projected pressure secants have zero decreases. The largest drop is -21.3709% (GPPVA_TM1e, source row 290). An exactly pressure-knot-preserving convex interpolant cannot exist for any table containing such a decrease. |
| R16-05 | Density localization | PASS_109776_CELL_MAP | Raw stability/causality failures are not confined to the lowest-density crust prefix: 82.87% in geometric-midpoint bin 0.002–0.01 fm^-3 and 44.27% in 0.01–0.1 fm^-3; projected failures remain zero. See density-bin CSV and detailed report. |

### R16 interpretation boundary

The 234 inputs are the frozen normalized matched tables under `eos_original_normalized`; the outputs are derived projected solver inputs under `eos_projected`. Neither should be conflated with the repository's separately stored raw CompOSE package or its upstream source hashes.

The projector's (q=n_B/\mu_B) is already nondecreasing in all 234 source tables, so PAV does not pool any knots. The main change is to reintegrate pressure from (dP/d\mu_B=n_B), then set (\epsilon=\mu_B n_B-P). The source algebraic First-Law residual is small, but that identity does not alone guarantee differential compatibility.

For convex (P(\mu_B)), adjacent secant slopes (s_i=\Delta P_i/\Delta\mu_i) must be nondecreasing. The 447 decreases show that exact preservation of all source pressure knots and convexity cannot both be achieved in those data sequences. This is a constraint on the matched/normalized sequence, not proof that the upstream microphysical EOS itself is unstable.

### Updated next-gate ordering

1. **R17 constrained joint-q pilot: PASS / limited negative result.** The 4-table × 2-quadrature × 5-lambda study is recorded in `docs/R17_JOINT_Q_RECONSTRUCTION_PILOT_20261110.md`. All 40 candidates are admissible and lambda=1 reproduces baseline A, but pressure RMS improves by only 0.001095 percentage points (mu weighting) or 0.000268 points (log_n weighting) at lambda=1e-4. The row-218 local pressure mismatch remains essentially unchanged. Do not scale this objective family to all 234 tables.
2. **R18 source/matching localization:** map the 447 raw pressure-secant decreases by source row/density, matching metadata and source phase/composition records where available. In particular, distinguish the 234 common low-density events from the additional higher-density events and determine why the historical `maxwell` bridge carries 177 of the 447 transitions.
3. Only after R18 identifies a source-backed mechanism and a materially distinct reconstruction should a bounded candidate set be propagated to TOV and spectra as separate versioned EOS artifacts. Do not overwrite the frozen primary cohort.
4. MD-31 still requires a sourced physical low-density EOS down to (P=0); MD-32 still needs a justified finite-domain perturbation boundary. Radial \\(\omega_0^2\\) and complete-star Cowling modes remain blocked.

R16 report: `docs/R16_NORMALIZED_TO_PROJECTED_AUDIT_20261110.md`. R17 report: `docs/R17_JOINT_Q_RECONSTRUCTION_PILOT_20261110.md`. R15 finite-pressure TOV and Hermite reports remain the records for their separate scopes.

## R17 constrained joint-q pilot (2026-11-10)

| ID | Node | Status | Evidence / interpretation |
|---|---|---|---|
| R17-01 | Four-table × two-coordinate × five-lambda joint-q fit | PASS_40_OF_40 | Actions [42669846775](https://github.com/cosmosapjw-quantum/NS_Cowling/actions/runs/42669846775), code HEAD `9fde7e2206a162530c03a77098c5fa7fa19eeba7`: all candidates generated, scale-relative KKT residual max 9.9943e-13, first-law max 2.2011e-16, no stability/causality failures. |
| R17-02 | Baseline-A identity and parent preservation | PASS | Lambda=1 reproduces the frozen projected EOS to floating-point roundoff; all four normalized and projected parent hashes unchanged. |
| R17-03 | Pareto/error-budget assessment | PASS_DIAGNOSTIC / PRESSURE_REPAIR_NOT_MATERIAL | At lambda=1e-4, mean pressure RMS mismatch improves by only 0.001095 percentage points for mu weights and 0.000268 points for log_n weights; the latter has smaller density RMS movement (0.0308% vs 0.0801%). Row-218 local pressure mismatch persists. |
| R17-04 | Interpretation boundary | CLOSED_FOR_PILOT | Four BBB_BHF2 examples only; no core-family generalization, full-cohort candidate, TOV run, mode calculation or EOS writes. The joint-q objective is not promoted as a physically preferred reconstruction. |

### R17 next gate

R18 is a source/matching localization audit of the 447 raw pressure-secant decreases. Stratify exact lower/upper source rows and density, then join to matching metadata and source phase/composition records where those identities are available. Resolve the 234 common low-density events separately from higher-density events and inspect the additional concentration under the smooth `maxwell` bridge label (177/447). Preserve byte and semantic identity across raw CompOSE, normalized matched, and projected solver tables.

R17 report: `docs/R17_JOINT_Q_RECONSTRUCTION_PILOT_20261110.md`. R16 follow-on matched-pressure TOV pilot: `docs/R16_MINIMAL_REPAIR_MATCHED_PRESSURE_TOV_PILOT_20261110.md`. It covered only three pairs × six methods × eight cutoffs (144 integrations) and does not replace or generalize the frozen R15 1,872-case projected-EOS cohort.

## R16 follow-on: minimal Hermite repair matched-pressure TOV pilot (2026-11-10)

| ID | Node | Status | Evidence / interpretation |
|---|---|---|---|
| R16-06 | Three-pair × six-method × eight-cutoff matched-pressure TOV pilot | PASS_144_OF_144 | Actions [42752885366](https://github.com/cosmosapjw-quantum/NS_Cowling/actions/runs/42752885366): all cases `ok`; each (P_c) is from the frozen summary and each absolute (P_{cut}) exactly equals its R15 case comparator; 18/18 derived EOS hashes, 144/144 profile hashes/row counts verified; source and projected parents unchanged. |
| R16-07 | Closure-response comparison | PASS_DESCRIPTIVE / NOT_OUTER_CRUST_ONLY | Mean ((\Delta M/M,\Delta r/r)) versus R15: GPPVA_FSU2×BBB_BHF2 ((-0.263900\%,-0.335693\%)); SPG_M2×BBB_BHF2 ((-0.256384\%,-0.335217\%)); GPPVA_FSU2×GM_GM1 ((-0.006094\%,-0.000610\%)). The response is nearly cutoff-row independent and strongly core-conditioned. |
| R16-08 | Pressure-closure attribution | PASS_DIAGNOSTIC / GLOBAL_EOS_CLOSURE | q-linear projection reintegrates every cell; minimal repair preserves source pressure increments in cells already admitted and only repairs rejected cells. Representative central-pressure (P,epsilon) differences show the two closures can diverge in the interior. Do not interpret the TOV response as a low-density-only correction. |

### R16 follow-on interpretation and next gate

The TOV comparison holds the frozen (P_c) and absolute (P_{cut}) fixed for each paired case. The source-row index is only a density marker because the repaired pressure at that row is not generally equal to the projected table's cutoff pressure. The reported outputs remain internal isobars, not (P=0) stars or physical crust thickness/mass.

This is a 144-case pilot, not an authorization to replace or rerun the complete 234-table cohort. The difference is a global pressure-closure response: the q-linear projector changes pressure increments even in cells whose original Hermite interpolation was already admissible, whereas minimal repair preserves those source increments. A source-backed rationale is still required before preferring either closure.

R18 remains the next gate: localize the 447 raw pressure-secant decreases by exact source row/density, matching bridge metadata, and available source phase/composition provenance. Preserve raw CompOSE package, normalized matched source, q-linear projected solver input, and minimal-repair derived EOS as separate identities.

Full report: `docs/R16_MINIMAL_REPAIR_MATCHED_PRESSURE_TOV_PILOT_20261110.md`. The original R15 1,872-case projected-EOS diagnostic remains frozen and unchanged.

## R18 source and matching localization (2026-12-12)

| ID | Check | Outcome |
|---|---|---|
| R18-01 | Frozen R16 input and ledger identity | 234 normalized and 234 projected hashes matched. The regenerated violations CSV matches the published SHA-256. |
| R18-02 | Source and composition joins | 447/447 events mapped to matched rows. Matched composition is present for 160 and unavailable for 287. |
| R18-03 | Crust mechanism | 324 events reduce to 18 distinct parent triplets. A parent-Q3 control separates 252 sign reversals from 72 pre-existing decreases. |
| R18-04 | Smooth bridge mechanism | 123/123 locations reproduced. Piecewise integration of the primitive leaves zero internal decreases in the replay. |
| R18-05 | Independent count | Exact decimal cross-products on 109,542 triples give 447 matched and normalized decreases at identical locations and zero projected decreases. |

[Report and limitations](R18_SOURCE_MATCHING_LOCALIZATION_20261212.md) · [Machine-readable summary](../data/r18_localization/summary.json) · [Event ledger](../data/r18_localization/events.csv)

**Next decision.** Before any propagation, compare proposed changes against the frozen baseline on a bounded set with the pressure, chemical-potential and density changes declared in advance. A smooth-bridge integration change cannot resolve the 324 crust events. A source-backed choice of thermodynamic coordinates and a demonstrated fidelity advantage remain open. No replacement EOS or propagation has been approved. MD-31/32, radial stability and complete-star modes retain their separate prerequisites.
