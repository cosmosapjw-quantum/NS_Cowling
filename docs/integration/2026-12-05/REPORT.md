# Main-branch integration report — 2026-12-05

## Status and scope

The integrated history includes every inventoried branch/PR head, full-GR
development, RKTE reaction and neutrino transport, and the independent NS_URCA
benchmark from the attachment. The local acceptance record is
[VERIFICATION.json](../../../artifacts/integration/20261205/VERIFICATION.json),
with source fingerprints, failed diagnostics and post-repair evidence.

The history import and first CI repair were delivered by normal fast-forward
pushes. This revision records the subsequent unified-CI fixes and their local
replay. The containing `main` commit, its GitHub Actions runs and the PR pages
are the authority for final remote delivery and complete-suite status. Local
focused checks are explicitly distinguished from whole-suite execution.

New research is paused. This work combines existing code, resolves implementation
conflicts and replays existing tests. It does not certify a new full-GR–RKTE
dynamical closure, finite-rate full-GR stellar eigenproblem, or rapidly rotating
physical eigenpole. G21 remains `PARTIAL_SCOPED`, G23 remains
`BLOCKED_DEPENDENCY`, and the formal next DAG node remains null.

## History coverage

| Item | Recorded identity or count |
|---|---|
| Remote main before integration | `546435b5bb2687283fea165357f0a01b3b662532` |
| Local/fetched refs inventoried | 221 |
| Distinct inventoried head commits | 147 |
| Maximal heads merged | 17 |
| Local merged-history commit | `f6d390af783c763f85fec682c2f60daa321c8bdd` |
| Inventoried refs missing from that ancestry | 0 |
| GitHub branch snapshot | 144 branches |
| Original PR snapshot | 22 originally open PR heads; all included by ancestry |

The maximal heads cover the other inventoried commits by ancestry. Histories are
preserved even when a conflicting implementation is superseded. The compact
GitHub record retains PR number, title, draft flag, head ref/SHA and base. The
original saved inventory omitted PR state, so null means “not recorded”.

Exact evidence:
[refs](../../../artifacts/integration/20261205/inventory/refs_before.json),
[maximal heads](../../../artifacts/integration/20261205/inventory/maximal_heads.json),
[merge history](../../../artifacts/integration/20261205/inventory/merge_history.jsonl),
[ancestry check](../../../artifacts/integration/20261205/inventory/ancestry_after_merges.json),
[GitHub inventory](../../../artifacts/integration/20261205/inventory/github_inventory_before.compact.json).

## Components and conflict decisions

Canonical sources remain under `python_frontend/compose_eos`,
`compose_cowling`, `compose_modes`, `fortran_eos`, `fortran_modes` and
`oscillation_source`. They include the production/native cache architecture,
source-exact Cowling work, reconstructed EOS/matching, independent TOV/Cowling
verification, Maxwell/interface audits and full-GR development through
`69da77d85c3791554d1e9ac7d934e2a59aa53f55`. RKTE Internal15 comes from
`14cd0251a39669d39ebb8287e8a1aaf162f6cedf`; AngularNC comes from
`9722ccc275c8565577097db164d608e953b51f71`.

| Conflict | Adopted behavior |
|---|---|
| Maxwell guards | Keep the current Python phase/source contract, endpoint handling, root residual gate and run/resume API. Add native one-sided phase checks, overflow-safe rescaling and negative controls. |
| EOS build/cache | Keep the modern source/compiler/library identity cache. Incorporate three additional EOS executables and primary/NV modules; verify five EOS artifacts and OpenMP/libgomp identity. |
| C18 overlap | Keep stable overlap together with the later C19 continuity-matched duplicate rule and N07 kinetic product; preserve earlier history and correction notes. |
| Composition convention | Keep `Yh = Abar * Y_I` as a baryon fraction, sparse presence masks and the inverse writer; earlier direct group-fraction semantics stay historical. |
| Maxwell audit notes | Retain later LA10/LA11 work, local receipts and the 42-versus-43 evidence correction. |
| Outer-crust pilot | Retain production caching and pressure-based defaults; include optional `pc_bracket_pa`/`r_limit_m` and separate v5 APIs. |
| Earlier cloud CSS | Keep M10 serialization, the current parser and phase-aware CSS/matching contracts. Preserve the incompatible earlier assembler/API patch in `research/historical/cloud_css`. |
| Earlier cloud parity | Keep interval-aware pressure-work quadrature, phase-explicit CSS and source Euler gates. Preserve older frozen tests/deltas in `research/historical/cloud_frozen_parity`. |

The merge history records failed attempts and resolution decisions. Historical
alternatives do not become another editable canonical implementation.

## Attachment and current execution identity

The attachment `RKTE_NS_COWLING_2026.12.5.zip` contains 18,498,094 bytes,
SHA-256
`fd2258bfd38f99e82b81d03bb6196d6d8555ee434c5fe1fc9b35d6bd45eedf3f`.
All 2,667 payload files matched the original size/hash manifest. The outer
`src/compose_*` copies duplicate 151 canonical Python files and were not
imported as another source tree.

The import adds ten original `legacy_ns_urca` files, three exact
`package_inputs` fixtures, the bounded driver, installed-API example and
247 historical campaign snapshots. Original wrappers, manifests, source
validation and upstream alternatives are retained under
[attachment_original](../../../artifacts/integration/20261205/attachment_original/README.md).
Its [IMPORT_MAP.json](../../../artifacts/integration/20261205/attachment_original/IMPORT_MAP.json)
records 323 archive-to-repository mappings: 319 exact copies and four
merged/adapted files.

Eleven portable source-resolution patches were applied as context patches,
preserving newer matching/generation changes and correct stellar backend labels.
The provenance helper reports actual Git HEAD, tree and dirty state, plus a
fingerprint of explicitly scoped current source bytes. Non-Git exports report
null execution commit/tree. The attachment's earlier parent commits are
historical metadata, never the current execution identity.

Legacy NS_URCA remains an independent C++ analytic benchmark. Full-GR retains
`exp(-i omega t)`; legacy NS_URCA retains `exp(+i omega t)`. Repository
integration does not silently identify their damping signs, units or closure
assumptions.

## Frozen full-GR baseline versus integrated source

The G00 baseline remains at `c78870f9127ef657a88f54751b6887bf5d3a5558`,
tree `7bb1f7adbc0e3e8a8bf168a54df9b8781172e764`. The original PLAN,
baseline JSON and epoch validator were not refreshed to pretend the integrated
runtime reproduces historical bytes.

The ten planned source files still match. Thirteen of the 98 historical runtime
files differ through source portability, merged native-build/EOS interfaces and
backend reporting; the [drift inspection](../../../artifacts/integration/20261205/diagnostics/full_gr_baseline_drift_inspection.json)
records old/current hashes. Current integration identity is verified separately.

G00 tests verify historical Git objects with `live=False` and require all
three original production receipt files to retain their bytes. A controlled
positive/negative test confirms strict `live=True` still rejects a changed
runtime hash. The epoch validator itself is unchanged.

The default validator also checks the historical G26 `pyproject.toml` hash,
so both default and `--live` validation are historical-byte checks and reject
this integrated source for different recorded byte-identity reasons. They are
not current regression commands. In a temporary detached checkout at the exact
full-GR head `69da77d85c3791554d1e9ac7d934e2a59aa53f55`, tree
`d9a4d76557251c6b290a091fa88469c713b0a489`, the unchanged default validator
and `--next` both exited 0; `--next` returned `None`. That temporary worktree
was removed normally. The [historical epoch receipt](../../../artifacts/integration/20261205/repairs/epoch_historical_validation/receipt.json)
records this replay without changing the epoch claims.

The integrated full-GR regression instead compiled all 22 native source files
and executed 413 tests with validated existing G22 packets and zero skips.
Prior `FAILED_STRICT_MIGRATION` and `BLOCKED_LICENSE_CLEARANCE` dispositions
remain unchanged.

## Integration repairs and their contracts

The first complete qualified frontend replay executed 2,609 tests:
2,581 passed, 19 failed and nine optional raw-CompOSE fixture tests skipped.
Its complete failed result remains in
[the qualified pre-repair receipt](../../../artifacts/integration/20261205/qualified_before_repairs/frontend/receipt.json).
The failed checks are not counted as final passes.

The concrete integration repairs are:

- **Internal axis fidelity:** Python and native I/O now share optional versioned
  `axis_values` metadata. Full coordinate metadata does not fabricate tensor
  cells from a selected slice. Complete tensor coverage, selected cell,
  composition masks, source labels and multi-extra quantities are checked;
  malformed or duplicate coordinates are rejected. The external CompOSE reader
  and writer bodies remain unchanged. See [the format contract](INTERNAL_AXIS_FORMAT.md).
- **Executable dispatch:** adding five native EOS outputs made the old
  “last returned path” rule select `nv_profile_verify`. The generator wrapper
  now requires exactly one executable named `compose_eos_generate`, preserves
  arguments containing spaces, and propagates build-helper failures.
- **Cowling orchestration:** the 43-line spectrum body from outer-crust parent
  `446db5565a293e1adc4d2c7c2aa2a2d447e3d942` is restored with its original
  numerical tolerances. Missing `hashlib`, `shutil` and `project_root` imports
  for the retained v5 path are restored. The current qualified production
  compiler/cache implementation remains in place.
- **Frozen v5 compilation metadata:** the original 4,005-byte manifest is
  restored from the same parent, SHA-256
  `74412dc6c36d13e0ef78a256c0f731066e2518f45edd40295c41884bc14aaece`.
  All 35 modules and its application resolve. Of those 36 sources, 35 retain
  the parent's exact bytes; `ns_units.f90` retains the later additive
  production conversion API. All 36 sources compiled and linked in an isolated
  build using 37 successful compiler/link commands; no new v5 physics campaign
  was run.
- **Historical sharp-interface fixtures:** N02 changed the default to a native
  source object and a different phase grid. Three older numerical fixtures now
  explicitly select the retained `python_reference` configuration. Their
  original frequency tolerances and `1e-5` physical rejection gates are
  unchanged. The hybrid fault-injection test now raises inside the active
  native coefficient callback, after N05 preflight, and verifies both error
  transport and callback cleanup. Production defaults remain unchanged.
- **Test compatibility:** duplicate test-module names were made unique;
  the historical TOV fixtures now use their exact existing canonical path;
  native cache tests exercise the actual qualified build helper. EOS04 asserts
  retained categorical phase IDs and explicit CSS sides, while distinguishing
  a phase-only composition file from unavailable particle abundances.

None of these repairs changes EOS equations, physical admission thresholds,
conversion laws, or research claims. Final post-repair results and the complete
source fingerprint are recorded in `VERIFICATION.json`.

## Observed verification

| Check | Actual local result |
|---|---|
| Complete qualified frontend before repairs | 2,581 passed, 19 failed, nine optional raw-input skips |
| First local repair replay and freshly built install artifacts | 163 passed, 3 explicit optional raw-input skips, zero failures/errors |
| Formerly failing cases | All 19 executed and passed in the final local replay |
| Full-GR component with existing G22 packets | 413 passed, zero skips |
| RKTE component | 68 passed, three historical-output lookups deselected, zero skips |
| NS_URCA finite benchmark | 1,284 checks passed |
| Native Maxwell | 12 + 35 + 79 checks passed |
| Post-repair complementary EOS checks | Eight native programs, four matching programs, six theory tests and 142 legacy generator tests passed |
| Restored v5 source | 35 modules and one application compiled and linked; 37 commands exited zero |
| Current and legacy checksum manifests | 16,863 and 439 entries verified |

The final local replay runs complete affected M10/E390 and sharp modules,
serialization/build/fixture regressions, restored solver calls, dispatch controls,
attachment identity and new wheel/sdist install checks. Its source fingerprint
was unchanged during and after execution. The [receipt](../../../artifacts/integration/20261205/final_local/receipt.json)
contains exact commands, versions, exit codes, JUnit records and current source
hashes. It does not claim a second full post-repair frontend run locally.
The complete current-tree check runs in `unified-main.yml` at the delivered
commit, alongside complementary native EOS and Maxwell workflows.

The nine optional raw-CompOSE checks are individually named in the runner's
allowlist. Final focused replay includes three of them; they remain skips,
not passes. In CI, six external G22 packet checks may additionally skip because
that local packet collection is not distributed. RKTE fixture skips are forbidden.

Earlier failures are retained. Initial full-GR failures included 80 incompatible
`pytest.approx(None, ...)` comparisons and one historical/current baseline
confusion. The corrected tests preserve unresolved null values, numeric
thresholds and strict historical-byte rejection. Initial environment failures
used unqualified numerical package versions or missing build fixtures; the
qualified replay and subsequent repairs are recorded separately. Native
TOV-Love link dependencies were restored in CI without changing physics code.

The [evidence index](../../../artifacts/integration/20261205/EVIDENCE_INDEX.json)
links original and final snapshots without overwriting their results. The
original dirty checkout retained its branch, HEAD, exact status and all 23
modified tracked-file hashes at the final pre-push preservation check.

## CI and checksum continuity

`unified-main.yml` covers integration regressions. Complementary native EOS CI
keeps eight direct Fortran tests, matching counterexamples, isolated legacy
generator tests and both checksum gates. It uses Python 3.12.3 and pinned NumPy 2.4.2 / SciPy 1.17.0 integration
dependencies; explicit `PYTHONPATH` selects the legacy package without
installing it over the current API.

Routine CI no longer launches five-core regeneration, the full census or E390
data-generation campaigns. Their exact former workflow is preserved in
[historical EOS CI](../../../research/historical/eos_ci/README.md). Research
campaign replay requires a separate explicit request or deliberate historical
replay.

The original root checksum manifest is preserved byte-for-byte as
`research/historical/eos_ci/SHA256SUMS_v4.pre_unification_20261205.txt`:
16,863 entries, 2,681,527 bytes, SHA-256
`7274f38f73dbe111ef908d1ecb02b91282bd49fb29aadb50b32f576a37c9da9d`.
The first source integration preserved exactly that path set and refreshed 33
entries for the integrated bytes. Both checksum commands exited zero at that
stage. Subsequent CI repairs are recorded below; the historical snapshot
remains byte-identical.

## Remote integration and CI follow-up

The first normal push delivered commit
`97a0aaf79cd0647feb0333244c52a9912171faee`, tree
`794244d293d7590be42881cc3f33783b2530e0c2`. GitHub marked PRs #1 and #16
merged automatically. The other 20 originally open PRs targeted older development
branches. Their exact heads were already ancestors of main; GitHub refused
retargeting with HTTP 422 because no new commits remained. They were closed
after integration, not represented as GitHub `merged` states. No open PR remained
and no PR head changed. The [remote receipt](../../../artifacts/integration/20261205/remote/first_main_delivery_and_prs.json)
records each disposition; previously closed #8 also has its head in main.

The first native EOS CI completed successfully. Maxwell CI passed its 126 native
checks and eight Python reference tests, then its plain `fpm run` rebuilt with
default flags and rejected a long Fortran line. The follow-up gives all four
run sites the same compiler and runtime-check flags as the successful test/build
steps. YAML and all nine shell blocks were checked. Physics sources, solver
parameters, numerical thresholds and the 1,368-file local execution fingerprint
remain unchanged. Current full-suite and repaired Maxwell results are available
in GitHub Actions for the latest main commit; the original failure is retained.

## Unified CI failure and bounded repairs

At `00a15610fa4126c0f8d548dc51b487cbc87ad6b3`, both native EOS and Maxwell
workflows completed successfully. Unified CI completed the other components
(full-GR 407 passed with six declared G22 skips, RKTE 68 passed with three
historical-output deselections, NS_URCA 1,284 checks, and native Maxwell
12 + 35 + 79 checks) but its frontend reported 2,625 passed, 12 failed and nine
declared raw-input skips. The [original downloaded artifact](../../../artifacts/integration/20261205/remote/00a15610_unified_failure/receipt.json),
JUnit failures and logs are retained without changing their status.

The twelve failures have the following bounded repairs:

| Failure | Repair and preserved contract |
|---|---|
| Four native admission tests | Serialize valid axes, then corrupt the native input. Assert the actual earlier native-axis rejection and absence of output; Python preflight is no longer mistaken for native execution. |
| Two origin-catalog tests | Read the exact historical NUDA wheel from a repository-relative, SHA-locked data path. All 23 source records and existing blocked/readiness classifications are unchanged. The wheel is read as ZIP data, without installation or execution; its original license and metadata remain intact. |
| BBP source check | Install `poppler-utils`, which provides the required `pdftotext` executable. |
| Gibbs derivative check | Use the returned density separation in the secant and check both returned coordinates against the requested densities. All original spacings and accuracy thresholds remain unchanged. |
| Three native/reference source checks | Use scalar `math.exp` for the reference and oracle h-to-mu coordinate. Keep knot arrays, nextafter probes, side rules, native equations and `2e-10` limits. |
| B13 raw diagnostic check | Keep the attempted near-2314 Hz root and its actual status. A numerically unresolved candidate retains a finite trial, null accepted-frequency fields and a reason; public p1 remains null and unpromoted. |

A downward one-ULP exp perturbation reproduces the three CI cs-squared errors
exactly: `1.2294645398683282e-8`, `8.866133414858056e-9` and
`3.7107474314699476e-8`. The original source fails all three injected controls;
the corrected source passes them without relaxing tolerance. The original CI
did not record its exact NumPy dispatch, so the runtime implementation that
produced the last-bit difference remains unobserved. The runner now records
exp/log dispatch without forcing it. B13's original remote rejection reason
was also not retained; four pre-existing unresolved N06 records independently
confirm that the revised assertion preserves the documented R10/N07 contract.

The actual integrated-source replay executed **126 passing tests, 0 skips and zero failures/errors** across all six previously failing modules and the affected scalar-reference consumers. All twelve former CI failures executed and passed. The 1369-file scoped source/input fingerprint was unchanged during the run, including the sealed NUDA archive. The [local receipt](../../../artifacts/integration/20261205/ci_followup_local/receipt.json) records the exact commands, environment, source identities and case comparison. These focused results do not predict the complete post-push CI outcome; GitHub Actions at the containing main commit records that result.

After these repairs, both checksum commands passed with the original 16,863/439 path sets. The active root manifest has 35 entries refreshed relative to the preserved original; the latest exact delta is in [the checksum receipt](../../../artifacts/integration/20261205/checksums/after_unified_ci_repairs.json). No new physical mode, closure or research-node completion is claimed.
