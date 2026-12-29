# NS_Cowling: unified research source

The 2026-12-05 integration brings the EOS/Cowling development branches, full-GR
branch, RKTE reaction and neutrino-transport code, and the attached NS_URCA sources
into one `main` history. The integration record is
[docs/integration/2026-12-05/REPORT.md](docs/integration/2026-12-05/REPORT.md).
Source integration preserves each component's physical scope and acceptance gates;
it does not establish a coupled full-GR–RKTE–NS_URCA dynamical model.

## Mode identification and numerical checks

- [Which modes resolve a radial change in reaction rates?](docs/production/MODAL_KERNEL.md) derives the work and frequency-shift kernels, tests a near-degenerate pair against g4 and g5, and checks transfer to outgoing GR.
- [What does a fifth radiating g mode add?](docs/production/GR_CONDITIONAL.md) derives the discrete GR sensitivity, bounds the g5 decay split at fixed lower modes and tests how the answer changes with frequency precision.
- [Can one radial reaction law hide from the lower modes of several stars?](docs/production/GR_FAMILY.md) tests three central densities, separates the frequency and damping constraints, and includes a resumable GR driver.
- [Three g-mode decay rates on a fixed SFHo equilibrium](docs/production/JOINED_RESPONSE.md) tests the opt-in `sfho-joined` composition law, a matched one-rate control and transfer of Cowling weights to full GR.
- [Coupled npeμ response and exact single-channel reduction](docs/production/MULTICOMPONENT.md) derives the inverse sound-speed poles and checks nine earlier cold npe frequencies.
- [Two-current radiating modes](docs/production/MUON_GR.md) compares local g2 and g1 solutions on the fixed-entropy SFHo star.
- [Finite-rate SFHo calculations](docs/production/FINITE_REACTIONS.md) cover complex Cowling continuation, a damping work integral and two local radiating GR poles with modified Urca.
- [Same-star Cowling and full GR](docs/production/SAME_STAR.md) compares frozen and equilibrated polar oscillations on a common cold model.
- [Signed orders and continuation](docs/production/SIGNED_ORDERS_20261226.md) includes the SFHo CLI, the two 49-star sequences and pressure cross-checks.
- [Cold npe model](docs/production/FROZEN_EOS.md) describes the pinned input slices, thermodynamic derivatives and missing composition physics.
- [Material refinement](docs/production/MATERIAL_REFINEMENT.md) compares seven rotation, elasticity and superfluid calculations across resolutions.
- [Radiative pole checks](docs/production/RADIATIVE_CHECK.md) gives local estimates and damping sensitivity in three full-GR disks.

See [mode calculations and reproducible benchmarks](docs/production/MODE_SUPPORT_20261226.md)
for the finite-window Cowling CLI, stratified stars, radial overtones,
rotation, elastic and superfluid sectors, and the limits of mode identification.

## Components and scope

| Component | Active source | Scope and authority |
|---|---|---|
| EOS generation and matching | `fortran_eos/`, `python_frontend/compose_eos/` | Native Fortran production path; original-model fidelity and continuous full-crust coverage remain separately qualified. |
| Relativistic Cowling | `oscillation_source/`, `python_frontend/compose_cowling/` | Scoped production-v1 TOV/Cowling path, sharp-interface contracts, native and independent reference checks. |
| Full GR | `fortran_modes/`, `python_frontend/compose_modes/` | [Specification](docs/full_gr/SPEC.md), [claims](docs/full_gr/SPHERICAL_RELEASE_CLAIMS.md) and epoch DAG govern use. G21 remains `PARTIAL_SCOPED`; G23 remains `BLOCKED_DEPENDENCY`. |
| RKTE reactions and neutrino transport | `python_frontend/compose_eos/rkte_*.py`, `validation/rkte_internal*/`, `campaigns/` | Source-locked finite-domain response/transport checks through Internal15 and AngularNC; saved campaign outputs remain historical evidence. |
| NS_URCA | `legacy_ns_urca/` | Preserved standalone C++/Python cold HHJ npeμ radial reaction model; [original scope](legacy_ns_urca/README.md). |

The current packages have one canonical source tree under `python_frontend/`.
`eos_generator/compose_eos_pkg/` is a separate historical differential reference.
Superseded cloud CSS and frozen-parity implementations and their original tests are
preserved under `research/historical/`, with pinned source commits and replay notes.
They do not override the current phase-aware matching contracts.

## Install and reproduce integration checks

The closed production-v1 contract requires Linux x86_64, Python 3.12.3,
NumPy 2.4.2, SciPy 1.17.0 and GNU Fortran 13.3. The `integration` extra pins
the two numerical Python packages, and CI uses Ubuntu 24.04/Python 3.12.3.
A C++17 compiler, Make, BLAS and LAPACK are also required. From a
fresh checkout:

```bash
python -m venv .venv
. .venv/bin/activate
python -m pip install -e '.[integration]'
python scripts/run_unified_regression.py --suite all --output build/unified
```

The runner builds the native kernels, supplies the attached source-locked RKTE
fixtures, and records commands, exit codes, versions, source hashes and JUnit
results. Individual suites are `frontend`, `full-gr`, `rkte`, `legacy` and
`native-maxwell`. The `legacy` suite allocates a new `legacy-N` subdirectory on each repeated
run so previous numerical results cannot be reused.

The full-GR suite reports six explicit skips when optional external G22 source
packets are absent. Set `G22_PACKET_ROOT` to an existing validated packet collection
to run those checks. RKTE fixture-dependent checks must execute; three tests that
only inspect absent historical campaign outputs are explicitly deselected.
These distinctions are recorded in each run's `receipt.json`.

`unified-main.yml` runs these integration suites. The complementary
`fortran-eos-ci.yml` runs native EOS, matching and legacy-generator regressions.
Older large model-generation and census commands are preserved as historical
workflows; this integration does not start a new research campaign.

`python package_driver.py check api` reports current Git HEAD/tree/dirty state and
an execution-source fingerprint. The attached ZIP's earlier component heads are
reported separately as historical provenance. A source export without Git does
not claim those older heads as its execution commit.

The frozen full-GR epoch validator checks historical source bytes, including the
G26 packaging hash. Replay it at the pinned full-GR head documented in the
[integration report](docs/integration/2026-12-05/REPORT.md); its default and
`--live` modes are not acceptance commands for the merged tree. Use the unified
runner for current-source regressions. The original epoch claims remain unchanged.

## EOS/Cowling background

See [staged native artifacts and B11/B13 local pressure-mode continuation](docs/production/STORAGE_AND_CONTINUATION_20261226.md) for repeatable runs and the evidence behind the updated local assignments.

## Scoped production-v1 research solver

The finite production epoch is documented in [RESEARCH_SOLVER_USER_GUIDE](docs/production/RESEARCH_SOLVER_USER_GUIDE.md), [RELEASE_CLAIMS_AND_LIMITS](docs/production/RELEASE_CLAIMS_AND_LIMITS.md) and [REPRODUCE_RELEASE](docs/production/REPRODUCE_RELEASE.md). The versioned `compose-cowling run/resume` interface uses explicit source identity, finite cutoff, ideal one-jump conversion law and fail-closed mode identity. See [N13 final decision](artifacts/production/N13/release_manifest.json) for the actual qualification and separate historical compatibility disposition. The local candidate is not a public package release; no new redistribution rights are asserted. Earlier EOS390/generation and legacy release workflows below remain separate.

The default numerical path is Fortran. The Python frontend exposes CompOSE reading/writing, EOS thermodynamic verification, normalized EOS export, TOV solves and relativistic Cowling f/p1 calculations. See docs/FORTRAN_PYTHON_FRONTEND_V4.md and docs/FORTRAN_EOS_FEATURE_PARITY.md.

The 2026-11-23 EOS generator and matching re-audit, expanded all-source campaign, numerical scope, and delivery instructions are documented in [the current audit report](docs/EOS_REAUDIT_ALL_PAIRS_20261123.md). Earlier native generation work is documented in [the 2026-11-17 research report](docs/research_matching_20261117/REPORT_KO.md), [the 18-model closure matrix](data/research_matching_20261117/generator/RETAINED_COHORT_MATRIX.json), and [reproduction and handoff instructions](docs/research_matching_20261117/HANDOFF_KO.md). Production model evaluation, minimization and matching run in Fortran; Python validates requests, transports data and decodes reports. Independent research oracles and the legacy Python implementation remain explicitly separate. Original-source fidelity, independent physical validation, numerical support and CompOSE comparison are separate judgments; exact CompOSE agreement is not an unconditional pass criterion.

For installation and the integrated regression entry point, use the commands above.

Native EOS executable:

    bash fortran_eos/build.sh build/compose_eos_fortran
    build/compose_eos_fortran/compose_eos_fortran read path/to/compose path/to/internal
    build/compose_eos_fortran/compose_eos_fortran verify path/to/compose report.json

Source-checkout EOS generation (fresh output directories):

    PYTHONPATH=python_frontend python3 -m compose_eos.cli generators
    PYTHONPATH=python_frontend python3 -m compose_eos.cli generate GM_GM1 build/gm1_run --points 161
    PYTHONPATH=python_frontend python3 -m compose_eos.cli generate SPG_M1 build/spg_m1_run --points 257 --variant AME2408_candidate
    PYTHONPATH=python_frontend python3 -m compose_eos.cli generate SPG_M5 build/spg_m5_inferred --points 129 --variant public_composition_inferred_20261116

The 29 catalog entries include five core models, five SPG candidate inner-crust models, eight GPPVA spatial-TF models and eleven primary, original or reconstructed crust routes. TF generation requires explicit density and radial-resolution grids. Generation success is limited to requested rows and their native output verification; it does not certify original SPG calibration, a global minimum, a complete joined crust, or arbitrary interpolation across phase boundaries. Density-dependent physical support and composition availability accompany the outputs. The conditional inferred SPG variant uses a versioned public-composition reconstruction; the default remains AME2408_candidate, and neither variant asserts the missing original calibration. Explicit unsupported phase/segment boundaries are enforced when matching. The overall original-model fidelity and continuous full-crust goal remains **PARTIALLY_COMPLETE**.

### Audit and query a generated cold core

    compose-eos interpolate-core build/gm1_run
    compose-eos interpolate-core build/gm1_run --density 0.16 0.32 --side right

The Python equivalent is `from compose_eos import interpolate_core` followed by
`interpolate_core("build/gm1_run", density=[0.16, 0.32])`. Use `mu=[...]` for
chemical potentials in MeV. A request without points returns a cell audit.
Inspect `coverage`, `counts` and `native_consistency` separately. An excluded
cell rejects the entire query batch. The [derivation, scope, error tables and
reproduction commands](docs/production/EOS_INTERPOLATION.md) cover the five
native core models, the direct pressure-table provider and multi-axis cell identity.

Python API:

    from compose_eos import read_compose, write_compose, check_consistency
    from compose_cowling import solve_tov_star, solve_tov_sequence, solve_cowling_spectrum

The legacy Python implementation in eos_generator/compose_eos_pkg/ is preserved as a read-only characterization and differential reference; it is not a production calculation path. Production EOS generation, thermodynamic conversion, matching and physical verification run in Fortran. Python handles requests, file transport, native invocation, report aggregation and presentation. The nine canonical matching methods and their exact contracts are described in [the current matching specification](docs/FORTRAN_EOS_CRUST_CORE_MATCHING_V1.md). The native API includes a genuine sharp Maxwell transition; it does not route that name to the historical zero-jump pressure plateau. Matching views preserve physical columns and phase labels, and any removal of auxiliary columns or abundances is explicit and recorded. No abundances are fabricated.

The `compose_cowling` stellar solver is nonrotating, spherical, perfect-fluid ell=2 polar modes in the relativistic Cowling approximation, with cold barotropic perturbations and a finite positive pressure surface cutoff. It is not a full-GR metric-perturbation calculation and does not compute gravitational-wave damping.


## Native crust-core matching

The current `match_crust_core` API exposes seven continuous methods (`cubic_F`, `quintic_F`, `cubic_P`, `quintic_P`, `first_law_constrained_hermite_pressure_bridge`, `causal_moment` and `capped_moment`) and a `css` construction with a crust-side density jump. The separate sharp-Maxwell native kernel solves equality of pressure and chemical potential with a nonzero density jump; the generic `match_crust_core(method="maxwell")` entry currently rejects that request, so it must not be used as a shortcut to the sharp-interface path. The old Python pressure-plateau alias remains confined to the legacy package.

[Causal moment matching](docs/production/CAUSAL_MOMENT_MATCHING.md) integrates a positive profile for the derivative of `n_B / mu_E` with two prescribed moments. It matches both one-sided sound speeds. The default remains `quintic_P`. Specify a physically justified `density_window_fm3=(lo, hi)` to constrain both source endpoints. Set `require_causal_cells=True` to veto unresolved or violating assembled cells. Always inspect `info["diagnostic_only"]` and the source support. The [2026-12-12 public comparison](data/causal_moment_20261212/) includes unsuccessful trials, CompOSE replays and a separate test of sound-speed peaks.

[Peak-bounded matching and stellar sensitivities](docs/production/MATCHING_RESOLUTION_20261221.md) describes the opt-in `capped_moment` method. It bounds the maximum of `dP/dε` on the analytic bridge within 1% of the sharp infimum for its selected endpoints. Check the [attainment theorem](docs/production/MATCHING_PEAK_THEOREM.md) before interpreting a fitted profile. Neither the peak bound nor a successful match determines the microscopic transition density. Five provider-specific transition brackets and fixed-mass comparisons are available in the [validation data](data/capped_moment_20261221/).

The 2026-11-23 matcher retries rejected construction windows and exhausts the supplied eligible endpoint grid before declaring that search unsuccessful. Polynomial pieces are checked at their floating-point extrema; the first-law pressure bridge uses its analytic interval certificate as well as diagnostic samples. These are floating-point certificates, not rigorous interval-arithmetic proofs. Retained source domains and serialized outputs receive separate checks. Failed construction, unsupported multiple coexistence roots, missing source inputs, and post-construction admission failures remain distinct outcomes.

## Native first-order Maxwell transition

The native Maxwell kernel constructs coexistence between two locally neutral cold branches with one conserved baryon charge. Its thermodynamic input contract excludes abundance columns and nonzero Nadd; copied matching views may explicitly project these columns while retaining the original source files and phase labels. The CompOSE writer preserves phase-only sidecars (`Npairs=0`, `Nquad=0`). Each admitted campaign output is checked again after writing and reading CompOSE, including independent interface admission. A selected source endpoint chain is not a certification of a zero-pressure surface, every possible interpolation, a global nuclear ground state, or a stable stellar sequence. Finite phase-component matches are listed separately from selected-source endpoint chains. See [the physical audit](docs/EOS_PHYSICS_SOURCE_AUDIT_20261123.md) and [the current campaign report](docs/EOS_REAUDIT_ALL_PAIRS_20261123.md).

## Native master-function reconstruction v1

    from compose_eos import reconstruct_master
    rebuilt, report = reconstruct_master(
        eos, smooth=True, smooth_sigma=0.05,
        fix_dissolution=True, dissolution_tol=0.015,
        recompute_extra_cs2=False, return_report=True,
    )

The Fortran path defines \(F=f/n_B\) on \(x=\ln n_B\) and derives \(Q_1=F'\), \(\mu_H=F+Q_1=d\epsilon/dn_B\), \(P=n_BQ_1\), and \(\epsilon=n_BF\) from the same interpolant. The outer-crust bridge is now checked over the complete represented polynomial interval using stationary-point isolation; the former fixed mesh has been removed. The native input contract additionally enforces cold Q6=Q7 and rowwise charge-aware CompOSE Q3/Euler closure, including the Il=0 charge-potential convention; the barotropic sound-speed denominator remains mu_H=d epsilon/dn_B. Composition-free inputs do not receive fabricated particle fractions. See [the self-contained derivation and limits](docs/FORTRAN_EOS_MASTER_RECONSTRUCTION_V1.md) and [the bounded adversarial audit](docs/ADVERSARIAL_AUDIT_MASTER_RECONSTRUCTION_20261108.md).


## v4 physical and verification guide

See [the self-contained Fortran physics guide](docs/NS_COWLING_PHYSICS_AND_CODE_GUIDE_V4.md), [the final adversarial audit](docs/ADVERSARIAL_AUDIT_V4_FINAL_20261108.md) and [the machine-readable trace](docs/ADVERSARIAL_AUDIT_TRACE_V4_20261108.json).


## Verified v4 Fortran snapshot

Verified code head: \`1dbb75c27b704209cfeef43f7c49be0cfb28fd44\`. GitHub Actions reports 67 Python tests passed, the native Fortran polynomial-extrema test passed, all 69 tracked SHA-256 entries passed, and the source archive was uploaded. See the [final adversarial audit](docs/ADVERSARIAL_AUDIT_V4_FINAL_20261108.md) for run IDs and artifact digests.

## Sharp Maxwell phase-interface TOV/Cowling reference path (2026-11-09)

The sharp-interface follow-up is implemented on the `research/maxwell-reference-validation-v1` branch and tracked in [PR #2](https://github.com/cosmosapjw-quantum/NS_Cowling/pull/2). It consumes the existing native one-charge Maxwell construction as two separate phase providers, integrates the high-density core to exact `P_t`, and restarts the low-density envelope without interpolating across the density jump. Its `ell=2` Cowling reference path distinguishes slow conversion (`[xi^r]=[Delta P]=0`) from rapid conversion (`[Delta P]=0`, `[xi^r-Delta P/P'_0]=0`).

**Implementation boundary (updated 2026-11-09):** the phase-segmented stellar TOV/Cowling reference solver remains available in Python/SciPy, and native Fortran now exposes production generic `solve_tov_star` and `solve_cowling_spectrum` entry points for both smooth and one-sharp-Maxwell backgrounds. The native Maxwell route accepts two already-coexisting phase EOS providers and preserves separate core/envelope backgrounds. Its Cowling spectrum route performs a bounded frequency-grid scan and bracket refinement for slow or rapid conversion; it does not yet assign `f`, `p1`, or interface-mode identities. No realistic CompOSE hybrid-EOS result, stable-branch, maximum-mass, twin-star or full-GR claim is made. The strong-jump analytic fixture is for interface-condition testing only; its rapid-onset Seidov diagnostic is unstable. The small-jump fixture validates convergence toward the smooth-EOS solution.

See [the interface derivation](docs/MAXWELL_TOV_COWLING_INTERFACE_V1.md), [the independent validation record](docs/MAXWELL_REFERENCE_VALIDATION_V1_20261109.md), and [the final adversarial audit](docs/ADVERSARIAL_AUDIT_MAXWELL_TOV_COWLING_20261109.md).

## Native physical EOS generation (2026-11-16)

The public generator now runs core5, SPG5 and spatial TF8 physics in Fortran, with a Python frontend. See [native regeneration and limits](docs/research_native_20261116/REPRODUCE.md), [scientific report](docs/research_native_20261116/REPORT_KO.md), and [local handoff](docs/research_native_20261116/HANDOFF_KO.md). Native execution for all18 models does not certify unresolved author surface fits, full microscopic BHF/ETFSI reproduction, or continuous mesh-converged crust support.

## RKTE source-locked bridge (2026-11-30)

The additive `python -m compose_eos.rkte_bridge OUTPUT_DIRECTORY` consumer exports phase-aware SI profiles, twelve bounded mass-radius points, source-exact M2/M3 Cowling anchor/refinement runs, and same-background physical kinetic overlaps. See [implementation, equations and measured results](docs/RKTE_NS_BRIDGE_REACTIVE02_20261130.md). The existing production plan and its physical acceptance remain unchanged.


## RKTE INTERNAL03: native contracts and chemical response

The integration combines production N02/N03 with the source-locked RKTE bridge.
`compose_eos.internal_response.passive_response` provides a separate passive
internal-composition modulus and constrained DU limit with explicit lapse and
units. Native nonradial Cowling remains barotropic. See
[contract](docs/RKTE_INTERNAL03_20261130.md) and
[measured results](docs/RKTE_INTERNAL03_RESULTS_20261130.md).
The independent pinned Fortran reference and bounded CLI
`python -m compose_eos.rkte_internal_validation OUTPUT --build-directory BUILD`
validate two current anchors and same-cutoff static backgrounds.

## Native sharp-Maxwell implementation and regression contract

The phase-segmented Fortran implementation and its generated analytic regression fixtures are documented in [MAXWELL_NATIVE_FORTRAN_V1](docs/MAXWELL_NATIVE_FORTRAN_V1.md), [the native audit](docs/ADVERSARIAL_AUDIT_MAXWELL_NATIVE_FORTRAN_20261109.md), and [the historical research DAG](docs/MAXWELL_NATIVE_FORTRAN_DAG_20261109.md). The native one-sided EOS callbacks reject mismatched phase tags; Cowling shots reject output amplitudes that cannot be represented. The production-v1 qualification above remains the current claim boundary.

## Historical mass-sequence and outer-crust diagnostics

The merged v5 mass-sequence, surface-continuation and R15–R17 reconstruction work remains available with its original bounded scope. See [mass-sequence stability](docs/MASS_SEQUENCE_BRANCH_STABILITY_AUDIT_20261109.md), [R15 cutoff pilot](docs/R15_NATIVE_OUTER_CRUST_CUTOFF_PILOT_20261110.md) and [R17 joint reconstruction](docs/R17_JOINT_Q_RECONSTRUCTION_PILOT_20261110.md). Historical benchmark receipts describe their pinned inputs; main integration does not upgrade their physical acceptance.

[R18 source and matching audit](docs/R18_SOURCE_MATCHING_LOCALIZATION_20261212.md) locates all 447 frozen secant decreases. The [ledger](data/r18_localization/events.csv) separates 324 crust events from 123 inside historical smooth bridges. The current native sharp Maxwell implementation is outside this audit.
