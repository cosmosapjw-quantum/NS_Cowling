# Full-GR epoch G00: scientific scope and source lock

Authority: byte-identical PLAN.md, SPEC.md and the original dag_lock.json. G00 freezes the proposal and executes structural/source checks; it does not implement G01 or compute any stellar spectrum. New branch research/full-gr-modes-v1-20261201 derives from c78870f9127ef657a88f54751b6887bf5d3a5558, tree 7bb1f7adbc0e3e8a8bf168a54df9b8781172e764. Existing N00–N13 is closed: 59 prior scoped acceptances, historical compatibility FAILED_STRICT_MIGRATION, public redistribution BLOCKED_LICENSE_CLEARANCE. No alteration of old solver source or old status.

## R1–R10 actual G00 research

R1. Define the task as a family of linear Einstein–matter boundary/spectral problems on declared equilibria. A capability specifies a physical problem, not merely a numerical algorithm or a mode name. A finite search domain, harmonic truncation, response and spectral class are required; no infinite enumeration or nonlinear merger claim. The full 32-node plan, 8 combination rows, 5 spectral classes and 32 benchmark specs remain the authority.

R2. Re-read the baseline v1 request validator, worker, native radial_operator, TOV surface metadata and identity selector, N13 release manifest and source receipt. The plan's 10 source bytes and all 98 runtime source bytes match the original commit and N13 execution identity. Current G00 did not rerun the 40-star, N09 or N11 campaigns; earlier evidence remains scoped. Source registry P00–P20 is restored byte-identically. Literature cross-check: Detweiler & Lindblom 1985 (ApJ 292,12, https://adsabs.harvard.edu/pdf/1985ApJ...292...12D) original excerpt explicitly couples metric and fluid and limits its demonstrated models to cold barotropic f/p; it is not a generic g/crust proof. SciSpace's Yoshida–Kojima 1997 comparison describes Cowling as distinct from complete linearized GR; https://scispace.com/papers/accuracy-of-the-relativistic-cowling-approximation-in-slowly-hrpv6n59fv. Kokkotas–Ruoff https://arxiv.org/abs/gr-qc/0011093 uses two numerical radial schemes; Andersson–Kokkotas–Schutz https://arxiv.org/abs/gr-qc/9503014 treats oscillation/damping. These confirm scope/roles, not exact fixture values. Detailed derivations/transcription remain with their original owner nodes.

R3. Separate background symmetry/equilibrium, perturbation order, dynamical metric, matter closure and conversion, exterior law, convention and spectral window. Use (-,+,+,+), retain c/G and explicit units; use exp(-i omega t+i m phi) with omega in rad/s, asymptotic coordinate time. A physical damping rate, conservative neutral subspace and unresolved imaginary part are distinct. Positive finite cutoff is not P=0 vacuum; rotational/multiphysics assumptions do not commute automatically.

R4. Compare (i) widening current W/V Cowling (cheap reuse, wrong full-GR DOF), (ii) new sector-dependent GR operators with reused EOS/provenance (chosen), (iii) wholesale nonlinear NR rewrite (different target, larger cost, weak/strong damping and spectral accounting not automatically resolved). Keep existing Cowling as an explicitly labelled comparison backend, not a fallback. New compose_modes/fortran_modes responsibilities remain proposed as in SPEC; do not create empty kernels or claim support.

R5. Write the map M -> B(M) -> L_M(omega) -> (L_M,C_M,J_M,B_M,outgoing_M) -> S_M(Omega). M specifies equilibrium and response; C constraints, J interface, B center/surface/exterior boundary equations. The solution set is ker of the combined operator modulo allowed gauge directions, not just zeros of a scalar numerical residual. A sufficient representation-equivalence contract is the same physical background/closure, phase/surface/exterior, time normalization, finite spectral domain/sheet, and an invertible map between constrained gauge quotients transporting field and boundary operators (including their codomains) and observables. Different coordinates/variable scalings can then represent the same solution; equality of isolated frequency values alone is insufficient. This is a sufficient definitional comparison contract, not a proof that arbitrary numerical formulations are equivalent.

R6. Actual exact toy check (scope_math.py and scope_math.json): coupled operator [[a-lambda,g],[g,b-lambda]], lambda and a,b,g all in s^-2 in an oscillator interpretation. Full determinant (a-lambda)(b-lambda)-g^2, whereas projected root lambda=a has full residual -g^2. With (a,b,g)=(4,9,2) s^-2 the positive full eigenvalues are (13+-sqrt(41))/2 s^-2, neither equals 4. Thus merely removing the metric-like DOF or making variables complex does not recover the coupled problem. This is a finite algebraic counterexample, not a GR-specific no-go theorem. A representation change T A T^-1 has the same determinant and transports B -> B T^-1, checked symbolically. Rational D(z)=(z-1)(z-2)/(z-3) has residues 1,1,-1 for D'/D: winding 1 although two zeros. Root existence, physical identity and domain count are separate claims. G00 Wolfram evaluator returned expanded determinant, -g^2, {1,1,-1},1 with undefined-symbol warnings; local SymPy check independently executes the finite identities. No native subagent exposed; same-context bounded review, not independent reviewer dispatch.

R7. Reuse exact original validate_plan.py, run it locally through a repository adapter. It verifies 32 nodes, 95 unique edges/acyclicity, 128 exact AC identities, 320+320 R/C instructions, 32 benchmark specs and 8 planned combination rows. It is deliberately a structure check, not theorem/physics validation. Negative tests exercise missing/duplicate dependency, cycle, duplicate AC, missing R/C, added/automatic node, false execution/capability, invalid benchmark owner, nonfinite resource and same-topology byte mutation. No repeated historical calculation.

R8. Spherical GR is the first target (G19); slow/rapid rotating GR (G24) and general matter (G31) retain exact planned input/closure/continuum obligations. No new current capability promoted. A finite mode count or accepted f/p1 cannot establish all overtones, damping or continuous spectrum. C07/C08 remain research-gated until chosen model laws/data exist. Resource availability is rechecked per campaign; an unavailable resource at G00 is not a proof of physical impossibility.

R9. Trace physical contract to proposed fields and later owners:

| Physical identity axis | Required field / meaning | Owner |
|---|---|---|
| equilibrium and source | background/source digest, equilibrium geometry & state, coordinates | G01–G03,G20,G22 |
| matter and closure | material components, thermodynamic derivatives, response and constitutive law | G02,G25–G29 |
| sector and approximation | ell,m/parity or coupled angular truncation, linear full-GR or explicit Cowling, rotation order | G01,G04–G08,G20–G23 |
| surfaces and interfaces | surface policy, phase-side, conversion/traction law, exterior model/outgoing prescription | G03,G09,G10 |
| convention | signature/time/phase/gauge and normalization, frequency units | G01 |
| spectral domain | finite complex domain, branch sheet, poles/cuts/holes, search caps | G11,G12 |
| observables/identity | modes[], zero subspaces, continua, branch-cut and forced response, physical labels | G13,G15,G17 |
| accuracy and execution | Re/Im separate uncertainty; raw residuals, source/build/config identity, attempt status | G16–G18 |

R10. Keep immutable proposal separate from execution overlay. G00 acceptance is source/scope/structure/handoff only; 4 scoped structural AC, no scientific PASS. G01 is the only next ready node. The old N13 scientific result, strict migration failure and license blocker remain exact. Use the actual DAG, not a new planning loop.

## C1–C10 actual G00 implementation

C1. Verified local/origin base and main, no prior full-GR branch, prior N13 backup; isolated new local worktree. Existing other worktrees untouched.
C2. Source/actual public contract map (below); original runtime source bytes unchanged.
C3. Keep v1 compose-cowling API. Define the new proposed compose-modes model/sector/spectral/response contracts in immutable SPEC and the trace above. No new runtime API before its owning node.
C4. Original L/S/R/M budgets byte-locked. G00 profile L: 600 wall seconds per campaign, 2 workers, 2 GiB, one initial plus bounded justified repair. Actual preflight in environment.json; 50% MemAvailable is a runtime condition, not a global guarantee. BLAS/OMP/MKL 1. Future S/R/M need fresh preflight; no host setting change.
C5. Restored eight original normative members from the existing plan packet; every exact SHA matches. Original text recovered via line ranges, derived DAG/source registry from the exact plan, exact benchmark/capability/base bytes and original validator. specs/full_gr/dag_status.json is separate from immutable proposal. scripts/validate_full_gr_epoch.py binds original validator to repo paths, hashes, historical Git tree and scoped old receipts.
C6. Actual focused red for missing repository-aware validator then green; expanded focused suite validates original structural counterexamples and exact locks. Preserve logs/exits; no claim each new test individually went red.
C7. Run existing validate_request on a real historical sharp config and negative mutations (ell0/3, non-equilibrium, two jumps, vacuum/zero cutoff, signed frequency, GR backend and new schema). Real select_identity rejects p2 target, actual _surface_definition with a test EOS probe preserves positive cutoff and vacuum_matching=False. These are contract tests, not stellar solver runs.
C8. Original ZIP SHA, original member hashes, restored member hashes, actual baseline code/old release identities and locally generated structure result retained. No stale numerical campaign rerun. Original binary ZIP was available in conversation artifact storage, not copied to user local; all load-bearing plan members are byte-identical; original ancillary planning notes are not new execution evidence.
C9. One bounded same-context check of dependency readiness, original lock and physics/execution claim separation. No native independent reviewer available. Original validator uses assertions: repository adapter refuses optimized Python when invoking it.
C10. Preserve G00 record, local backup and exact Git publication. Resume via G01's original R1–R10/C1–C10; later stages remain not run.

## Existing source reuse / non-promotion

| Existing function | Actual constraint | Reuse |
|---|---|---|
| production_contract.validate_request | ell=2, equilibrium closure, 0/1 jump, positive finite cutoff and positive real Hz; native backend | old API unchanged; source/units and typed failure patterns only |
| _run_worker.execute | CowlingSettings(ell=2), fixed f/p1, 180/360/720 profiles | orchestration and evidence concept; not GR operator |
| mode_identity.select_identity | target_nodes in (0,1), predecessor required | conservative unresolved semantics; no universal complex-QNM label |
| compose_eos_cowling_dvode.f90 radial_operator | real 2-vector, om2>0, ell>=2 internal | Cowling comparison only; public ell2 limit remains |
| stellar_cowling_tov_native._surface_definition / solve_tov_contract | positive pressure, finite cutoff time, vacuum_matching=False | background integration and source state, not physical vacuum junction |
| run_contract.export_source_identity / _reuse | exact source/build/config/input/environment and commit-last receipt | new versioned provenance fields later; no old result schema widened |

## Resume

From the branch root, run the exact G00 proof command:
```sh
PYTHONPATH=python_frontend PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -m pytest -q python_frontend/tests/full_gr/test_g00_acceptance.py
python3 scripts/validate_full_gr_epoch.py --live --next
```
The latter is a G00-stage validator, not a future-state gate. At the G00 handoff it returns G01. Read the G01 section and original dag_lock.json before implementing conventions. Do not run its proposed tests until they exist. Later nodes update only execution receipts/status, not the frozen proposal. The original plan's validate_plan.py still returns G00 as its proposal (correct); the separate actual overlay owns readiness. Full-GR scientific execution remains NOT_RUN and release NOT_CERTIFIED.
