# G01: full-GR conventions and physical-mode contracts

Version: ns_cowling.full_gr.conventions.v1. Immutable G00 plan and baseline remain authority. This node implements the convention arithmetic and equation-family router, not any stellar eigenvalue operator. The G01 Python module runs from the checkout; wheel/CLI installation of compose_modes belongs to G17. No old Cowling runtime/API changes.

## R1–R10: derivation and evidence

### R1. Physical problem and model axes

Full GR means linearized Einstein–matter perturbations about a declared equilibrium; retain metric and fluid perturbations and constraints. Background geometry, rotation order, material closure, gauge, surface/phase/exterior laws, spectral variable and frame are separate. Nonlinear NR is excluded. A mode record contains signed complex frequency components in an explicit convention; its existence/identity is not inferred from a frequency, a route, or a damping sign.

### R2. Primary-source dictionary

| Source and precise locator | Source convention | Project translation and restriction |
|---|---|---|
| Detweiler–Lindblom 1985, ApJ 292 12, Sec II Eqs (1)–(6) | metric (-+++), background exp(nu),exp(lambda); perturbations exp(+i omega t) times Y_lm; radial factors and explicit i omega in component definitions; rho is the relativistic fluid density entering rho+p | nu=2Phi, lambda=2Lambda, geometrized total energy density; omega_project=-omega_source for same complex field. Exact source harmonic normalization and component-by-component factors must be established in G07; do not guess from “usual spherical harmonics.” ADS text inspected, screenshot unavailable. |
| Kokkotas–Ruoff 2001, arXiv gr-qc/0011093v1, Sec 2.1 Eqs (2)–(9),(14)–(17) | metric exp(2nu),exp(2lambda), (-+++); radial displacement X exp(+i omega t); rho in T=(rho+p)uu+pg and p(rho); Appendix A energy-equivalent density table units g/cm^3 | Phi=nu, Lambda=lambda; physical rho_E=epsilon/c^2, not baryon rest-mass density. omega squared unchanged by time sign. Cyclic nu_n=omega_n/(2pi) in Appendix; actual unstable branch sign chosen explicitly. No numerical row reproduced until G05. |
| Kokkotas 1994 MNRAS 268 1015, Sec 2 Eqs (1)–(6) | axial wave equation in geometrized units, no-incoming asymptotic Z proportional to exp(-i omega r*); density in axial potential is energy density (uniform-energy-density fixtures in Sec 3). Compatible time factor exp(+i omega t) follows from retarded phase. | Project outgoing exp(+i omega_project r*/c). Do not apply original axial formulas to ell=1. Harmonic normalization not explicit in retrieved excerpt; no component importer. |
| Kokkotas 1995 erratum, MNRAS 277 1599 | correction to numerical imaginary axial frequencies, corrected Tables 1,2; source states errors originating in Chandrasekhar–Ferrari (1991), mainly Eq (19) misprints | Mandatory source caution for G08/G14: do not use 1994 imaginary values as quantitative oracle without corrected tables. Erratum abstract verified; corrected numerical tables not retrieved, fixture-level source obligation remains. This is not a new node or a changed benchmark. |
| Andersson–Kokkotas–Schutz 1995, arXiv gr-qc/9503014v1, Sec 2–3 Eqs (11)–(18), Sec 4 | outgoing branch psi_minus, q->omega, exp(-i omega r) at infinity; real-r spatial growth for damped QNM | outgoing sign translated with the time sign, never separately. No ECS or exterior map executed at G01. |
| Martel–Poisson 2005, arXiv gr-qc/0502028v1, Sec III Eqs (3.1)–(3.11), IV A (4.6)–(4.12), VIII | unit-normalized scalar harmonics, unit-sphere vector/tracefree tensor definitions, even/odd sectors, explicit gauge transformations; low multipoles separately treated | use orthonormal Condon–Shortley basis and real-linear angular derivatives with explicit axial orientation; RW gauge plus independent gauge-invariant diagnostics in spherical radiative sectors. Vacuum result is not the full interior fluid perturbation system. |
| Krüger–Kokkotas 2020, arXiv 2008.04127, Sec II Eqs (1)–(8), footnote 1 | c=G=M=1; (-+++), isotropic stationary-axisymmetric coordinates, epsilon=energy density, Q(t,r,theta) exp(+i m phi), Hilbert gauge, time evolution (not a fixed frequency ansatz) | keep real/complex temporal Fourier extraction sign explicit; metric frame-dragging omega in their Eq (3) is not mode frequency. rho/epsilon and isotropic vs areal radius distinct. For G15/G23 Hilbert IVP comparison; coordinate tensor map and gauge residual needed. |
| Lockitch–Friedman–Andersson 2003, gr-qc/0210102, abstract / introduction | slow-rotation barotropic inertial modes generally axial/polar hybrids | route rotating fixed m to coupled sector, not pure axial r-mode rule. No leading-order eigenvalue reproduced in G01. |

Links and retrieval dispositions in source_receipt.json. Source-to-code formula ledger in specs/full_gr/conventions.json. When an exact source amplitude or gauge transformation has not been established, frequency metadata conversion is not permission to import a profile. The 1994 axial erratum warning is retained without editing the frozen registry.

### R3. SI, geometrical and mass-scaled variables

Use epsilon in J/m^3, P in Pa, M in kg, r in m, t in s. The numerical density referents are distinct: baryon number n, baryonic rest mass density rho_0, mass-equivalent total energy rho_E=epsilon/c^2. An EOS/particle-mass relation is required to convert rho_0 or n to epsilon. Equal dimensions do not establish equality.

In units based on length, the maps are
\[
r_g=r,\quad t_g=ct,\quad m_g=GM/c^2,\quad
P_g=GP/c^4,\quad \epsilon_g=G\epsilon/c^4,\quad
(\rho_E)_g=G\rho_E/c^2,\quad \omega_g=\omega/c.
\]
Length coordinates in km multiply inverse squared metre quantities by 10^6, and divide lengths by 10^3. Since [G]=L^3 M^-1 T^-2, [GM/c^3]=T, eta=GM omega/c^3 is dimensionless. The solar convention uses IAU nominal GM_sun, not an independent solar mass estimate. Existing N01 numerical constants are reused without editing Cowling. Hz denotes cyclic frequency; rad/s is angular. All frequency arithmetic is componentwise signed complex arithmetic. Real normal finite binary64 values and explicit zeros are admitted, underflow/subnormal/overflow rejected. G01 guarantees the stated 5e-14 criterion only in its measured test population, not every possible input or physical constant accuracy.

### R4. Gauge versus approximation

For a change in identification by a small vector zeta, choose
\[
h' = h-\mathcal L_\zeta g_0,\quad
\delta T'=\delta T-\mathcal L_\zeta T_0,\quad
\xi'=\xi+\zeta.
\]
For any background tensor Q, Delta Q=delta Q+L_xi Q_0 is invariant at linear order. Diffeomorphism covariance implies E'[ -L_zeta g_0,-L_zeta T_0 ] = -L_zeta E[g_0,T_0], with E=G-(8pi G/c^4)T, so the pure-gauge perturbation is in the linearized solution space on a background solution (and only admissible gauge generators respecting boundary/charge conditions are quotiented). Gauge fixing does not discard a coupled physical metric degree of freedom. A translated COM may change asymptotic charges/origin convention; not every dipole is gauge.

Choose RW representation for spherical ell>=2 frequency-domain operators, with independent gauge-invariant metric diagnostics (Martel–Poisson IV A and odd analog, appropriate matter source/junction checks later); ell=0 areal radial and ell=1 COM/stationary angular-momentum sector use separate equations, not radiative formulas. Hilbert gauge for independent rotating IVP. Specific slow/rapid frequency-domain gauge and maps belong to G21/G23. Frequency conversion rejects unequal gauge, metric signature, density referent, time normalization; it is not a generic tensor coordinate map.

### R5. Phase, frame and damping

Write raw source as A Y_{ell,k} exp(i s_t omega_s t) where k=s_phi m_s, s_t,s_phi in {-1,+1}. Azimuth phi_s=phi_inertial-Omega_s t; uniform frame shift is a coordinate shift with the same asymptotic coordinate time, not fluid proper time. Frequency numeric values are first converted to angular units. The canonical inertial pair is
\[
\omega_{\rm in}=-s_t\omega_s+k\Omega_s,\qquad k=s_\phi m_s .
\]
For the same complex field, target raw m=s_phi,target k and omega_target=-s_t,target (omega_in-k Omega_target). For the same real field, an alternative is to conjugate the entire representation: (omega_in,k)->(-omega_in^*,-k), A_CS->(-1)^k A_CS^*. Conjugating only omega is not the same transformation. A source with exp(+i omega t) and positive Im damped maps to a negative real canonical frequency and negative Im for the same complex field; conjugating the entire field keeps positive real and reverses k. Phase-only basis normalization change is Y_noCS=(-1)^k Y_CS by explicit definition for all signed k. Unknown normalizations or source-specific i factors are not silently assumed.

In the canonical convention, phi_inertial=phi_co+Omega t yields sigma=omega-m Omega. Constant phase at fixed polar angle gives pattern frequency Re(omega)/(2pi m), m!=0; no pattern rate for m=0. Do not apply abs to signed frequencies or treat a zero coordinate-frame pattern rate as a physical neutral mode. Compute unequal-frame shifts using exact rational combination of the binary64 inputs before final rounding to avoid spurious zeros from rounded intermediate products. This does not remove model/measurement uncertainty or error in an approximate 2pi; no relative accuracy is promised arbitrarily near physical corotation.

Let omega=omega_R+i gamma. Then |exp(-i omega t)|=exp(gamma t); squared amplitude exp(2 gamma t). Resolved gamma<0 damping, gamma>0 growth. Positive amplitude e-fold time 1/|gamma|; squared-amplitude time 1/(2|gamma|). These are coordinate-time envelope times, not a proof that arbitrary GR canonical energy equals amplitude squared with positive sign. Exact gamma=0 yields neutral rate, not necessarily a zero-frequency eigenmode. Estimated rate is resolved only if |gamma|>5u_gamma, otherwise DAMPING_UNRESOLVED even if its numerical estimate is exactly zero. A known real frequency with unresolved imaginary component is preserved as real+null. Times for neutral/unknown/not-run are null, not numerical infinity. Resolved damping and growth use separate amplitude/energy fields. The JSON envelope records the signed derived observables and recomputes them at readback; finite-cutoff metadata has null asymptotic observables with explicit reason. A resolved but unrepresentably short time has its own range disposition.

The flat outgoing phase is exp[-i omega(t-r*/c)+im phi], so derivatives are -i omega and +i omega/c. For gamma<0 the time envelope decays but the real-r* spatial envelope grows. With positive time sign, outgoing radial derivative is -i omega_s/c. The scalar quadratic flux sign test uses J=-c^2 Re((partial_t psi)^* partial_r psi) = c |partial_t psi|^2 for outgoing, negative for incoming. This is a sign check in the wave zone, not normalization of GR energy flux. No outgoing map used for rotating-frame coordinates.

### R6–R7. Independent finite mathematical checks

For unit S^2 with D^A D_A Y=-L Y, L=l(l+1), unit scalar norm, integration by parts yields vector norm L. Bochner identity (Ricci_AB=Omega_AB) gives Hessian norm L^2-L, so STF Hessian norm L(L-2)/2. Hodge dual vector and its symmetrized STF derivative have equal respective norms; the antipodal map gives polar parity (-1)^l and axial parity (-1)^(l+1). Thus l=0 has no vector/STF tensor harmonics, l=1 has no STF tensor but nonzero vector. Radiation and physical dipole fluid motion must be distinguished. Scalar harmonic conjugation uses Y_lm^*=(-1)^m Y_l,-m; multiply real-linear derivative tensor harmonics consistently. Complex dyad/spin-weighted or source-specific components require their own map.

Local finite_audit.py: 80-digit independent mpmath factor formulas, signed unit pairs, complex eta, rate e-folds, numerical Gauss–Legendre integrals of scalar/vector/STF norms for every l=0..6 and all m at 32/64/128 nodes; SciPy evaluated derivatives plus explicit sphere connections. Symbolic SymPy tests time/radial derivatives, modulus square and frame change, and gauge translation of a static Cartesian toy metric/stress/density with Delta g, Delta T, Delta epsilon=0 and a nonzero physical Lagrangian scalar preserved. That arbitrary toy background is not claimed to solve EFE. Separate actual field tests evaluate scalar harmonic phases with SciPy at three points for source/target time signs, azimuth orientations, both conjugation policies and every m in l=2. Actual amplitude and squared-amplitude exponentials tested; unit/growth/zero cases and sign of wave flux tested. Wolfram evaluated derivative and frame identities independently; local execution is not delegated native agent review.

### R8. Equation-family dispatch (not an implemented operator)

The seven distinct route IDs are radial_l0 (G05), dipole_polar_l1 and dipole_axial_l1 (G06), polar_l_ge_2 (G07), axial_l_ge_2 (G08), slow_rotation_m_coupled (G21), rapid_rotation_m_coupled (G23). Spherical l=0,m=0 polar only, l=1 both sectors nonradiative; l>=2 polar/axial radiative multipoles possible (not proof of a nonzero radiative mode). Rotation requires fixed m, explicit harmonic truncation, no single ell/pure parity assumption, and for slow rotation order 1 or 2; rapid not assigned a perturbative order. Routing is scoped to perfect/stratified fluid; later matter sectors add constitutive equations. The route returns operator_implemented=False for every owner. Invalid combinations reject rather than fall back. Neutral modes may be physical stationary current/rotation or constrained translation; admissible gauge directions are identified by Lie variations and boundary/charge data, not by omega=0 or ell=1 alone. Gauge-invariant radiation diagnostics do not enumerate all matter modes.

### R9–R10. Computational handoff

The executable convention version and typed dataclasses are in python_frontend/compose_modes/conventions.py. specs/full_gr/conventions.json gives unit families, formula ledger, exact constants, phase and rate contracts, and routes; ConventionSpec.fingerprint binds explicit fields and version to SHA-256. Downstream operator receipt should also bind the convention source/spec byte hashes; the fingerprint is not a proof of operator equivalence. G02–G04 consume this version; future real source components must provide their own explicit maps. The G01 B00 fixture is mathematically checked, all stellar spectrum benchmarks remain NOT_RUN.

## C1–C10: execution and verification

C1. G00 exact parent and remote confirmed; isolated linked worktree; 25 predecessor tests passed before implementation.
C2. Reused N01 constants, implemented typed phase, units, density kind, gauge, frame, harmonic normalization, time normalization and explicit complex nullable components.
C3. Signed complex conversions and exact binary64-input rational frame combination; no absolute-value frequency or hidden fallback. JSON rejects NaN/Inf, numeric overflow and nonzero exponent underflow; no null-to-zero. Model/gauge maps are not inferred.
C4. L resource profile, one numerical test worker, BLAS/OMP/MKL threads 1; 2 GiB limit, 600 s per campaign. No external GR computation or host reconfiguration.
C5. Actual checkout API to_dimensionless_omega, from_dimensionless_omega, convert_mode_convention, observables, mode JSON and sector router. No packaging expansion before G17.
C6. Red missing-module test then green. Additional two real red failures (rounded product at corotation and JSON exponent underflow), plus four tests for absent signed derived observables/explicit growth and damping fields and cutoff null, repaired and rerun. Expanded tests verify invalid units/indices, time sign, source phase, 2pi, null and source identities. No claim every expanded test independently failed first.
C7. Independent finite numerical/symbolic fixtures above, actual scalar harmonic phases and flux sign; B00 only.
C8. High-precision finite comparison and quadrature logs, raw tested population, errors, precision, identities and limits in finite_audit.json. No new stellar mode benchmark run.
C9. Same-context bounded verification, independent numerical/CAS checks, no native reviewer dispatch exposed. Key coefficient 2pi, c^2/c^3/c^4, mass and two-times reviewed; erratum source warning and corotation fix preserved.
C10. G01 receipt, actual execution overlay and source hashes, commit/push and local backup. G00 predicate unchanged; G00 historical-overlay regression now reads G00's own receipt rather than demanding the live overlay remain at G00 forever. Repository adapter accepts exact G00/G01 execution prefix; do not use it as a later release gate. G02 alone ready on successful G01. No new DAG node; no new stellar solve.

## Reproduce (checkout)

PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -m pytest -q python_frontend/tests/full_gr/test_conventions.py
PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 artifacts/full_gr/G01/finite_audit.py /tmp/g01_finite_audit.json
python3 scripts/validate_full_gr_epoch.py --live --next
