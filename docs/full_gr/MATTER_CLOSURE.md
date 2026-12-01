# G02: equilibrium EOS and perturbative material response

Status: implementation and L preparatory validation executed; required S campaign BLOCKED_RESOURCE. G02 is a durable partial checkpoint, not PASS_SCOPED in the epoch overlay. Do not open G03. No changes to the immutable plan, S memory threshold, Cowling runtime or original source data. G01 convention fingerprint is mandatory. No stellar modes or background solved.

## R1–R3: definitions, physical assumptions, literature

The equilibrium map n -> (epsilon,P) is distinct from the local response of a displaced fluid element. In this node the implemented constitutive families are cold (explicit entropy s=0 k_B/baryon), conservative, one independent composition fraction x. For the derivation, allow a differentiable total energy density epsilon(n,s,x_A), including rest energy. In the single-fluid comoving local thermodynamic model at fixed s,x_A, the first law gives

    d epsilon = (epsilon+P)/n dn + n T ds_physical + sum_A epsilon_xA dx_A
    P = n epsilon_n - epsilon.

Here s_physical is entropy per baryon in J/K; if using s in k_B/baryon the thermal coefficient is n k_B T. The present cold implementation does not supply finite-temperature, transport or multifluid derivatives. Frozen compression has Delta s=Delta x_A=0, hence Delta epsilon=H Delta n/n, H=epsilon+P. Pressure and energy densities share units, but n is baryon number density, not mass density.

Krueger, Ho & Andersson, Seismology of adolescent neutron stars, arXiv:1402.5656v2, Eqs (9),(18),(19), distinguishes the background adiabatic index gamma_0 and the frozen response gamma. Their density is geometrized total energy density, prime is areal-radius derivative, and their discriminant is in pressure-gradient units:
    A_KHA = P' - gamma P epsilon'/H.
For the project definition A_r=epsilon'/H-P'/(Gamma1 P), A_KHA=-Gamma1 P A_r. A_KHA >= 0 is their stable-stratification convention. This is not the same quantity as A_r; their units and signs differ. KHA's thermal treatment is not implemented here. Tonetto & Lugones, arXiv:2003.01259v2, Secs II–III, distinguish ideal slow/rapid conversion at a sharp interface. Bulk composition response and interface conversion law are separate choices. G09 owns actual perturbed junction conditions. Sources and limits are in source_receipt.json. The paper text is verified; requested screenshots were unavailable.

N02 source admission/ABI is reused exactly: WholeCrustBarotrope -> SharpContractEnthalpyEOS -> NativeSourceEOS. Its declared source evaluation provides n,P,epsilon,mu,chi_eq and phase-local analytic piece laws. It does NOT supply epsilon_xA, epsilon_nxA or chemical Hessian; no derivative along a cold barotrope is converted into an independent composition derivative. Source SHA, actual provider implementation and loaded image/manifest identity enter the new derivative identity.

## R4–R6: conservative endpoints and computational formula

Define H=epsilon+P, B=n dP/dn for a declared response path, Gamma=B/P for P>0, chi=B/H=c_s^2/c^2. At fixed s and stationary chemical equilibrium epsilon_x=0, epsilon_xx>0, differentiation gives
    x_eq' = - epsilon_nx / epsilon_xx
    B_fr = n^2 epsilon_nn
    B_eq = n^2 (epsilon_nn - epsilon_nx^2/epsilon_xx)
    B_fr-B_eq = n^2 epsilon_nx^2/epsilon_xx >= 0.
The vector generalization, conditional on a positive definite composition Hessian and independent coordinates satisfying the conserved-charge constraints, is n^2 epsilon_nx^T H_xx^-1 epsilon_xn; not an implemented many-component EOS. For fixed s chemical equilibrium, d epsilon_eq/dn=epsilon_n. Without chemical stationarity or fixed entropy one must include chain terms. No equilibrium response is inferred for an arbitrary background with independent entropy/composition gradients.

For a smooth phase on the cold equilibrium curve,
    A_r = (P'/H)(1/chi_eq - 1/chi_1)
        = (P'/H) (chi_1-chi_eq)/(chi_eq chi_1).
For P'<0, positive gap gives A_r<0 (stable composition buoyancy by this sign convention); barotropic response gives exactly zero bulk buoyancy. For local static fluid displacement the restoring acceleration also contains gravitational/metric factors, which the actual mode operator must supply. This is not a spectrum or a complete convective stability test in a rotating/multifluid problem. At a Maxwell jump no ordinary derivative across the density gap is defined; reject this A_r query at the two traces and defer the interface law to G09. Geometry-only incompressible fixture has no admissible finite acoustic derivative; no artificial c_s=infinity or zero-valued response.

Analytic fixture: u=n/n_ref, F0=m0+K u+Q u^4, q=x0+b u+d u^2,
    epsilon=n [F0(u)+ S (x-q(u))^2/2].
Here S is a positive susceptibility scale in MeV, not entropy. Default n_ref=.16 fm^-3, m0=939 MeV, K=80 MeV, Q=.05 MeV, S=300 MeV, x0=.1, b=.12, d=.005, .25<=u<=4. Writing F=F0+S(x-q)^2/2:
    P=n u F_u, epsilon_n=F+u F_u,
    epsilon_nn=(2 F_u+u F_uu)/n_ref,
    epsilon_x=n S(x-q), epsilon_nx=S[(x-q)-u q_u], epsilon_xx=n S,
    P_n=u(2 F_u+u F_uu), P_x=-n u S q_u.
At x=q, B_eq=n u(2 F0_u+u F0_uu), gap=n S (u q_u)^2. Evaluate the positive gap explicitly, then B_fr=B_eq+gap. This makes q_u=0 exactly neutral in arithmetic, rather than differencing independently rounded derivatives. A nonzero gap that cannot be represented is NUMERICAL_UNRESOLVED rather than a neutral result. Parameter/domain and individual states checked for H>0, epsilon>0, P>=0, positive chemical curvature, compressibility 0<chi<=1. These conditions are local and sufficient for the specific response admission, not full EOS convexity or a global proof of every arbitrary interpolated cell. Gamma is null at P=0 even when the bulk response is finite. The analytic family is a constructed test model, not realistic nuclear material.

Choice: direct analytic energy jets and C1 single-phase Hermite interpolation of F0 and q using supplied value/first derivative rows. F0, F0_u, F0_uu and q derivatives derive from the same interpolant. The table explicitly contains a constant positive susceptibility, not fabricated microphysics extracted from a barotrope. At an ordinary table knot the right trace (last knot left) is declared for the second derivative; physical knot identity is checked rather than trusting rounded n/n_ref. Table constructor requires strict ordered representable physical densities and checks all nodes and cell midpoints; each query checks local domain. No table may represent an undeclared Maxwell transition. Native source supports its existing smooth and one-jump topology only, no extrapolation. G03 owns expanded background topology/surface. General thermodynamic tables, finite-T, reactions, elasticity, entrainment and magnetic response require separate input/model work. They are not supplied by this fixture.

## R7–R8: independent finite L validation

Actual finite_audit.py uses SymPy direct differentiation and mpmath 80-digit derivatives of the original scalar energy, not copies of the computational jet. It compares nine energy/pressure/Jacobian quantities at 33 densities and four compositions, 1188 comparisons. At the analytically stationary x=q near-zero epsilon_x use absolute error normalized by max(1,n*S); elsewhere a stated relative denominator floor. Max 1.519291179533176e-15 against target 1e-8. Additional direct projected bulk differentiation and float central differences; at relative step 1e-4 the maximum observed derivative discrepancy 5.64181412698872e-9. Local Wolfram evaluation of the simplified linear-q quadratic test agrees with the exact Schur gap and projected Hessian; symbolic warning preserved. These are finite derivative comparisons, not a global error bound.

Grid refinement: 9,17,33,65 supplied energy/derivative nodes; 257 fixed density comparison points. Max relative chi_eq: 3.923688616073173e-4, 9.80922154019126e-5, 2.452305385058917e-5, 6.130763462897093e-6. Max chi_frozen: 3.450479938758022e-4, 8.626199846906157e-5, 2.156549961740417e-5, 5.391374904517576e-6. This is approximately second-order for these sampled second derivatives. Relative A_r max 7.378254544296858e-4 -> 1.1522238074768154e-5; not an eigenfrequency error estimate. A piecewise-linear energy diagnostic gives chi_eq max error about .17335 at 65 nodes because its second derivative vanishes inside each cell. Energy values converging do not guarantee derivative convergence. Independently perturbing pressure by .0005 MeV/fm^3 sinusoid while retaining the unperturbed energy/frozen response produces fake A_r of both signs (about -2.2614e-7 to +7.6542e-7 m^-1 for test P'=-.01 MeV/fm^3/m). This is an inconsistent-input counterexample, not a physical g-mode. Actual exact zero-gradient response is zero.

Three original byte-locked representations smooth/M2/M3, 33/66/66 phase-local enthalpy queries, including one vacuum point per source; each accepted positive matter point reuses the existing N02 equilibrium derivative and Euler closure. All 162 positive-state frozen requests are INPUT_UNDERSPECIFIED. Both sides of each sharp transition tested separately, density-gap and wrong/missing side rejected, no derivative across interface. Raw trace data and source hashes in final finite_audit.json. Existing Cowling original bulk convention preserved; no claim that frozen nuclear derivatives were measured.

## R9–R10: contract and handoff

MaterialModel, equilibrium_state(n_b,entropy,composition,side), perturbation_response(state,closure,omega), validate_material_domain(model) live in compose_modes/material.py. Canonical G01 units, provider payload SHA, derivative/source/build identity, phase/side, exact request coordinate, closure, reaction endpoint and signed omega all feed deterministic state/response identities. Finite-rate requests return INPUT_UNDERSPECIFIED, not a default relaxation time. material.schema.json describes actual analytic/table/geometry payloads, response and manifest; Python semantic validation owns numerical meaning. State binding recomputes authoritative values, not arbitrary state supplied with a matching-looking hash. Response identity is a component of later resume identity, not a G17 restart implementation. Native provider data should be treated as private model state; Python dataclasses are not a security sandbox. G16 receives measured local material derivative/refinement errors with scope and must propagate them through its actual operator; no zero or RSS guess for stellar uncertainty.

The locked S profile is 8 GiB and requires >=16 GiB observed MemAvailable (50% rule). Final S preflight exit 3, with zero commands executed, at 10.900367736816406 GiB available. No host change or forced cleanup of other work. L (2 GiB, 600 s, one serial numerical worker) can perform unit/toy and finite source checks; this does not discharge required S execution. G02 retains BLOCKED_RESOURCE. G03 remains BLOCKED_DEPENDENCY. Resume by actual new preflight and S validation; do not change locks.

## C1–C10 actual dispositions

C1. Local/origin parent c6114674 and G01 backup checked; isolated worktree; immutable plan and 98 previous runtime source files verified; no old solver code changed.
C2. Python MaterialModel with separate equilibrium and response, frozen/equilibrated and explicit missing response, native exact source wrapper, schema and manifests.
C3. Energy-based phase-local Hermite interpolation, deterministic ordinary knot trace, strict N02 one-sided selection, gap rejection, geometry-only fixture.
C4. Focused analytic/native/schema/phase/identity tests, independent finite audit; S blocked, final L preflight passed; per-process 2 GiB virtual memory cap, 600 s campaign, one worker, BLAS/OMP/MKL 1.
C5. Actual implementation plus compiled Fortran material_response_point. The latter is a phase-local endpoint consumer, compared against Python response through ctypes test; not yet the public installed dispatcher or a native composition table solver.
C6. Missing module red then green; initial focused 30 tests passed. Audit found roundoff false buoyancy in barotropic limit; separate real red 65-point test then exact-gap fix and green. Additional validation for weak unresolved gap, strict table schema and physical knot trace. No claim each added test independently went red.
C7. Final L actual 270 tests including 34 G02, 142 G01, 25 G00, 69 N01. Independent finite differentiation, real locked sources, actual compiled endpoint parity, negative controls. No stellar spectrum.
C8. Final finite_audit grid/refinement and fake-buoyancy counterexample; measured local response uncertainty only. Keep initial failed audit and red logs, successful intermediate audit and final raw output separately.
C9. Same-context bounded review plus actual independent mathematical/numerical checks; native independent subagent unavailable. Source-only equilibrium cannot answer frozen composition, no silent fallback. No blanket numerical stability guarantee.
C10. Durable partial record, final L receipt and actual S blocked receipt, Git publication and local backup. All AC-G02 retain BLOCKED_RESOURCE at epoch level; actual L evidence is recorded per criterion. G02 remains resume node, not automatically complete.

## Reproduce / resume

Use an unused output directory. From a matching checkout:
    python3 artifacts/full_gr/G02/run_material_validation.py --profile L --output /absolute/new/G02-L
    python3 artifacts/full_gr/G02/run_material_validation.py --profile S --output /absolute/new/G02-S
The latter will return 3 and save a preflight receipt without executing any campaign commands while the original memory requirement is not met. Both commands are local; only the actual S campaign and criterion readback can authorize a later G02 completion. No node status is mutated by the runner. Use the original G02 specification and actual receipts; no new nodes or budgets.

References:
- https://arxiv.org/abs/1402.5656 (v2, Eqs 9,18,19).
- https://arxiv.org/abs/2003.01259 (v2, Secs II–III).
- https://github.com/cosmosapjw-quantum/NS_Cowling/blob/c78870f9127ef657a88f54751b6887bf5d3a5558/docs/production/RESEARCH_SOLVER_USER_GUIDE.md
