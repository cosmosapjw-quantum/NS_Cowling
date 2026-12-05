# N02 — Native cold-source state and phase-local sampling

Epoch: ns-cowling-production-v1-20261130. Parent: 863d35f2d1adc9a31b667fbba60962917c1dd08b (N01); source baseline e51dadd132125f0c5389da8c92c50b84eeb524e8 (C20).
Scope: declared smooth and single-Maxwell cold equilibrium EOS, not microscopic EOS reconstruction or absolute mode accuracy. The original DAG, source archive, benchmark definitions and migration tolerances are unchanged. Read the final machine receipt for the executed verdict.

## Theory R1–R10

R1 (contract). Move numerical source-state evaluation, inversion and source sampling to Fortran. Keep the N01 meanings of n (fm^-3), P and total epsilon (MeV fm^-3), mu (MeV), chi=dP/d epsilon, h=log(mu/a), where a is the vacuum surface chemical potential. Geometry retains N01 conversions. No new EOS or interpolation law.

R2 (source). The authoritative laws are C20 whole_crust.py, stellar_background.py, stellar_sharp.py and compose_eos_cowling_source_exact.f90, with immutable M2/M3 archive and N01 receipts. The cold identity is also consistent with Komoltsev & Kurkela, PRL 128, 202701 (2022), https://doi.org/10.1103/PhysRevLett.128.202701, https://arxiv.org/html/2111.05350v2 (thermodynamic consistency and causality in chemical-potential representation). Literature discovery also found recent crust/core interpolation work, not adopted as a new EOS. No claim that the archived model matches QCD constraints.

R3 (domains). On each physical piece, d epsilon=mu dn and P=n mu-epsilon imply dP=n dmu. Hence n=P_mu, epsilon=mu n-P and chi=n/(mu n_mu). Causality requires positive n_mu and mu n_mu>=n on the supported nonvacuum piece. At a sharp jump, P and mu agree under the original source equality tolerance and epsilon_high-epsilon_low=mu_t(n_high-n_low); evaluate adjacent one-sided derivatives, never divide the jump in P by the jump in epsilon as an effective sound speed. The transition band follows the archived binary64 convention (8 machine epsilons in h). The zero state has n=P=epsilon=chi=0 and mu=a. Tiny positive h whose positive quantities underflow is rejected, not floored.

R4 (bounded candidates). Considered (i) extending the saved-state source-exact RHS ABI, (ii) separate stateless full-state module sharing original coefficient semantics plus native grid, (iii) native state but retaining Python grid. Chose (ii) to remove both seams while retaining the C20 source-exact RHS chi path and admission logic. This is deliberately two numerical implementations of the same source laws, not a new EOS; cross-check them and defer consolidation of legacy RHS arithmetic to a separately justified change. (iii) would fail the fixed ownership target. No new node.

R5 (derivation). Set F=epsilon/n and x=ln(n/n_i), q_i=P_i/n_i. For the outer power-law piece,
    P=P_i exp(gamma x), F=F_i+q_i x exprel((gamma-1)x),
    mu=F+P/n, dF/dn=P/n^2,
    x=log1p((mu-mu_i)(gamma-1)/(gamma q_i))/(gamma-1).
The removable gamma=1 limit is F=F_i+q_i x and x=(mu-mu_i)/q_i. The implementation preserves the original near-gamma=1 branch and exprel series. In the surface polytrope P=K n^gamma, epsilon=a n+P/(gamma-1), mu=a+gamma P/((gamma-1)n). With q0=P0/n0,
    n=n0 [a expm1(h)(gamma-1)/(gamma q0)]^(1/(gamma-1)),
    chi=gamma P/(mu n).
At h=0 use the vacuum special state; use expm1(h), not exp(h)-1. For positive h near zero n~h^(1/(gamma-1)), P~h^(gamma/(gamma-1)), chi~(gamma-1)h.

For the causal exponential bridge, let w=mu_R-mu_L>0, t=(mu-mu_L)/w, y_L=n_L/mu_L, dy=n_R/mu_R-y_L>=0, phi=expm1(kappa t)/expm1(kappa). Then
    y=n/mu=y_L+dy phi,
    n_mu=y+mu dy phi'/w,
    P=P_L+w[y_L(mu_L t+w t^2/2)+dy(mu_L F0+w F1)],
where F0=int_0^t phi(z) dz and F1=int_0^t z phi(z) dz. Since phi'>=0, mu n_mu-n=mu^2 dy phi'/w>=0. The kappa=0 limits are phi=t, F0=t^2/2, F1=t^3/3. Small |kappa t| uses an 18-term series for the integrals. This causality implication assumes the admitted endpoint ordering and positive coefficients. It is not a universal EOS existence theorem. The original source admission checks endpoint pressure integral closure. For Hermite pieces P(t)=P_L+a1 t+a2 t^2+a3 t^3, a1=w n_L, a2=3(P_R-P_L)-2a1-w n_R, a3=-2(P_R-P_L)+a1+w n_R. Then n=(a1+2a2 t+3a3 t^2)/w and n_mu=(2a2+6a3 t)/w^2. With positive mu, derivative of mu n_mu-n is mu n_mumu, constant-sign on a cubic interval, so checking its endpoints is sufficient for that inequality. Existing Python source admission also checks the full declared piece extrema and joins. Native raw-wire checks are scoped to admitted coefficients; not an arbitrary microscopic-EOS verifier.

R6 (review). Native agent dispatch unavailable, same-context review with separate Wolfram CAS and independent numerical representations. Checked signs, dimensions and source-law compatibility. Wolfram returned zero residuals for the first law/bridge derivatives, x and x for the gamma->1 limits, and mu n'(mu) for the derivative of epsilon; symbolic warnings were returned, no universal proof is inferred. Considered endpoint rounding, phase-label misuse, nonfinite values and unsupported topology. Direct compiled FP-trap tests found and corrected a non-short-circuit NaN comparison.

R7 (computational checks). Original Python contract remains a read-only oracle. Compare each piece's knots, one-sided nextafter points, midpoints, fixed seed 4202 samples, and h down to 1e-20; compare vacuum exactly. Independent mpmath 60-digit analytic evaluation uses the archived binary64 mu interval selection to avoid comparing different one-sided derivatives at a rounded knot. Analytic fixture separately checks exact P=n^2, epsilon=2n+n^2, mu=2+2n across all four sectors, exact gamma=1 outer law and kappa=0 bridge. No finite difference across Maxwell. See executed records.

R8 (claim boundary). Derived identities establish the declared piece laws. The sampled conformance results establish finite numerical agreement with these laws, not arbitrary source fidelity. The legacy source-exact RHS remains the C20 native chi path. Grid and state migration changes floating-point discretization, so selected-mode migration is not bitwise parity.

R9 (ABI). source_validate, source_state_batch, source_density_h and source_phase_grid use c_double/c_int. o(5,no)=[n,P,F,gamma,mu], u(5,nu)=[n,P,epsilon,mu,search_mu], s=[a,n0,P0,gamma,h_anchor], b=[nL,PL,eL,muL,nR,PR,eR,muR,kappa]; bridge kind 1=cubic, 2=exponential; jump=0 or 1-based low index. Side=1 low, 2 high. Output state rows n,P,epsilon,mu,chi and region 1..4. Status zero only on success; failed state batch clears results and regions. Python raises typed NativeSourceError. State arrays belong to adapter instance and no Fortran saved EOS state exists in the new module. Source validation O(N), batch evaluations O(Q log N) after validation; grid generation/sort O(K log K), bounded capacity. Source coefficient admission and unit conversion/marshalling remain Python.

R10 (handoff). Preserve source hashes, code, raw samples, reference and failure evidence. N03 consumes the new native source state and phase sampling; N06 consumes candidate differences. Full 40-star replay remains N13.

## Coding C1–C10

C1: verify parent N01, exact source lock and immutable benchmark/plan. Migration acceptance B09/B10 only; <=0.005 Hz and <=2e-7 relative background, unchanged physical/root and selection gates.
C2: trace original scalar state/inversion, _one_phase_grid and sharp TOV/mode coefficient setup; identify smooth compatibility consumer, legacy native source-exact RHS and process-local DVODE.
C3: introduce stateless Fortran evaluator/inversion and bounded grid with sorted unique s samples and explicit phase endpoints, logarithmic surface clustering, one-sided knot neighbors, stable series and validation. No smoothing across jump.
C4: compile serially; native _LOCK serializes use of legacy DVODE/Fortran saved arrays within each process. Test serial and two spawned processes with mixed M2/M3/M2; not a thread-safety or concurrent cache-publication claim (N10).
C5: new modules and native_source_state.py ctypes adapter, wired in sharp TOV and sweep, smooth TOV and mode source grids. Loader updated for both modules. Declared contracts default to native source, explicit fortran_state rejects generic test EOS, legacy python_reference path retained and labelled. The new consumer can use one-phase configurations of a source with one jump if the star does not cross it; center expansion crossing a jump is rejected. Legacy smooth background/geometry PCHIP and some profile arithmetic remain Python, outside source state/grid scope. The C17 anchor harness still uses original Python source for onset provenance, not numerical TOV/mode source evaluation. Legacy explicit direct_source/hybrid reference paths remain.
C6: Python evaluator and grid sentinel on actual sharp mode f roots, below-transition stars and smooth trial; malformed source/queries, zero length, repeated queries, mixed reuse, unsupported multiple jumps; standalone gfortran -fcheck=all -ffpe-trap=invalid,zero,overflow. Two cause-specific repairs: M3 phase endpoint duplicated due to pow(log10(h)) drift; remove redundant log-grid endpoints and use exact existing endpoints. Separate finite-value guard before ordered comparisons fixes NaN FP trap. Both initial failures retained, no gate relaxation.
C7: compare Euler residual and positive/causal states with independent high precision and exact analytic identities; exact Maxwell side selection, latent energy identity, vacuum and explicit gamma/kappa limits.
C8: report state conformance, fixed grid refinement, batch versus Python scalar evaluation timings (different calling granularity; not full solver speedup), and C20 comparator results. Preserve all raw candidate and scan outputs in native_source_migration, including initial failure. No byte parity or absolute eigenvalue accuracy claim.
C9: same-context review; independent analytic oracle and actual compiled checks, no native independent reviewer receipt. Native errors do not silently trigger Python fallback. Supported domain is original admitted smooth/one-jump piece laws, not all hypothetical coefficient ranges; no generalized multi-transition solver.
C10: final conformance JSON and node_record record exact results, provenance and remaining work; status overlay only. N03 owns center/surface/phase-event accuracy; N04-N07 own mode numerical accuracy and root conditioning; N10 packaging/cache; N11 actual public execution dispatcher; full production NOT_CERTIFIED.

## Evidence and limitations

See artifacts/production/eos_source_conformance.json, N02_node_record.json, native_source_migration/final/comparison.json, raw test logs and initial/repaired/final anchor payloads. A finite two-anchor migration cannot establish spectral completeness or global fidelity. Keep source admission, discretization, mode uncertainty and physical model discrepancy separate. C20 source-exact RHS remains native but separate from the new full-state evaluator. Numerical benchmark thresholds and source-locked archive bytes were not changed.
