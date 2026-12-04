# G23: nonpolynomial spectral convergence on the physical-radius trial space

Parent c7fb1191a6a1e97f904fc4af517d66c188fec177, tree ecc31202257554fdd69f9c7e9942fab239ebc95d. Scoped G23 development. G21 remains PARTIAL_SCOPED, G23 BLOCKED_DEPENDENCY, formal next_node null. No frozen AC or physical pole is admitted.

## Contract

Use the same immutable G22 BU8_401 raw packet and the same d24_k5 parity-regular adapter as G23_parity and G23_physical_radius. Signature (-,+,+,+), x=r_iso/r_e, t'=ct/r_e, W=omega r_e/c=1.15-.08i, exp(i m phi-i W t'), m=2. R=1.25 is the finite matching sphere, not an areal/proper radius. The same approximate corrected finite-shell DtN is used at L4 and L6; L2 is recomputed at the identical background identity, same 21 nodes and outer 3.5. Its selected-seed full bulk gauge residual is .010897, off-grid original Einstein residual .0440855. It is a coarse diagnostic, not a certified true outgoing operator. All three maps use the same packet/adapter identity and the same approximate flat cap construction. The angular sweep changes the exterior truncation as well as interior angular truncation; the radial sweep keeps exactly the same L6 map. The compact angular target has zero trace and derivative at R for every L, so it is compatible with every one of these finite maps.

Use the unchanged physical-radius common center/matter Cartesian helicity space and C1 enriched vacuum. The regular basis is (x/R)^l T_j(2(x/R)^2-1). The mask b=3q²-2q³, q=(x-X(theta))/(R-X(theta)) imposes the exact common first jet and permits a nonzero surface Hessian. There is no artificial inner boundary data. Sampling retains core/collar/gap subdivision only as an integration/test choice, with spherical cut .4. The same angular normalization, inherited point operator and residual weights are used. No production solver or equilibrium source is modified.

## Two fixed independent manufactured fields

Let z=x/R, Y_lk the normalized helicity scalar harmonic from the predecessor. Define the base compact field using exactly the predecessor four nonzero radial amplitudes: psi_++,l0=(1-z²)^2, psi_t+,l1=(.27+.11i)z(1-z²)^2, xi_+,l1=(.16-.06i)z(1-z²)^2, xi_z,l2=.09i z²(1-z²)^2 in matter. For the radial target multiply these amplitudes by exp[4(z²-1)]. For the angular target multiply the physical field by exp[2(z²-1)+2.5 z² cos²(theta)]. This uses a smooth function of Cartesian invariants and remains regular at the center. These fields have infinite radial or angular expansions; their base functions are nonpolynomial and cannot be represented exactly by any finite polynomial truncation. Multiply the vacuum compact tensor part by (1+(.2-.08i)b), separately from the outer extension; this creates an independently prescribed nonzero surface second-jet/flux jump. The reference metric h is formed by trace reversal with the actual background.

For the radial target additionally choose an L6 vector u=.08 H H^dagger e_seed / ||H H^dagger e_seed|| with the deterministic ++,l0 seed, where C H=0 and H orthonormal. d=T u. Add a common regular polynomial to both matter and vacuum tensor amplitudes:
    z^l [u_l + (l u_l - R d_l)(1-z²)/2].
Its trace and physical radial derivative at R are exactly u,d. The compact part and its first derivatives vanish at R, verified also in Wolfram: for z^l (1-z²)^2 exp[alpha z²], value and first derivative vanish and the second radial derivative is 8 exp(alpha)/R². Normalizing the exponential by exp(-alpha) gives 8/R². Nonzero flux and gauge values in the tests are prescribed manufactured sources, not physical free-mode conditions. No source conservation theorem is asserted for these artificial fields.

The primary RHS comes from direct fourth-order finite-difference jets of the explicit coordinate fields at h_source=min(.0003,x/30) rather than multiplying a reference coefficient vector by the assembled matrix. A second held-out RHS uses .00125 (same cap by x/30). Independent analytic source jets apply the product rule to the explicit polynomials, exponential, and enrichment, using the same point metric derivatives. For exp(L), derivatives use exp(L)L_a and exp(L)(L_ab+L_a L_b). This independent source construction discriminates FD/geometry mismatch from trial error, but not a separate GR formulation. Independent radial polynomial reconstruction is used for the computed fields. The analytic source uses the same numerically differentiated X(theta) shape jet as the trial; the FD target uses direct surface roots at shifted coordinates.

## Experimental design

Assemble the maximum L6,p8 physical-radius trial space once on fixed training samples (20 Gauss-Legendre angular nodes; 16 positive core fractions; 9 collar and 9 gap interior Chebyshev nodes), and fixed independent test samples (25 angles, including equator; 5 core, 3 collar, 3 gap distinct fractions). For nested spaces take exact column subsets with mode identities (tensor, displacement, vacuum enrichment), not a change of the sampling weights. Compute projected surface flux and Euler rows at each L on the same quadrature. Use outer DtN and projected gauge as exact hard rows, plus projected stellar surface flux and regular Euler source rows. Solve the same column-equilibrated constrained least squares as the predecessor; never use normal equations. Fixed-radial test: L=6, p=3,4,5,6,8. Fixed-angular test: p=8, L=2,4,6. Unknown count is p times (2K+F). The alternative field-value least squares fits core, collar, gap metric and core/collar displacement on training points with outer constraints only, scaling each block by its target norm. Evaluate it on independent test points. This is a sampled representation diagnostic, not a theoretical lower bound on test error, and not a PDE solution.

Compare actual computed fields against the analytic target values at test points, not against a truncated reference coefficient vector. Report relative field norms and absolute weighted physical source residual, together with individual E/D/Z/Euler and surface components. Norms are Euclidean Cartesian helicity-coordinate norms with region-wise quadrature/radial averaging, not an invariant energy, physical-volume integral, or a global error bound. Use direct saved-field reconstruction on endpoints of both sweeps and additional 31-angle, 6/4/4 radial third-grid checks on the fine cases. Distinguish residual against artificial source from raw homogeneous residual. Preserve all results even if refinement is nonmonotone.

Scalar controls independently demonstrate nonpolynomial tails: with y=2z²-1, exp(2y-2) has Chebyshev coefficients exp(-2) I_0(2) and 2 exp(-2) I_n(2). Multiply by (1-y)^2/4; verify coefficients by independent Gauss-Chebyshev fitting. The angular factor exp(2.5 z² mu²) has an infinite even Legendre tail, computed via independent 80-node quadrature. These scalar controls are not predictions of the coupled PDE error. Context: Salari and Knupp, Code Verification by the Method of Manufactured Solutions, SAND2000-1444, https://doi.org/10.2172/759450 (manufacture forcing from independent exact field and measure observed convergence). The method does not prove convergence or stability for the present operator.

## Results

| Target | L | p | Unknowns | Core metric error | Collar metric error | Core displacement error | Weighted test residual | LS condition |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| radial | 6 | 3 | 345 | 0.62144193 | 0.38627114 | 9.0001184 | 0.19069984 | 214.69409 |
| radial | 6 | 4 | 460 | 0.081650667 | 0.055597773 | 3.2677996 | 0.058152108 | 1916.3546 |
| radial | 6 | 5 | 575 | 0.0070839325 | 0.0070738906 | 0.74736528 | 0.0096697329 | 17825.021 |
| radial | 6 | 6 | 690 | 0.00043566213 | 0.00045810689 | 0.11728202 | 0.0012939593 | 128177.27 |
| radial | 6 | 8 | 920 | 8.1414922e-06 | 8.3273626e-06 | 0.0035850824 | 6.1078289e-05 | 4808815.8 |
| angular | 2 | 8 | 200 | 0.096670849 | 0.091255702 | 0.21922506 | 0.30769271 | 32605.114 |
| angular | 4 | 8 | 552 | 0.0079837905 | 0.008479882 | 0.33322543 | 0.061961551 | 612306.15 |
| angular | 6 | 8 | 920 | 0.0014175093 | 0.0010774741 | 0.082370052 | 0.0075309375 | 4808815.8 |

| Target | L | p | Sampled representation core metric error | Representation core displacement error | Test surface J error | Outer trace vector error |
|---|---:|---:|---:|---:|---:|---:|
| radial | 6 | 3 | 0.0032691746 | 0.0025367607 | 0.016320363 | 0.021024866 |
| radial | 6 | 4 | 0.0016089438 | 0.00023793894 | 0.0049496849 | 0.0052148853 |
| radial | 6 | 5 | 0.0002335668 | 1.7327356e-05 | 0.00079652223 | 0.0003938728 |
| radial | 6 | 6 | 1.6957033e-05 | 2.9542469e-06 | 0.00011435598 | 1.5429008e-05 |
| radial | 6 | 8 | 1.8179643e-07 | 6.7061175e-08 | 2.1518157e-06 | 5.9517136e-07 |
| angular | 2 | 8 | 0.0045863508 | 0.038388687 | 0.079677846 | 0.0087530976 |
| angular | 4 | 8 | 0.00048940861 | 0.00096184481 | 0.011436825 | 0.00095355113 |
| angular | 6 | 8 | 5.0413748e-05 | 3.1038988e-05 | 0.0006678099 | 3.5654577e-05 |

| Readback target | L | p | Direct residual discrepancy | FD vs analytic source difference | Analytic source test residual | Third grid analytic residual |
|---|---:|---:|---:|---:|---:|---:|
| radial | 6 | 3 | 5.3290705e-15 | 1.8060423e-07 | 0.19069984 | not sampled |
| radial | 6 | 8 | 4.3446022e-15 | 1.8060423e-07 | 6.107654e-05 | 4.1696436e-05 |
| angular | 2 | 8 | 1.5148993e-13 | 1.840029e-07 | 0.30769271 | not sampled |
| angular | 6 | 8 | 8.5084717e-14 | 1.840029e-07 | 0.0075309372 | 0.0067145477 |

All eight hard row matrices and LS problems have full rank at the chosen thresholds. The exact common first jet is preserved before projection. The radial fixed-map sweep reduces the core metric error from .621442 to 8.14149e-6 and the weighted test residual from .190700 to 6.10783e-5; the core displacement error reduces from 9.00012 to .00358508. The radial nonzero target trace .08 is recovered with vector error 5.95171e-7. The angular sweep reduces the core metric error from .0966708 to .00141751 and weighted test residual from .307693 to .00753094. The angular core displacement error is nonmonotone (.219225, .333225, .0823701). The full off-grid surface J and Euler residuals are nonzero despite roundoff-level projected training rows. No uniform general convergence order follows from these finite observations.

The sampled representation-only fine radial displacement error 6.70612e-8 is much smaller than the solved .00358508; the discrepancy is not solely missing approximation modes. Conditioning or residual weighting/observability may matter, but this experiment does not prove the dominant cause. The scaled LS condition rises from 214.694 to 4.80882e6 in the radial sweep. The independent scalar Chebyshev coefficient calculation agrees with quadrature at 1.21431e-17; the p8 tail norm is 1.46512e-5, and the scalar second derivative error in y is .0253971 (not a physical PDE residual). The test RHS step-change norms are 1.34796e-7 (radial), 1.29747e-7 (angular). Analytic-source comparisons give 1.80604e-7 and 1.84003e-7; these are differentiation discrepancy estimates, not a rigorous lower bound. The solved residual remains appreciably above them. The third grid analytic residuals confirm this. Thus neither a source-step artifact nor mere polynomial representability can explain all remaining errors.

The first direct-readback attempt correctly checked the background identity but failed a serialization check because JSON converted integer dictionary keys (L) into strings. It was fixed by normalizing the keys, not changing the physical inputs, and the failed log is retained locally. All four direct checks then completed. No science result from the failed audit was used.

Decision: retain the new formulation as a useful but not yet uniformly converged research solver. The next bounded unit should test conditioning/stability and the displacement response with a field-norm-aware trial preconditioner and residual-block ablation, holding the target and exterior fixed; in particular verify that increasing p/L does not only improve metric at the expense of displacement. Only a diagnostic homogeneous singular-spectrum calculation, not accepted physical poles, can be justified before full convergence and curved radiation/G21 closure.

## Scope and next step

The prior polynomial success is deliberately not treated as evidence of generic spectral convergence. The finite approximation and solver/source errors in this test determine what can be inferred at the tested cutoffs. No axis equilibrium repair, actual curved outgoing radiation, independent time evolution, or G21 predecessor closure is attempted here. No homogeneous physical frequency or damping rate is claimed.

The next appropriate research unit depends on these measured residuals: if representability or source differentiation still limits the high-order solver, address it using fixed-data refinement and/or basis scaling before homogeneous frequency analysis; otherwise build a frequency-dependent, same-identity homogeneous singular-spectrum experiment with explicit physical/gauge separation. Keep the original G23 and G21 contracts.

## Replay

From repository root with locked G22 packets and output directory inside the worktree (the exterior path provenance is relative to the worktree):

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_nonpoly
python3 "$d/approximation.py" "$OUT/approximation.json"
python3 "$d/convergence.py" "$G22_PACKET_ROOT" "$OUT"
python3 "$d/audit.py" "$G22_PACKET_ROOT" "$OUT" "$OUT/readback.json"
python3 scripts/validate_full_gr_epoch.py --live
~~~

Native subagent unavailable (NOT_RUN). Local calculation, distinct independent source and saved-field checks, and local native regression. No production activation. Prior evidence is preserved.
