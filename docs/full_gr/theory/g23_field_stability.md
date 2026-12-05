# G23: field-norm conditioning, output gains, and residual-block ablation

Parent f5bcb0904b477b881e4f5f7205f587518339b794, tree 1c21375da36b9c94bed054b6100c11e4d43de9dc. Scoped G23 research development, not an added frozen node. G21 remains PARTIAL_SCOPED, G23 BLOCKED_DEPENDENCY, formal next_node null. No accepted homogeneous physical poles or new AC.

## Fixed inputs and question

Retain the actual BU8_401 G22 packet, versioned d24_k5 adapter, G23_nonpoly target functions (radial nonpolynomial with nonzero exterior trace; angular nonpolynomial compact trace), finite corrected L6 exterior DtN, W=omega r_e/c=1.15-.08i, m=2, exp(i m phi-i W t'), signature (-,+,+,+). Radius is normalized isotropic coordinate x=r_iso/r_e, t'=ct/r_e. Do not change the background, sources, inherited physical point operator, trial space, hard matching conditions or quadratures. The previous p8 radial core displacement error .00358508 versus field-only .0000000670612 motivates the comparison. Actual trial coordinates are the existing center-regular physical-radius polynomials with C1-enriched vacuum. Use fixed train and test grids of G23_nonpoly, assemble its L6,p8 operator once, extract the L6,p6 subset and use L6,p8 for both targets. Reuse the immutable same-background exterior data, verify identity and SHA, and do not generate new radiation data.

## Algebra

Let A,f be the original fixed weighted residual operator and source, Hx=b the outer and projected stellar-surface hard constraints. With a feasible particular xp and full-column null basis Z of H, solve x=xp+Zy, min ||AZ y-(f-Axp)||. The inherited method uses column scaling from A before the hard SVD; retain that coordinate system as a baseline. Construct F by stacking the five field evaluation blocks (metric core/collar/gap, displacement core/collar), each divided by its corresponding exact-target sampled norm on the training set. The norm is an explicit sampled relative field norm, not a physical covariant energy or an independent physical normalization. If FZ=Qf Rf is full-column QR, use Zf=Z Rf^-1. Then F Zf has orthonormal columns. Right transformation is invertible, and therefore the full-rank constrained least squares minimizer in x is unchanged in exact arithmetic. The ordinary coefficient condition number of AZ and the field-normalized condition number of AZf are different quantities; the latter need not be smaller. QR and SVD are used directly, without forming F*F or A*A. Solve with economy QR followed by a compact SVD. For small synthetic complex problems compare against a separate unscaled null_space/LAPACK route; also explicitly change row weights as a negative control. Wolfram independently returns identical exact rational minimizers for a full-column-rank tall system under an invertible right transform.

For fixed H,b and A let AZf=U S V* (with U factored as Q of the QR times the left singular vectors of the square R). The response to a change in the *weighted* source is dx=Zf V S^-1 U* df. For held-out output E, normalized by the exact field norm per region, define
    gamma_E=||E Zf (AZf)^+||_2=||E Zf V S^-1||_2.
Use the largest singular value and right vector of that compact matrix. Map that vector into the residual space using U to obtain the worst unit RHS direction, perturb by 1e-7, and independently re-solve using GELSD. Keep H,b fixed. This is a finite RHS-only output gain in the explicitly chosen norms, not a perturbation bound when the equilibrium, matrix or hard constraint data change. Check coordinate invariance by computing the displacement gain also in the inherited column-scaled coordinates. The weakest field-normalized singular vector is retained with all measured output components and per-residual-block contributions. This is not a gauge classification or frequency-domain eigenmode.

Construct an independent sampled field-value fit xf under *all* original hard rows (the preceding G23_nonpoly representation diagnostic used outer rows only). This diagnostic uses the exact manufactured field and is not a production algorithm. It establishes whether the addition of the surface hard constraints can explain the former error gap. Since Hxf=b,
    x_LS-xf=Zf (A Zf)^+ (f-A xf).
Partition f-Axf into Einstein, reduced, gauge and Euler groups; apply the same response to each, verify their vector sum equals the actual correction and measure signed output projections in independent readback. Reduced D=E-Q is not an independent field equation; group decomposition is a linear residual-space diagnostic, not causal separation of four independent physical laws. It is important to retain cancellations rather than sum correction norms.

## Fixed residual-block variants

Keep the original hard rows and vary only soft residual weights (amplitude multipliers, squared in the objective). Seven variants per target/resolution, predeclared before reading results: original, Euler 0.1, 10, 100, remove redundant reduced block, gauge 10, Einstein 10. Euler includes normalized bulk regular Euler and surface Euler; Einstein includes original E and varied normal E; gauge includes Lorenz and normal gauge-flux residuals, including inner-cut diagnostic. These are changed least-squares objectives, not equivalent coordinate preconditioners. The hard projected surface J/Euler rows remain fixed even when their soft weights change. Report every variant on the same original-weight test residual and actual held-out field errors. Do not declare a universally optimal weight from two MMS targets, or introduce a source/true-field-dependent fit as a physical solver. No parameter tuning on the third grid.

## Independent readback

Raw coefficients and both compact spectra, the weak field direction, baseline and perturbed fields, field-only solution, four group corrections and all variants are preserved in NPZ. Direct reconstruction uses explicit expanded radial polynomials, angular functions, trace reversal with the actual background, and contravariant fluid coefficients, not the assembled residual matrices. Reconstruct relative errors for all variants, predicted/observed displacement gain, group correction norms and their signed projections at the original 25-angle test grid and at a disjoint 31-angle grid with 6/4/4 radial points. Independently evaluate strong residuals with analytic source jets for baseline and fixed Euler x10 variant on the third grid (baseline only at p6). The analytic source uses the same numerical background jets; this verifies implementation, not an independently derived Einstein-fluid operator.

Additional matter diagnostic: at 19 angles and 3 core/3 collar points evaluate delta e, delta p, delta u and delta T using H_Lagr=h+L_xi g, D=-P^{ab}H_Lagr_ab/2, delta e=(n+2p)D-xi^a partial_a(n+p), delta p=2pD-xi^a partial_a p, delta u=u(u H_Lagr u)/2 - xi.partial u + u.partial xi. The Lagrangian log-enthalpy variation is chi D, chi=1-1/(1+2K n). Use the circular background velocity to check delta u^{r,theta}=-i u^t(W-m Omega) xi^{r,theta}, Omega=u^phi/u^t in t' units. Independently compare delta G-8pi delta T to the inherited raw Einstein residual. These are coordinate-gauge Eulerian quantities, not gauge-invariant observables or proof the weakest direction is a physical mode. Their relative errors depend on manufactured reference amplitudes.

References for partial condition-number context: Arioli, Baboulin and Gratton, A Partial Condition Number for Linear Least Squares Problems, SIAM J. Matrix Anal. Appl. 29 (2007), 413-433, https://doi.org/10.1137/050643088; Baboulin et al., Computing the conditioning of the components of a linear least-squares solution, https://icl.utk.edu/files/publications/2007/icl-utk-319-2007.pdf. The present fixed-hard-data RHS map and whitening are derived above, not claims from those papers about GR.

## Results

| Case | Column-scaled LS condition | Field-normalized LS condition | Metric RHS gain | Displacement RHS gain | Gain ratio | Hard-feasible core xi fit |
|---|---:|---:|---:|---:|---:|---:|
| radial p6 | 128177.27 | 1051021.8 | 14.889809 | 1563.5208 | 105.0061 | 2.9523919e-06 |
| radial p8 | 4808815.8 | 2730677.6 | 16.54125 | 1994.7876 | 120.59473 | 6.726261e-08 |
| angular p8 | 4808815.8 | 686852.3 | 14.676376 | 431.27713 | 29.385806 | 3.0962332e-05 |

| Case | Variant | Core metric error | Core xi error | Collar xi error | Original-weight test residual | Field LS condition |
|---|---|---:|---:|---:|---:|---:|
| radial p6 | base | 0.00043566213 | 0.11728202 | 0.057131181 | 0.0012939593 | 1051021.8 |
| radial p6 | Euler_x0.1 | 0.00083688208 | 0.26216404 | 0.29617514 | 0.0019909282 | 2613557.5 |
| radial p6 | Euler_x10 | 0.00016004475 | 0.0068411566 | 0.0044466569 | 0.001304013 | 211958.57 |
| radial p6 | Euler_x100 | 0.00015030513 | 0.0018135129 | 0.0043970558 | 0.001314557 | 87031.29 |
| radial p6 | no_reduced | 0.00030907822 | 0.067061377 | 0.043938912 | 0.0017130781 | 1091733.5 |
| radial p6 | gauge_x10 | 0.00075778672 | 0.1619278 | 0.070903659 | 0.0013889812 | 2971113.9 |
| radial p6 | Einstein_x10 | 0.0010723533 | 0.18083759 | 0.26575327 | 0.0028395749 | 2908556.8 |
| radial p8 | base | 8.1414921e-06 | 0.0035850823 | 0.0023906953 | 6.1078283e-05 | 2730677.6 |
| radial p8 | Euler_x0.1 | 4.0815847e-05 | 0.010809414 | 0.0092237146 | 0.00011684683 | 7382901.9 |
| radial p8 | Euler_x10 | 2.4534347e-06 | 0.00024052665 | 0.00030023663 | 6.3819222e-05 | 549311.93 |
| radial p8 | Euler_x100 | 2.3726099e-06 | 7.1958068e-05 | 9.4717061e-05 | 6.4219244e-05 | 221254.45 |
| radial p8 | no_reduced | 7.4680597e-06 | 0.0021418945 | 0.0018107579 | 0.00010324037 | 2819627.7 |
| radial p8 | gauge_x10 | 1.2617759e-05 | 0.0042168068 | 0.0022221812 | 6.5569841e-05 | 11854914 |
| radial p8 | Einstein_x10 | 3.7878548e-05 | 0.0064045318 | 0.0091701287 | 0.00013013032 | 8252657.7 |
| angular p8 | base | 0.0014175093 | 0.082370052 | 0.094660979 | 0.0075309373 | 686852.3 |
| angular p8 | Euler_x0.1 | 0.010327912 | 0.3373992 | 0.6565919 | 0.045031759 | 1863715.7 |
| angular p8 | Euler_x10 | 0.0011651334 | 0.0059981244 | 0.0084836348 | 0.0072520816 | 138187.09 |
| angular p8 | Euler_x100 | 0.0011913573 | 0.0042711066 | 0.015500615 | 0.0073039095 | 54645.478 |
| angular p8 | no_reduced | 0.00071119996 | 0.04143476 | 0.060442353 | 0.014777575 | 708948.68 |
| angular p8 | gauge_x10 | 0.0017135344 | 0.095398696 | 0.13238292 | 0.0093742819 | 3041225.5 |
| angular p8 | Einstein_x10 | 0.014190878 | 0.25052832 | 0.54773592 | 0.040128431 | 2079413.3 |

| Case | Original field replay max difference | Gain perturbation relative error | Field QR orthonormal error | Direct field readback error | Third grid analytic residual (base) |
|---|---:|---:|---:|---:|---:|
| radial p6 | 9.4041621e-11 | 1.7187208e-09 | 7.4334895e-08 | 1.8762769e-14 | 0.0011862589 |
| radial p8 | 4.2767256e-10 | 7.7295105e-11 | 7.2531368e-06 | 1.1938367e-14 | 4.1696429e-05 |
| angular p8 | 1.93646e-09 | 5.263628e-09 | 5.4753859e-06 | 2.6167957e-13 | 0.0067145475 |

| Case | Original core xi error | Euler x10 third grid core xi error | Euler x100 third grid core xi error | Base third-grid residual | Euler x10 third-grid residual |
|---|---:|---:|---:|---:|---:|
| radial p6 | 0.11486804 | 0.0062866787 | 0.0017608497 | 0.0011862589 | not sampled |
| radial p8 | 0.003263527 | 0.00021385224 | 6.5818867e-05 | 4.1696429e-05 | 4.322838e-05 |
| angular p8 | 0.07917385 | 0.0052972936 | 0.0042686325 | 0.0067145475 | 0.0064780019 |

| Case | Einstein signed core-xi share | Reduced share | Gauge share | Euler share | Vector decomposition defect |
|---|---:|---:|---:|---:|---:|
| radial p6 | 0.80581428 | 0.17560566 | 0.019244224 | -0.00066416911 | 1.0286588e-09 |
| radial p8 | 0.84082319 | 0.17393477 | -0.014853821 | 9.5861859e-05 | 1.5219289e-08 |
| angular p8 | 0.79194964 | 0.21101483 | -0.00016662737 | -0.0027978439 | 9.2394168e-11 |

| Target | Region | Variant | Density error | Velocity error | Stress error | Lagrangian log-enthalpy error |
|---|---|---|---:|---:|---:|---:|
| radial | core | base | 0.0010766439 | 0.0038656734 | 0.0002287356 | 0.0012689335 |
| radial | core | Euler_x10 | 0.00010683062 | 0.00026642644 | 1.5193098e-05 | 0.0001545988 |
| radial | core | Euler_x100 | 7.0848437e-05 | 9.3328911e-05 | 6.8507481e-06 | 6.390755e-05 |
| radial | fluid | base | 0.0010763873 | 0.0046724406 | 0.00024936298 | 0.0011348944 |
| radial | fluid | Euler_x10 | 0.0001491918 | 0.00054044603 | 3.1021768e-05 | 0.00019944854 |
| radial | fluid | Euler_x100 | 5.5969571e-05 | 0.0001526076 | 1.1961184e-05 | 8.5849216e-05 |
| angular | core | base | 0.029284703 | 0.084173308 | 0.027979068 | 0.14059123 |
| angular | core | Euler_x10 | 0.0023905014 | 0.0062088063 | 0.0023482461 | 0.013855943 |
| angular | core | Euler_x100 | 0.0040141139 | 0.0047673573 | 0.001954666 | 0.012170211 |
| angular | fluid | base | 0.043545395 | 0.22803873 | 0.035387727 | 0.20188262 |
| angular | fluid | Euler_x10 | 0.0054463233 | 0.01459511 | 0.0038976841 | 0.019146744 |
| angular | fluid | Euler_x100 | 0.010904629 | 0.02475382 | 0.0077809776 | 0.033263805 |

The field-only fit with all hard rows has radial p8 core displacement error 6.72626e-8, essentially the predecessor outer-only value 6.70612e-8. Thus the extra projected surface rows alone cannot explain the original .00358508 error. Field whitening does not remove it: the prior and newly computed field solutions match within the measured replay errors above. Even though coefficient conditioning changes (and worsens for radial p6), the output-specific gain is invariant to the basis at the tested precision. In p8 radial the gains are 16.54125 metric and 1994.78764 displacement; exact perturbation of the weighted RHS in the worst direction confirms the latter. These gains use target-normalized relative output norms, so their comparison is conditional on those reference scales. Field whitening itself is ill-conditioned at high p; its QR-derived orthonormality defect is recorded rather than asserted to be at roundoff.

The weakest field-normalized directions have substantial collar displacement but very small metric amplitude; e.g. radial p8 relative collar displacement norm .6230 versus collar metric .001960. This is a finite singular direction of the fixed-frequency forced operator, not a gauge-invariant fluid mode. The measured corotating frequency is approximately .557174-.08i in normalized units, not zero. Coordinate velocity and stress outputs of the weak directions are nonzero; this is not a proof of absence of gauge contamination.

At both radial resolutions Euler x10 and x100 lower field errors while modestly increasing original-weight test residual. The angular p8 Euler x10 improves both core and collar displacement, and original-weight residual decreases .00753094 -> .00725208 on the prior test grid. Euler x100 improves the core further but worsens collar displacement, density, pressure, velocity and stress relative to x10; therefore do not promote it as globally optimal. Downweighting Euler to .1 and upweighting Einstein or gauge give important negative controls. The reduced residual is not independent of the original Einstein and gauge equations, and removing it changes the objective. These are numerical trade-offs at a fixed frequency, not physical changes to the Einstein-fluid equations.

The residual-source correction from the hard-feasible field fit is dominated in norm by the Einstein block in the radial tests (radial p8 core xi correction .00308851, reduced .000872811, gauge .000113238, Euler .00000679563). Signed shares above include interference. This supports residual imbalance/weak observation rather than simple inability to represent displacement or arithmetic roundoff in the original solve. It does not establish a continuum coercivity theorem or uniqueness of the causal explanation.

Independent third-grid readback evaluates actual reconstructed fields and analytic source residual. The maximum matter stress split discrepancy across 684 point/tag checks is 1.6663048e-17, and the maximum circular-background velocity identity discrepancy is 2.4556641e-18. All 21 variants are retained. The first direct readback failed an import-name collision (audit.py from another artifact) and the first one-point matter import probe missed the old alias; explicit source-file import and alias correction restored the intended routines. No science result from those failed runs was used. The full existing native suite passed 406, skipped 6, failed 0 in 50.60 s.

## Claim boundary and next step

At fixed W, retain Euler x10 as a **research candidate**, not a production weight. It improves both tested target families and both matter regions; x100 is a counterexample to selecting weights from one output alone. The high-order angular field and strong residual remain finite, and axis equilibrium and curved radiation errors are unresolved.

The next bounded unit should construct a diagnostic frequency-dependent homogeneous singular spectrum, using target-independent sampled field scales and a consistently rebuilt same-identity exterior map at each complex frequency. Use base and Euler-balanced weights as distinct residual norms, track minima and their sensitivity to L/p, and separate residual-gauge directions from matter/spacetime responses. Do not classify a pole from a single near-null direction or permit weight-dependent physical frequencies. A further L/p refinement of the balanced forced control should accompany any candidate near-zero mode check. Formal acceptance still requires G21 and the frozen G23 criteria (actual curved outgoing conditions, physical/gauge discrimination and independent time-domain validation).

No production activation, no change of G22 data or previous evidence, no physical homogeneous modes, no curved outgoing boundary proof or G21 closure. Native subagents unavailable (NOT_RUN); local execution plus independent algebra, source and field reconstructions. The existing full-GR native suite is rerun.

## Replay

From repo root, locked G22 packet directory and fresh output folder:

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_stability
python3 "$d/controls.py" "$OUT/controls.json"
python3 "$d/stability.py" "$G22_PACKET_ROOT" "$OUT"
python3 "$d/readback.py" "$G22_PACKET_ROOT" "$OUT" "$OUT/readback_radial_p6.json" radial 6
python3 "$d/readback.py" "$G22_PACKET_ROOT" "$OUT" "$OUT/readback_radial_p8.json" radial 8
python3 "$d/readback.py" "$G22_PACKET_ROOT" "$OUT" "$OUT/readback_angular_p8.json" angular 8
python3 "$d/matter_audit.py" "$G22_PACKET_ROOT" "$OUT" "$OUT/matter_radial.json" radial
python3 "$d/matter_audit.py" "$G22_PACKET_ROOT" "$OUT" "$OUT/matter_angular.json" angular
python3 scripts/validate_full_gr_epoch.py --live
~~~
