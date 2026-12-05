# G23: restricted tensor DtN coupled to a full-meridian fluid collar

Parent ad58279d93e53f2bedf450566a795d179103a0ea (tree 7baf1f9971adef249e8cb45fa1e8b33374a6a006). This is finite G23 development, not a new frozen DAG node or an accepted rotating-star pole. G21 remains PARTIAL_SCOPED, G23 remains BLOCKED_DEPENDENCY, and official next_node remains null.

## Physical and numerical contract

Use signature (-,+,+,+), x=r_iso/r_e, t'=ct/r_e, W=omega r_e/c=1.15-.08i, exp(i m phi-i W t'), m=2. Use G22 BU0_401 and BU8_401 locked equilibria, not a substituted background. The inner region contains the ten trace-reversed metric components plus three spatial displacement components. Use the existing normalized Euler, linearized Einstein, and matter perturbation operators, including metric conversion h=psi-g tr_g(psi)/2. The gap contains ten vacuum metric components. A finite artificial inner surface at x=X(theta)-d replaces the true stellar center, d=.18; X is the actual oblate surface root. The gap joins the previous finite tensor shell at x_i=1.25. There is no central regularity or true asymptotic radiation proof. Source fields on the inner cut are artificial.

The full meridian uses helicity tensor harmonics from the predecessor, and spatial Cartesian helicity vector components with scalar azimuth k=m-s_A. For vectors use the flat spherical inverse metric applied to the constant Cartesian covector basis. Only the scalar equatorially symmetric G22 background is reflected across the equator; the Fourier tensor and vector perturbations are not forcibly reflected. Associated Legendre functions and exact angular derivatives are used, with Gauss-Legendre integration (20 or 24 nodes). Both radial regions use Chebyshev-Lobatto collocation. The original interior equations and regular Euler surface rows are projected onto these finite harmonic bases. Metric and radial derivative continuity are imposed at the common-chart stellar surface. These imply matching of the tangential first derivatives and the fixed-embedding Darmois geometry in the smooth common chart. This does not establish the second-jet gauge flux jump or physical bulk gauge closure.

For the collar x=X+d s, s in [-1,0]. For the gap let A=x_i-X-d and use x=X+d s+A(3s^2-2s^3), s in [0,1]. Then b=x_s=d at both gap endpoints and b>0 on the gap in the tested data. The common endpoint slopes avoid projecting a variable 1/b factor across a truncated harmonic basis at the surface and the spherical DtN interface. A linear chart was explored but its projected first-derivative matching had a large unprojected defect.

For a physical-coordinate basis f(x,theta) and radial coefficient u(s), q=-x_theta/b, partial_x=b^-1 partial_s and partial_theta|x=partial_theta|s+q partial_s. The mixed jet is

    (fu)_{x theta}=f_{x theta}u+
        (f_theta/b+q f_x+q_s f/b)u_s+(q f/b)u_ss.

Here q_s=-b_theta/b+x_theta b_s/b^2 and q_theta|s=-x_theta_theta/b+x_theta b_theta/b^2. Wolfram independently checked the commuting coordinate derivatives and the pure angular second derivative chain rule. The first implementation incorrectly divided q f_x by b in the mixed derivative. It was detected by directly inverting the physical map and finite-differencing the coordinate fields (including a separate vacuum tensor-operator comparison), then corrected and the full scientific campaign reexecuted. The red audit is explicitly invalid evidence for physical solutions and is preserved for reproducibility. The final jet audit uses four positions per background, both hemispheres, three stencil steps. The finest maximum relative spatial jet error is 1.10846e-7; the maximum vacuum original Einstein operator comparison is 5.80e-16 (also check reduced and gauge). Red finest maximum jet error .70045 and original vacuum mismatch .01090. The metric chart comparison at the join is within roundoff.

## Coupling and independent algebraic construction

Let A be the square reduced collar/gap discretization with unrestricted inner metric boundary coefficients b, fixed fluid forcing f, the common surface matching rows and the previous corrected full derivative matrix T at the matching sphere. Let B insert the inner metric boundary data and J extract the outer trace. At the tested nonzero complex frequency solve x=A^-1(B b+f). The preceding projected gauge C and orthonormal kernel H satisfy C H=0 and T H is the restricted exterior derivative map. At L=8 these have shapes C:32x70, H:70x38, T H:70x38. For L=4,6 reproduce the previous exterior rows before using the saved operators. For BU8 L=8 directly consume the locked previous operator data.

A full fixed inner metric trace need not be compatible with C J x=0. Let M=C J A^-1 B. When M has full row rank, solve for the minimum Euclidean-norm change to prescribed reference b0:

    b=b0-M^+ C J A^-1(B b0+f).

This is a Schur elimination, not a projection of the solved outer metric. It preserves K^dagger b=K^dagger b0 for an orthonormal basis K of ker M. Independently solve the square bordered system with x, external amplitudes a, and inner metric control b as unknowns, explicitly using J x=H a and J' x=T H a, where J' extracts the radial derivative. Use the same complementary inner data. Algebraic equivalence holds when A is invertible and M has full row rank. Neither construction proves well-posedness of the continuum BVP, nor selects physical central data. Controls are numerical Dirichlet amplitudes, not material sources or central regularity conditions.

Two fixed artificial drives: a smooth single fluid-displacement harmonic at the inner cut with metric reference zero, and a single Cartesian metric harmonic with fluid cut data zero. For each configuration compare the Schur and bordered systems. A historical hybrid trace replacement test changes only the outer trace of the constrained solution to the projection of the *unrestricted* trace; its residual is named naive_postprojection_scaled_residual. In the L8 replay also perform the strict baseline-only negative control: project the unrestricted trace while retaining all other unrestricted fields and b0. This separates boundary-only projection from a coupled recomputation.

## Executed results

Seven configurations, two drives each, 14 coupled cases; 14 unrestricted response solves and 14 bordered comparisons (each response solve has multiple right-hand sides). The largest system is BU8 L=8,n=11: 1771 collar/gap coefficients and 1879 monolithic unknowns (38 exterior amplitudes and 70 inner controls). Constraint ranks 16,24,32 at L=4,6,8. The control-map condition number is a condition of M, not of the full PDE discretization.

The final numerical table below uses the stored corrected campaign. Algebraic residuals are row-scaled; sampled strong residuals are evaluated at two interior radial collocation nodes per region and all angular quadrature points before angular projection. They are Euclidean norms of coordinate components divided by the sampled metric-amplitude norm, not invariant energy norms, relative PDE operator errors, or independent off-grid bounds. The regular Euler surface residual uses the same metric-amplitude normalization; its scale for fluid-driven solutions need not be comparable to that for metric-driven solutions. The dimensional equations are in the normalized x,t' units. Surface jumps use direct fixed-embedding geometry and independent covariant differentiation of the trace-reversed metric. The surface flux jump is not an imposed row.


| Model | L | n | Drive | M condition | surface flux jump | interior original E | gap original E |
|---|---:|---:|---|---:|---:|---:|---:|
| BU0 | 4 | 7 | fluid | 4.67503 | 0.232708 | 0.286957 | 0.127453 |
| BU0 | 4 | 7 | metric | 4.67503 | 0.0851438 | 0.000791879 | 0.000114155 |
| BU0 | 4 | 11 | fluid | 4.67557 | 0.250861 | 0.415126 | 0.131141 |
| BU0 | 4 | 11 | metric | 4.67557 | 0.00121921 | 0.000498437 | 3.53915e-06 |
| BU0 | 6 | 11 | fluid | 7.47788 | 0.254773 | 0.0799542 | 4.109e-06 |
| BU0 | 6 | 11 | metric | 7.47788 | 0.00121921 | 0.000498437 | 3.53915e-06 |
| BU8 | 4 | 7 | fluid | 28.0864 | 11.2147 | 35.0942 | 2.15164 |
| BU8 | 4 | 7 | metric | 28.0864 | 4.24116 | 4.18451 | 0.906561 |
| BU8 | 4 | 11 | fluid | 38.5975 | 5.6379 | 33.2111 | 2.63864 |
| BU8 | 4 | 11 | metric | 38.5975 | 3.7669 | 5.24098 | 1.1521 |
| BU8 | 6 | 11 | fluid | 161.658 | 3.19108 | 25.6339 | 2.72203 |
| BU8 | 6 | 11 | metric | 161.658 | 2.6991 | 14.6102 | 1.46497 |
| BU8 | 8 | 11 | fluid | 751.357 | 1.93871 | 21.95 | 1.98724 |
| BU8 | 8 | 11 | metric | 751.357 | 4.14296 | 22.1522 | 1.28428 |

## Scope of conclusion and follow-up

The rectangular predecessor DtN is now consumed by a coupled 13/10-component finite meridional solver without a posteriori projection of its outer trace. Full row ranks, Schur/monolithic agreement, continuous metric and first-jet junction and saved-field readback provide implementation evidence. Numerical BVP physical closure is NOT demonstrated: BU8 original and reduced strong residuals remain large and are not uniformly reduced by angular refinement; the normal Lorenz flux jump also remains finite. Even BU0 fluid-drive flux does not converge to zero in this range. The artificial inner metric controls may excite subsidiary modes, and large high-angular truncation error or conditioning are separate issues; do not infer which dominates without an additional study. The approximate exterior boundary is not a true curved tensor outgoing map. No free rotating eigenfrequency, damping rate, full-center solution, or new acceptance criterion is admitted.

Next bounded G23 work: derive and enforce a subsidiary-compatible collar boundary/flux system (including the normal Einstein projections and regular fluid surface) with an appropriately matched spherical manufactured/analytic control and a separately resolved angular residual. Test whether the inner control can be replaced by genuine central regularity without overdetermination. The observed rising singular-value condition is a diagnostic for the chosen artificial-control elimination. Do not merely raise L or assume surface flux closes. Curved outgoing tensor radiation and the G21 predecessor still need their own verification.

For physical background, see Detweiler and Lindblom, ApJ 292 (1985) 12-15, https://doi.org/10.1086/163127, on spherical relativistic nonradial stellar pulsations and center expansions, and Lindblom, Mendell, Ipser, PRD 56 (1997) 2118, https://arxiv.org/abs/gr-qc/9704046, on the specifically approximate near-zone radiation boundary. These are context, not validation of this 2D finite-collar formulation. The algebraic coupling is derived above and has no novelty or continuum theorem claim.

## Replay

From the repository root, set the locked G22 packet directory and fresh output paths. Use:

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_coupled_DtN
python3 "$d/audit.py" "$G22_PACKET_ROOT" "$OUT/jet_audit.json"
python3 "$d/couple.py" "$G22_PACKET_ROOT" "$OUT/BU0.json" id_BU0_401 --levels 4:7,4:11,6:11
python3 "$d/couple.py" "$G22_PACKET_ROOT" "$OUT/BU8.json" id_BU8_401 --levels 4:7,4:11,6:11,8:11
python3 "$d/couple.py" "$G22_PACKET_ROOT" "$OUT/BU8_L8_replay.json" id_BU8_401 --levels 8:11 --save-fields "$OUT/BU8_L8_fields.npz"
python3 scripts/validate_full_gr_epoch.py --live
~~~

The L8 replay is identical in every previously recorded numerical field and adds the strict baseline-only projection residual and raw coefficient data. NPZ container bytes can differ with ZIP metadata; verify numerical arrays and their shape/meaning rather than claiming a container hash is a numerical equivalence proof. The fields include both drives, x, base, a, b, the inner/gap coefficient blocks, matching trace/derivative, mode order, radial nodes, angular nodes and surface shape. The native agent tool is unavailable (NOT_RUN); two local CPU processes carried out the equilibrium lanes; no autonomous subagent run is asserted. Earlier failing results are retained only as preliminary diagnostics in the local backup and red audit.
