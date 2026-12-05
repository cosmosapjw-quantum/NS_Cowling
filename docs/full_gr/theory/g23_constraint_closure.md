# G23: subsidiary-compatible finite collar via constrained physical residuals

Parent fb9445b20849adbdb349f807ba1c3a196bc821d1 (tree 4118a7fcdeebf942265437b1be44bff531ec49e7). Development within G23 only. G21 remains PARTIAL_SCOPED, G23 BLOCKED_DEPENDENCY, formal next_node null. No accepted rapid full-GR poles, no new DAG node, no frozen acceptance criterion is promoted.

## Contract and derivation

Use signature (-,+,+,+), x=r_iso/r_e, t'=ct/r_e, W=omega r_e/c=1.15-.08i and exp(i m phi-i W t'), m=2. Consume the G22 BU0_401 and BU8_401 equilibria and the predecessor finite corrected tensor DtN at x_i=1.25, with the unchanged 13-field collar, 10-field vacuum gap, smooth common-chart interface, and helicity harmonics. The inner cut is at x=X(theta)-.18, not the stellar center. The outer map is not the true curved infinity radiation condition.

Let F=G-8 pi T (geometrized units; 8 pi G_N/c^4 in physical units), E=delta F, Z_b=nabla^a psi_ab, psi=h-g tr_g(h)/2, Q_ab=(nabla_a Z_b+nabla_b Z_a-g_ab div Z)/2, D=E-Q. For the fixed common-chart surface with [Z]=0, J_b=[n^a nabla_a Z_b]=2 n^a[Q_ab]. The previous off-shell identity includes the variation of the background Einstein residual. For the normal Einstein projection use

    delta(n^a F_ab)=n^a E_ab + delta n^a F_ab,
    delta n^a=-g^{ac}h_cd n^d+n^a h_nn/2.

This is a covector projection in the fixed embedding, not all moving-surface Gauss-Codazzi data; the normal-normal scalar additionally varies its second normal. For a smooth common first jet the geometric normal Einstein jump should already be small. We include this covector jump in the residual and independently retain the Z reconstruction and E-D-Q identity errors. A Wolfram orthonormal-frame calculation checked the normal contraction identity. The inherited finite inner and external data are not claimed to ensure a continuum subsidiary uniqueness theorem.

The old square solver enforces a projected reduced PDE with artificial control data. Replace the bulk and surface regular Euler equations by an overdetermined physical residual fit while keeping the same representation and matching conditions. With H x=b exact hard rows and residual operator R, use SVD of row-normalized H. Obtain its minimum-norm particular solution x_p and orthonormal null basis Q. Then solve

    y = argmin ||R Q y - (f-R x_p)||_2,
    x = x_p+Q y

with SVD least squares (not normal equations). This is a finite method, not a theorem of convergence or a physical unconstrained eigenproblem. Hard rows: inner fluid trace, one preserved metric drive amplitude (metric case), common first-jet continuity of psi at the stellar surface, full derivative map and projected gauge constraint at the matching sphere. In the manufactured and fixed-inner variants all inner trace components are hard. The closed variant adds projected inner Z and surface J; the fixed-inner-Euler variant also adds projected regular surface Euler. Rank, feasibility, stationarity, and full residuals are tested. No row is silently dropped in the tested cases. The normal-E jump is a soft residual, not a set of extra rank-dependent hard rows.

R contains Cartesian helicity component norms of original and reduced Einstein equations, Lorenz gauge, regular Euler in matter, surface Euler, inner gauge, surface flux jump, and varied normal E jump. Use fixed dimensionless weights (E 1, D .5, Z 2, Euler 1, inner Z 2, J 1, normal E 1); bulk angular quadrature with uniform radial sample averaging, surface angular quadrature. The norms are dimensionless coordinate/helicity diagnostics, not invariant energy norms or a comparison of physical unit magnitudes. Training samples are interior Chebyshev nodes with 20 angular quadrature nodes; independent test samples have radial fractions .173,.427,.761 and 25 angular nodes. Here the strong residual is evaluated before angular projection. The independent test's vector-projected residual need not equal the hard constraint on the original quadrature, a useful indicator of unresolved angular leakage.

## Analytic spherical manufactured control

For ds^2=-N^2 dt'^2+A^2 dx^2+B^2 dOmega^2 and Y=sin^2(theta) exp(2i phi), use S_A=epsilon_A{}^B D_B Y and S_AB=D_(A S_B). On the unit sphere D^A S_A=0, trace S_AB=0, D^B S_AB=-[l(l+1)-2] S_A/2. For l=m=2 define

    psi_tA=N^2 f S_A,
    psi_AB=i W B^2 f S_AB/2,
    all other psi_ab=0.

The angular divergence cancels the Fourier time derivative and the other components vanish by axial transversality/trace. This holds for arbitrary static spherical lapse and radial metric; it is not an assertion that the metric or perturbation solves the homogeneous Einstein equations. The explicit S amplitudes are (2i sin(theta), -2 sin^2(theta) cos(theta)); S_theta,theta=2i cos(theta), S_theta,phi=sin^3(theta)-2sin(theta), S_phi,phi=-2i sin^2(theta)cos(theta). Direct covariant differentiation on a separate analytic metric at 3 points and 3 stencil steps verifies the identity.

On BU0 take the equatorial background radial N^2 and B^2 and f=[4(x-a)(b-x)/(b-a)^2]^3, a=X(pi/2)-.18 and b=1.25; displacement is zero in this manufactured field. The analytic target is nontrivial across the stellar surface and vanishes with radial derivatives at the artificial boundaries. Generate continuous forced Einstein and Euler sources by independently finite-differencing the analytic coordinate field (step .0005), not by multiplying the discrete trial coefficients by R. The tiny residual of the reference analytic Lorenz field on the tabulated background and its source jumps are retained as targets; the MMS is not a homogeneous mode, nor an independent matter EOS verification. The coefficient reference is its angular projection at radial nodes; compare relative coefficient error and full test residual. Context on axial harmonics: Gerlach and Sengupta, PRD 19 (1979) 2268, https://doi.org/10.1103/physrevd.19.2268; Passamonti et al., https://arxiv.org/abs/gr-qc/0407108, angular definitions around eq. (22). For harmonic boundary constraint context see Rinne et al., https://arxiv.org/abs/0704.0782. These do not certify the new finite solver.

## Executed results

Four main configurations: BU0 MMS L4 n7 and n11, BU8 driven L4 n7 and L6 n11. Two drives per BU8 configuration, fluid or metric, giving six main cases with both soft and closed fits, and an additional low-resolution replay with two fixed-inner variants per drive. Maximum 1265 unknowns; closed hard constraints have full row rank in all cases, the LS rank is the full hard-nullspace dimension. The two-thread preliminary replay failed the predecessor's exact-row equality assertion; reran all main work with one BLAS thread and kept that strict identity contract. Native subagents unavailable (NOT_RUN); local computation used two independent processes.

BU0 exact analytic metric gauge residual is at most 5.98e-13 at the finest check. In BU0 MMS the closed relative coefficient error goes from .0839634 at n7 to .000436759 at n11; weighted off-grid residual goes from 12.7818 to .0907520. The full off-grid surface flux residual against its manufactured target is 3.32e-11 and 2.55e-10. The fine weighted training residual .003573 and independent residual .09075 differ; the latter is the honest generalization diagnostic. These values are residuals against the nonzero manufactured source; zero targets are used in driven BU8.

For BU8 the prior square response is recalculated, not guessed from its summary. The default closed fit changes other artificial metric cut coefficients while preserving the fluid cut and the one metric drive amplitude; it is a changed finite boundary problem. The fixed-inner ablation below is crucial: preserving all original cut data gives some improvement in fluid drive, but the metric-drive off-grid weighted residual is WORSE than the original. Thus the large default improvement cannot be attributed solely to new discretization. The fixed-inner-Euler variant makes the projected surface Euler row exact on the training quadrature but not the full pointwise equation. No residual is reclassified as a new AC pass.


| Model | L | n | drive | original test weighted residual | soft | closed | closed test J | closed test inner Z |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| id_BU0_401 | 4 | 7 | mms | 13.645551 | 12.776202 | 12.781763 | 3.321903e-11 | 2.1635748e-13 |
| id_BU0_401 | 4 | 11 | mms | 0.089317339 | 0.090689529 | 0.090751955 | 2.5536989e-10 | 3.4965874e-13 |
| id_BU8_401 | 4 | 7 | fluid | 5.2116436 | 0.67477146 | 0.69416224 | 0.10170534 | 0.013248186 |
| id_BU8_401 | 4 | 7 | metric | 4.8936975 | 0.81328075 | 0.84091955 | 0.17665015 | 0.018113857 |
| id_BU8_401 | 6 | 11 | fluid | 10.435448 | 0.41902623 | 0.42530847 | 0.034289466 | 0.017536773 |
| id_BU8_401 | 6 | 11 | metric | 10.256867 | 0.54749393 | 0.64327543 | 0.062615195 | 0.017439423 |

| BU8 L4 n7 drive | fixed-inner test weighted residual | fixed-inner + projected Euler | test surface J (last) | test projected Euler (last) |
|---|---:|---:|---:|---:|
| fluid | 1.0952393 | 1.1475245 | 0.070228104 | 0.012829274 |
| metric | 5.9646292 | 5.965338 | 0.42150559 | 0.0021168194 |

## Scope of conclusion and next step

The new constrained least-squares method produces a nontrivial forced spherical control, with convergent sampled coefficient accuracy and physical source residual, and enforces the selected finite inner gauge and surface flux projections together with the restricted DtN and first jet. It substantially lowers some BU8 strong residuals but changes artificial inner metric control data. Full BU8 flux and inner gauge leakage, regular Euler residual, physical homogeneous closure, and actual curved outgoing radiation remain unresolved. The SVD condition number of the fine BU8 reduced LS operator is ~3.44e5; no proof of continuum stability is made. The direct saved-field readback uses independently reconstructed Chebyshev coefficients rather than applying the assembled matrices, but the same physical point operator. It is an implementation check, not a separate GR formulation or native-agent review.

Next discriminating development: fix physical inner data through central regularity or a verified interior trace map; use oversampled angular constraints/adaptive trial-test resolution and keep exact fluid surface and normal Einstein projections under a rank-consistent formulation. Compare fixed-data residual convergence to the original formulation; only after that attempt actual homogeneous modes and the curved outgoing tensor map. G21 remains a separate formal dependency.

## Replay

From repository root, use locked G22 packets and fresh output directory. One BLAS/OpenMP thread per process is required for strict predecessor replay. Use:

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_closure
python3 "$d/closure.py" "$G22_PACKET_ROOT" "$OUT/BU0_mms_4_7.json" id_BU0_401:mms:4:7
python3 "$d/closure.py" "$G22_PACKET_ROOT" "$OUT/BU0_mms_4_11.json" id_BU0_401:mms:4:11
python3 "$d/closure.py" "$G22_PACKET_ROOT" "$OUT/BU8_driven_4_7.json" id_BU8_401:driven:4:7
python3 "$d/closure.py" "$G22_PACKET_ROOT" "$OUT/BU8_driven_6_11.json" id_BU8_401:driven:6:11
python3 "$d/closure.py" "$G22_PACKET_ROOT" "$OUT/BU8_ablation_4_7.json" id_BU8_401:driven:4:7 --ablation
python3 "$d/readback.py" "$G22_PACKET_ROOT" "$OUT/readback.json"
python3 scripts/validate_full_gr_epoch.py --live
~~~

Readback consumes tracked scientific data by default. The final code reuses the predecessor baseline matrix within each run and additionally computes a projected Euler diagnostic for ablation; the replay of both main low-resolution BU8 cases exactly matched all prior scalar metrics. Older main target_norms dictionaries lack the optional added projected_surface_Euler key; compare common numerical fields. No full fine-campaign reexecution with the final refactor is asserted. Raw NPZ arrays represent coefficient vectors in the documented mode and radial order; NPZ byte identity is separate from numerical equivalence.
