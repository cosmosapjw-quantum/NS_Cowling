# G23: constraint-compatible finite tensor exterior and outgoing-cap diagnostics

Parent cbbc45d14959f3adea4d880bd7ef0d8998b35ded, tree 0db98c6a70a4e872c612e016e003a8c6c4655b56. This is G23 development evidence; G21 is still partial, G23 is BLOCKED_DEPENDENCY, official next_node null. No stellar eigenvalues or frozen AC are promoted.

## Theory and discretization

Use (-,+,+,+), t'=ct/r_e, x=r_iso/r_e, W=omega r_e/c, exp(i m phi-i W t'). Let psi be the trace-reversed metric perturbation and Z_b=nabla^a psi_ab. For a smooth vacuum background the reduced tensor wave is -1/2(box psi+2 Riemann.psi). On a tabulated off-shell background retain the Ricci terms of the exact linearized reduced Einstein tensor D=delta G-Q, where Q_ab=(nabla_a Z_b+nabla_b Z_a-g_ab div Z)/2. Previous G23 derived div(delta G)=S[h;G], including the varied connection and inverse metric. This study reuses that tensor operator and separately tests the identity on actual solved exterior fields.

Flat-space compatible Fourier bulk: for a single Fourier symbol q=(-iW,i k), z=q^a psi_ab, lambda=q^a q_a, D=-lambda psi/2, Q=(q_a z_b+q_b z_a-eta_ab q^c z_c)/2. Hence 2 q^a Q_ab=lambda z_b and q^a(D_ab+Q_ab)=0 exactly in a commuting Fourier discretization. This was checked by Wolfram and independent local random complex symmetric tensors. It is NOT an exact curved collocation Bianchi proof.

For the global angular expansion, use constant Cartesian covectors e_t, e_+=(dX+i dY)/sqrt(2), e_-=(dX-i dY)/sqrt(2), e_z. Their spherical coordinate components carry exp(i s_A phi), s=(0,1,-1,0). A symmetrized Cartesian tensor pair A,B therefore has scalar azimuth k=m-s_A-s_B, not m. Use orthonormal associated Legendre functions P_l^{|k|}(cos theta) from |k| through L. Off-diagonal helicity pairs include 1/sqrt(2). The basis spans regular Cartesian tensor fields at the polar axis; the collocation uses Gauss-Legendre points away from coordinate poles. Use exact spatial jets of the covector basis, transform and project the full tensor and gauge operators, and solve the radial Chebyshev-Lobatto collocation problem. There is no artificial equatorial or meridional sector boundary. The norm used for diagnostics is a Euclidean helicity-coefficient or quadrature norm, not a physical invariant energy.

For Minkowski, each scalar helicity component obeys u''+2u'/x+[W^2-l(l+1)/x^2]u=0. At x=R impose the exact coordinate derivative map R_+=diag(W h_l^(1)'(W R)/h_l^(1)(W R)), excluding zeros of the denominator. This is the outgoing analytic continuation for complex W, not a demand for spatial decay on the real axis at negative Im W. Independent flat angular divergence matrices and analytical Hankel fields test the gauge kernel throughout the shell. The curved-shell calculations with this flat cap are explicitly approximate: actual G22 metric used on x in [1.25,R], not beyond R. The componentwise Sommerfeld condition is compared through analytical flat incoming Hankel amplitude; see Grote and Keller, SIAM J Appl Math 55 (1995) 280, https://doi.org/10.1137/S0036139993269266; Buchman and Sarbach, CQG 23 (2006) 6709, https://arxiv.org/abs/gr-qc/0608051, on constraint-preserving gravitational radiation conditions. These sources motivate the distinction between exact flat radiation and curved-boundary approximation; they do not certify this new boundary matrix.

## Gauge-compatible boundary alternative

At the boundary write the actual curved Lorenz trace as C0 u+C1 u'. Let V be the orthonormal weighted vector harmonic basis with azimuth k=m-s_A and angular cutoff L+1. Put P=V^dagger C1, F=V^dagger(C0+C1 R_+). If P has full row rank, the unique minimum Euclidean-norm correction of the radial-derivative matrix is

    R_c = R_+ - P^+ F.
    V^dagger(C0+C1 R_c)=0,
    (I-P^+ P)(R_c-R_+)=0.

These follow from P P^+=I. They enforce the projected gauge and leave the complementary Robin rows unchanged. They do NOT preserve every true physical radiation polarization, nor impose the true curved infinity condition; no well-posedness theorem or global pole claim is made. On flat exact outgoing Lorenz data the correction vanishes. Test all ranks and singular values directly. Compare three inputs: fixed flat outgoing seed with original R_+; closest normalized projection into the pulled-back flat cap gauge kernel with R_+; and R_c with the same seed or with the closest normalized projection onto the actual projected inner gauge kernel. Also record a cap-compatible least-squares input tradeoff. Inner projection CHANGES the inner Dirichlet trace; it is a diagnostic/restricted response map, not a solution for arbitrary prescribed stellar surface metric data. Use the reduced field equations unchanged in the bulk.

## Executed finite campaign and results

W=1.15-.08i (also signed conjugation in flat). Actual BU0_401 and BU8_401, m=2, full meridian with N_r=13,21; L=4,6; R=3.5,5.5; an extra BU8 L=8, N_r=21, R=3.5. Six flat configurations include m=0,1,2,-2. Fifteen configurations, each with original and corrected boundary solve for all inner trace columns. Largest 1470 unknowns (70 tensor harmonics); corrected projected vector rank 32 and inner admissible dimension 38. Three independent off-grid radial samples (.217,.483,.793 of the span) and an increased angular quadrature evaluate original strong Einstein, reduced strong and Lorenz residuals of both solutions. No angular projection of these diagnostic residuals. The preliminary run accidentally used some radial collocation nodes for the strong check; this was corrected, preliminary evidence excluded from final claims. Initial connector batch timed out before local work; local execution and later CAS/search calls succeeded. The source solver does not rely on a remote compute service for science. Native subagents unavailable (NOT_RUN); two local processes used for parallel lanes, not native agents.

Flat: the m=2,L=4 inner DtN relative error changes from 6.3244e-5 to 7.2768e-9 as N_r=13->21. Across the five fine flat cases the maximum error is 4.581e-8; independent gauge matrix difference and flat reduced operator errors are below 1e-11. Exact Hankel Lorenz kernel sampled throughout the shell has error below 1e-14. The flat seed has nonzero sampled linearized tidal curvature for m=2 (norm .22715), distinguishing this seed from a pure coordinate perturbation on Minkowski. The flat signed-frequency/azimuth reversal compares full response matrices after helicity conjugation, relative error 5.26e-15. At W real 1.15, R=3.5, Sommerfeld incoming amplitude ratios for l=2,4,6 are .10284,.49603,.96908; exact Hankel ratios are below 5e-15 over the 20 flat reflection controls (complex W included, where the ratio is not a real-frequency energy reflection). These are Cartesian component multipoles, not directly RWZ gravitational l labels.

| model | L | N_r | R | flat-cap projected bulk Z | corrected two-sided bulk Z | off-grid original Einstein residual (corrected) |
|---|---:|---:|---:|---:|---:|---:|
| BU0 | 4 | 13 | 3.5 | .0922042 | 1.15458e-5 | 4.42329e-5 |
| BU0 | 4 | 21 | 3.5 | .0916848 | 9.88726e-8 | 7.00675e-7 |
| BU0 | 6 | 21 | 3.5 | .0916848 | 9.88726e-8 | 7.00675e-7 |
| BU0 | 4 | 21 | 5.5 | .0693791 | 3.15819e-7 | 8.67411e-7 |
| BU8 | 4 | 13 | 3.5 | .0799042 | 1.28618e-4 | 9.62972e-4 |
| BU8 | 4 | 21 | 3.5 | .0794542 | 1.30532e-4 | 9.62262e-4 |
| BU8 | 6 | 21 | 3.5 | .0794415 | 1.03067e-5 | 1.53693e-4 |
| BU8 | 8 | 21 | 3.5 | .0794414 | 1.75758e-6 | 1.21439e-4 |
| BU8 | 4 | 21 | 5.5 | .0626680 | 1.11527e-4 | 4.12346e-4 |

For BU8 at L=8, the projected outer Lorenz residual is 3.91e-14, full outer residual 1.20e-9, full inner residual 2.22e-6 and independent off-grid gauge 9.04e-7. The unprojected fixed seed with R_c instead has bulk gauge .250427 despite the small outer gauge: outer correction alone is not sufficient. The selected two-sided inner trace overlap with the original normalized seed is .978195; its flat outgoing derivative defect is .136846 and flat cap trace gauge .075343. For comparison the original R_+ cap-kernel solution had flat cap trace gauge near roundoff but actual star join gauge .087405. The boundary operator changes by a finite amount; corrected R_c is NOT a certified outgoing stellar tensor DtN. Actual star-to-flat Cartesian metric mismatch norm at the BU8 join is .174497 at R=3.5 and .110329 at R=5.5. These are diagnostic norm values, not a uniform physical error bound.

On the solved corrected fields at L=6,N_r=21,R=3.5, two independent spatial samples and two stencil scales test off-shell Bianchi with a fixed .004 background geometry differentiation step. At the finer outer difference step .006, max Bianchi defect per field is 6.90e-10 (BU0), 3.94e-10 (BU8), 1.03e-13 (fine flat control). BU8 source per field is ~4.3e-6 to 4.6e-6, so discarding the background terms would be incorrect. This is a strong residual check of an interpolated solved field, not a proof of exact curved-grid compatibility. Off-grid reduced residual remains ~1.29e-4 at BU8 L=8, and does not decrease at the same rate as Z. The background differentiation floor and angular resolution need separate convergence work. No physical global homogeneous rotating-star spectrum admitted.

## Replay and next step

Run from the repo root with the pinned G22 packet directory and a fresh output directory:

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 artifacts/full_gr/G23_tensor_cap/shell.py "$G22_PACKET_ROOT" "$OUT/flat.json" flat
python3 artifacts/full_gr/G23_tensor_cap/shell.py "$G22_PACKET_ROOT" "$OUT/BU0.json" id_BU0_401
python3 artifacts/full_gr/G23_tensor_cap/shell.py "$G22_PACKET_ROOT" "$OUT/BU8.json" id_BU8_401
python3 artifacts/full_gr/G23_tensor_cap/shell.py "$G22_PACKET_ROOT" "$OUT/BU8_L8.json" id_BU8_401 --case 4 --save-operators
python3 scripts/validate_full_gr_epoch.py --live
~~~

BU8 L6 case reexecuted with exact JSON row equality. L8 reexecuted with all existing numerical fields and saved matrix entries exactly equal, then two additional operator arrays saved. The L8 JSON contains original/corrected Robin, both inner coordinate derivative maps, actual inner projected gauge and its orthonormal null basis, restricted DtN, cap trace gauge and selected traces. Kernel bases may differ by unitary transformations across implementations; compare subspaces and action, not arbitrary basis bytes. Next discriminating development: connect the restricted exterior map to the 13-field surface transmission without arbitrarily selecting an inner trace, and replace the flat asymptotic cap by a verified curved tensor radiation map (e.g. monopole curvature and backscatter first, then rotational multipoles) with actual gauge-compatible flux matching. Independent rotating evolution and G21 predecessor obligations remain.
