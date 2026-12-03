# G23: Lorenz normal-flux reconstruction from the coupled transmission solution

Parent 6b3dcf2425dd5c2668b8cf1f302e6db7d0d6dbed, tree 76b6ce426a88a0cef906024152ec45988bfe47d3. Continuation of G23 development, not admission of a new official DAG node. G21 remains partial and G23 remains BLOCKED_DEPENDENCY. All accepted rapid full-GR poles remain empty. No frozen acceptance criterion is changed.

## Surface derivative and geometric normal projections

Signature (-,+,+,+), t'=ct/r_e, x=r_iso/r_e, W=omega r_e/c, phase exp(i m phi-i W t'). Retain the G23 cold ideal fluid, common numerical background, finite meridional patches and exact prior manufactured boundary/forcing contract. The interface y=x-X(theta)=0 has k=dy, s=g^{-1}(k,k)>0 and outward n^a=g^{ab}k_b/sqrt(s). A jump is exterior minus interior.

Let psi=h-g tr_g(h)/2, Z_b=nabla^a psi_ab, Q_ab=(nabla_a Z_b+nabla_b Z_a-g_ab div Z)/2, E=delta(G-8 pi T) in the code's geometrized units and D=E-Q. On a common smooth background, if [Z]=0, then [nabla_a Z_b]=n_a J_b for J_b=[nabla_n Z_b], hence 2 n^a[Q_ab]=J_b. Therefore

    J_b = 2 n^a [E_ab-D_ab].

The identity needs consistent first/second derivatives, and E is not assumed zero in a forced manufactured problem. In SI units 8 pi multiplies G_N/c^4. Previous G23 established the distributional subsidiary source J delta_Sigma. This turn measures J from the original ten-metric/three-displacement finite solution; no independent subsidiary forcing is prescribed to that solution.

If the external perturbation is modified by Delta h=y^2 B(theta)/2, its surface value and all first derivatives vanish. At y=0 the second derivative change is k_a k_b B_cd. Thus

    Delta J_b = sqrt(s) (k^a B_ab - k_b tr_g B/2).

Choose B_ab=(k_a v_b+v_a k_b)/s, v_b=-J_b/sqrt(s). The bracket is exactly v_b, as checked both directly and with Wolfram. This cancels the manufactured analytical jump without altering the 20 surface rows or their rank. For nonzero y, angular derivatives of B are evaluated using five-point samples. The matched case modifies bulk forcing and external manufactured boundary data; it is NOT a repair of an already specified homogeneous eigenmode or a gauge transformation of an arbitrary physical perturbation. A free-mode scheme must obtain compatible bulk and boundary data, not insert a freely selected B.

For F=G-8 pi T, the fixed-embedding variation of the unit normal is dn^a=-g^{ab}h_bc n^c+n^a h_nn/2. Use surface tangent vectors e_t,e_theta=(0,X',1,0),e_phi; the geometric components are

    delta(F_na) = (n^b E_bc + dn^b F_bc)e_a^c,
    delta(F_nn) = n^b E_bc n^c+2 dn^b F_bc n^c.

For a non-fixed embedding additional displacement terms would be required. Here the same embedding is used and the matter-vacuum traction is directly evaluated with the analytic surface jets. Perturbing the normal matters on a numerically off-shell background even when the physical continuum source would vanish. The normal Einstein projections follow from the Gauss-Codazzi constraints for sheet-free matching (Mars and Senovilla, CQG 10 (1993) 1865, https://doi.org/10.1088/0264-9381/10/9/026; arXiv:gr-qc/0201054). The perturbed-hypersurface literature includes Mars, CQG 22 (2005) 3325, https://doi.org/10.1088/0264-9381/22/16/013. These sources support the geometric context, not the new numerical discretization or its accuracy. Winicour's harmonic-boundary discussion (arXiv:1203.2154, Eq. 7) supports the distinction between gauge propagation and boundary conditions; no continuum IBVP theorem for the present coupled star is asserted.

## Calculation

Use the unchanged G23 Darmois solver as the source of the bulk and junction assembly, adapted in a separate artifact. The locked predecessor is not edited. Both BU0_401 and BU8_401, W=.73+.5i, m=2; y in [-.18,0] and [0,.20], theta in [.62,1.13]. The central/one-sided original rule and a five-point rule (fourth-order centered interior, shifted near endpoints, not uniform global fourth order) are compared. N=9,13,17 points per coordinate and region, 23 N^2 unknowns. Three modes per case: common chart, relative-chart extension, and the matched second jet. Total 36 coupled solves. All junction residuals are evaluated independently by the existing nonlinear geometric differential and the Lorenz trace row.

Compute the trace reverse and its full second jet using the derivative of the inverse metric. Use the separate tensor covariant derivative implementation to reconstruct Z, nabla Z, Q and J. Compare E-D=Q and the independently implemented Z from Point.apply. The two-first-derivative diagnostic instead computes Z at nodes using the exact assembled first-derivative stencil, and differentiates this vector with the same rule. In the interior angular sample this ensures tangential differences of [Z] commute with transmission; it does not ensure that J itself vanishes. The separate two-derivative method does not commute exactly with the tangential first-derivative row. Preserve both errors.

Compute the normal projections of the analytical jets independently via nonlinear centered variations of G and the unit normal, and the actual linearized matter traction. This is an analytic surface test on the numerical equilibrium, not the corrected physical-normal projection of the computed numerical solution. Results use Euclidean norms of coordinate components (not invariant physical energies). The pointwise geometry finite-difference step and interpolation error are retained. Packet JSON/NPZ identities and source files are locked in the record.

## Results

At the 9 and 13 grids, original rule common/relative results exactly reproduce all seven comparison fields in the previous G23_darmois results (28 scalar comparisons per model, 56 total). The numerical Z value jump at the 17 grid is below 4.4e-12 even in the relative case, whereas the measured J is finite. At 17x17 using the five-point rule and direct second jets:

| case | analytic max J | solved max J | max J error | two-pass flux identity defect |
|---|---:|---:|---:|---:|
| BU0 common | 0 | 2.80564e-5 | 2.80564e-5 | 4.161e-11 |
| BU0 relative | 10.0548234 | 9.95764 | .097213 | 4.727e-11 |
| BU0 matched | 4.78e-15 | .0974855 | .0974855 | 3.251e-11 |
| BU8 common | 0 | 5.83658e-5 | 5.83658e-5 | 1.096e-10 |
| BU8 relative | 11.4063129 | 11.2862235 | .125514 | 9.808e-11 |
| BU8 matched | 5.11e-15 | .1333261 | .1333261 | 1.043e-10 |

The two-pass J itself remains finite in the matched solves (.0974254 BU0, .1568442 BU8). This is not a certificate of continuum gauge flux closure. The separate direct-jet flux identity defects for the matched BU0 and BU8 at N=17 are .06455 and .08590, respectively, despite small assembled Z jump; this is a discrete tangential-derivative consistency error, not a contradiction of the continuum identity. It falls from .7619/.9752 at N=9. The matched direct-jet numerical J residual decreases from .370566/.646090 (original rule, wider diagnostic) to .097486/.133326 at fixed N=17. It is about 0.97%/1.17% of the respective analytic relative-chart signal, and still large compared to the common-chart residual. Do not promote the flux-matched construction to physical Lorenz gauge closure. The largest tested system has 6,647 unknowns.

The normal projection audit (13 interior angular samples per model and mode) gives the following relative-chart controls. The properly varied normal and pullback are used on both sides. Values are max norms of the projected Einstein components (three tangent components and the nn scalar).

| model | raw normal-projection jump | correct geometric variation jump | nonlinear differentiation disagreement |
|---|---:|---:|---:|
| BU0 | 2.59137e-5 | 1.82660e-10 | 3.39937e-10 |
| BU8 | 7.10416e-4 | 6.24894e-7 | 4.08268e-9 |

The BU8 remaining geometric discrepancy is retained, not forced to zero. The traction variation jump is below 7.62e-10 in the tested surface jets. This separates numerical off-shell normal-projection effects from the finite Lorenz flux and the finite-discretization defect. The matched analytic geometry yields the same corrected projected jump as the original relative case.

## Replay and claim boundary

Run from repository root with pinned G22 packets and isolated output paths:

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 artifacts/full_gr/G23_flux/flux.py "$G22_PACKET_ROOT" "$OUT/BU0.json" id_BU0_401
python3 artifacts/full_gr/G23_flux/flux.py "$G22_PACKET_ROOT" "$OUT/BU8.json" id_BU8_401
python3 artifacts/full_gr/G23_flux/flux.py "$G22_PACKET_ROOT" "$OUT/BU0_wide.json" id_BU0_401 --order 4
python3 artifacts/full_gr/G23_flux/flux.py "$G22_PACKET_ROOT" "$OUT/BU8_wide.json" id_BU8_401 --order 4
python3 artifacts/full_gr/G23_flux/flux.py "$G22_PACKET_ROOT" "$OUT/BU0_projection.json" id_BU0_401 --levels 17 --analytic-audit
python3 artifacts/full_gr/G23_flux/flux.py "$G22_PACKET_ROOT" "$OUT/BU8_projection.json" id_BU8_401 --levels 17 --analytic-audit
python3 scripts/validate_full_gr_epoch.py --live
~~~

Initial output serialization used an escaped terminal newline; this was corrected without changing numerical values. No source or physical acceptance threshold was altered. Native subagents unavailable (NOT_RUN); local science lanes executed in parallel two processes, not native agents. Same-context equation/implementation review, independent tensor differentiation route and symbolic contraction are separate evidence types. The 36 cases are not a full rotating stellar spectrum. No arbitrary radiative cap, center/axis regularity, physical mode quotient or independent rotating time evolution is claimed. The next meaningful G23 development is a discrete-compatible constrained **bulk and outer tensor boundary** operator with controlled gauge forcing, and numerical Gauss-Codazzi reconstruction for the solved fields; it should not append four arbitrary flux rows to a square transmission problem. G21 still independently blocks official G23 admission.
