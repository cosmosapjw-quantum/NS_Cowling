# G23: off-shell Bianchi and Lorenz-constraint transmission

Scope: development continuation of G23 on parent e1c5cc13e5e40a4ae121b07bbadc1cb91d0b2cea. G21 remains partial, G23 is BLOCKED_DEPENDENCY and the formal next node is null. No frozen AC is promoted. The calculation diagnoses the subsidiary operator, not a rotating-star pole or an independently evolved Einstein-fluid solution.

## Derivation and interface contract

Signature (-,+,+,+), t'=ct/r_e, x=r_iso/r_e, Fourier factor exp(i m phi-i W t'), W=omega r_e/c. Let h be the covariant metric perturbation, psi=h-g tr_g(h)/2 and Z_b=nabla^a psi_ab. Define Q_ab = nabla_(a Z_b) - g_ab nabla^c Z_c/2. In the project's curvature convention,

    2 nabla^a Q_ab = box Z_b + R_b{}^c Z_c = L_b[Z].

For any smooth background (including an off-shell numerical metric), differentiating the contracted Bianchi identity, with all indices on G lowered, gives

    nabla^a delta G_ab = S_b[h;G],
    S_b[h;G] = h^{ac} nabla_c G_ab
               + g^{ac} delta Gamma^d_ca G_db
               + g^{ac} delta Gamma^d_cb G_ad.

Here delta Gamma^d_ca = g^{de}(nabla_c h_ae+nabla_a h_ce-nabla_e h_ca)/2. Write D=delta G-Q, retaining all Ricci-dependent terms in D. Then the exact off-shell identity is L[Z]+2 div D=2 S. The commonly used homogeneous subsidiary equation requires vacuum, D=0 and vanishing background G; numerically small G alone does not control its derivative. In matter let kappa=8 pi G_N/c^4, F=G-kappa T, D=delta F-Q. Linearizing div F=-kappa div T gives L[Z]+2 div D=2 S[h;F]-2 kappa delta(div T). This is a derived identity, not a new matter-sector numerical verification. In an exact background with conserved perturbed matter and reduced residual zero the source vanishes. The sign of the Ricci term and on-shell gauge propagation are consistent with Papallo and Reall, https://arxiv.org/abs/1705.04370, eqs. (42)-(44). For moving-surface geometric matching see Mars, https://arxiv.org/abs/gr-qc/0507005; the common-chart interface argument here does not replace that full matching theory.

Use a common C1 background chart at a timelike sheet-free interface, y=x-X(theta), and normal n pointing from fluid to vacuum. Write [ ] as exterior minus interior. A continuous Z has [nabla_a Z_b]=n_a J_b with J_b=[n^c nabla_c Z_b]. Consequently

    n^a [Q_ab] = J_b/2.

This follows from n.n=1, and was also checked in an orthonormal frame with a symbolic Wolfram calculation. The distributional part of L[Z] is J_b delta_sigma, since its principal part is the covector wave operator. Thus [Z]=0 alone does not suppress a surface subsidiary source. If the reduced Einstein residual and the matter/background flux terms imply no such source, J must vanish; it is a consistency diagnostic, not four new arbitrary conditions to append to an already square Einstein-fluid discretization. If the background chart, connection, displacement, or sheet stress differ, derive their jump terms before using this simple relation.

In frequency domain even homogeneous subsidiary data do not prove uniqueness at every complex frequency: subsidiary poles can remain. A physical eigensolver must test Z and the original field equations as well as boundary and gauge conditions.

## Numerical experiments

1. On flat, analytic Kerr, deliberately off-shell static lapse and the actual BU8_401 exterior, two points each, four stencil sizes .04,.02,.01,.005, W=.73+.5i and m=2, evaluate all ten components of h. Differentiate delta G, D, Q, G and Z independently using fourth-order spatial differences and exact Fourier derivatives. Check the covariant delta Gamma against the direct derivative of the Christoffel formula, and delta G against a centered nonlinear Einstein difference. The off-shell lapse changes g_tt by (1+.09 x^2 cos(theta)^2)^2; it is not a neutron-star model.
2. On the actual BU0_401 and BU8_401 oblate shapes, solve the four-component subsidiary equation in two finite meridional patches y in [-.18,0] and [0,.20], theta in [.62,1.13]. Use common metric interpolation, four zero Dirichlet external faces (not the center/axis/infinity), [Z]=0 and a prescribed jump J=f sin^2(pi(theta-.62)/.51), f=(.2+.1i,-.15,.07i,.05). The prescribed surface drive is a manufactured constraint defect, not a physical stress or evidence that the existing metric solver actually produces it. Use zero-drive and 9,17,25 nodal samples per coordinate per patch. Measure the independently reconstructed flux and a five-point strong bulk residual per field amplitude (coordinate norm, not a physical energy norm). This experiment does not assert uniqueness of the continuum BVP; the finite LU systems at the selected W are invertible numerically.

At h=.005, the two-point maximum normalized errors of the corrected identity in flat, off-shell, Kerr and BU8 are respectively 5.29e-9, 4.95e-9, 5.29e-9, 1.15e-8. The same denominator is ||L||+2||div D||+2||S||, evaluated in the local orthonormal frame. Omitting S leaves residuals 2.64e-2 and 7.59e-2 on the synthetic off-shell geometry, and 3.96e-6 and 9.53e-6 on BU8; source and numerical differentiation sensitivity are distinct. The BU8 omitted-source signal changes as the stencil is refined, so it is not a converged error estimate of the original continuum equilibrium. All 32 rows are retained.

At 25x25 per region (5000 unknowns), the injected constraint produces midpoint coordinate trace norms .0194867 (BU0) and .0160688 (BU8), despite zero value jump to reported precision and flux jump reconstruction residuals below 5.7e-15 relative. Zero prescribed flux gives zero discrete solution. The trace norm changes from the 17 grid by about .269% and .229% respectively. The independently differenced bulk residual per field drops from 1.028 to .204 (BU0), and 3.121 to .601 (BU8); the residual is not small enough for high-accuracy spectral admission. The small LU residual is not a PDE convergence certificate. This demonstrates the distinction between transmitted gauge values and transmitted gauge flux, not a full GR mode solution.

## Replay and non-claims

Run with the existing G22 packet files, which are loaded with locked manifest checks:

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 artifacts/full_gr/G23_constraint/constraint.py "$G22_PACKET_ROOT" "$OUT"
cmp "$OUT" artifacts/full_gr/G23_constraint/results.json
python3 scripts/validate_full_gr_epoch.py --live
~~~

The next discriminating G23 calculation is to reconstruct J from the original metric/fluid transmission solution and the compatible residual/traction conditions (including numerical background terms), rather than to impose J as an extra boundary row without checking rank. The free-mode, global center/axis, tensor radiation, subsidiary spectral quotient, and independent evolution all remain open. G21's benchmark/cubic blocker remains independent. No native subagent call was available; the run used local numerical computation and same-context checks; the symbolic flux contraction is an independent CAS check, not an independent agent or global PDE solver.
