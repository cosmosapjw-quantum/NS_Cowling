# G23: physical-radius regular trial space with exact C1 surface enrichment

Parent a963d6c0b03742d834a0b91c122e1b9279185a55, tree 781cf64f96f6d61e3ecdd51cf1fff4707f3f64be. Scoped G23 development. G21 remains PARTIAL_SCOPED, G23 BLOCKED_DEPENDENCY, formal next_node null. No accepted rapid full-GR pole or frozen acceptance criterion is changed.

## Mathematical formulation

Use (-,+,+,+), x=r_iso/r_e, t'=ct/r_e, W=omega r_e/c=1.15-.08i, exp(i m phi-i W t'), m=2. Here "physical radius" means the actual isotropic coordinate rather than the angle-dependent computational radial coordinate; it is not proper or areal radius. Retain the exact G23_parity d24_k5 background identities, the locked G22 packets, actual free surface root X(theta), and the corresponding already rebuilt finite tensor DtN matrices at R=1.25. Do not activate a new equilibrium adapter or silently change the radiation cap. The original code and all previous evidence remain immutable.

Let K be the number of tensor helicity harmonics, Q=K+F for the F spatial fluid helicity harmonics. Use the predecessor regular Cartesian solid harmonic representation

    f_lj(x)=(x/R)^l T_j(2(x/R)^2-1).

In the entire matter region use one coefficient space with Q*p coefficients, not a core/collar pair with independent artificial inner trace. It contains the exact smooth polynomial manufactured field and is regular at the coordinate center. The chart still determines test point locations only. In the vacuum gap use a common extension of the tensor part of this field plus an independent K*p correction with the same radial factors. Define the scalar mask b=3q^2-2q^3, q=(x-X(theta))/(R-X(theta)). Then psi_plus=psi_minus_extended+b K (K here denotes a tensor field, not the number of harmonics). At x=X, b=0 and grad b=0; at x=R, b=1 and grad b=0. Consequently the full common-coordinate first jet of trace-reversed metric is continuous at the actual oblate stellar surface, for every pair of coefficient vectors. Trace reversal with the same smooth metric yields first-jet continuity of h. At the outer sphere the value and radial derivative are respectively the sum of the base and enrichment traces, with no angular mixing from b or b_x. This does not assert the moving-surface general matching theorem in a different gauge.

At the inner interface of the previous artificial core there is no matching equation: one polynomial space covers both sides. The vacuum enrichment need not satisfy an artificially imposed C2 condition: the surface Hessian of b is 6 dq tensor dq, generally nonzero. In particular

    q_x=1/(R-X)
    q_theta=(x-R) X_theta/(R-X)^2
    q_xtheta=X_theta/(R-X)^2
    q_thetatheta=(x-R)[X_thetatheta/(R-X)^2+2 X_theta^2/(R-X)^3].

Use the product rule for all six spatial jets; harmonic time and azimuthal derivatives are inherited from the previous operator. Wolfram verified the value/first-jet limits and outer mixed derivative (symbolic undefined-function warnings returned along with the correct expressions). Nine independent finite-difference checks of the mask on an analytic nonspherical surface give relative errors below 9e-11. An arbitrary nonzero enrichment is also tested for a nonzero surface Lorenz-flux response, and the full basis-level first-jet jump is measured before angular projection. This is a constructive strong C1 trial space, not a proof that its finite cutoff exhausts all physical perturbations.

Use the inherited Einstein-fluid point operator and the same physical source fields as G23_parity, with identical region-wise sample locations, angular quadrature and weights for the baseline comparison. In particular use original E, reduced D=E-Q, gauge Z, regular Euler, surface Euler, inner-cut gauge diagnostic, normal Einstein projection, and surface normal Lorenz derivative jump. As before, the gauge/Euler targets are manufactured values rather than assertions of homogeneous gauge and matter constraints. The retained old core trace leakage terms are absent because the core interface is removed; the comparison uses the same bulk and stellar-surface norms. They are region-wise quadrature norms of coordinate/helicity components, not invariant energies, physical volume integrals, or global error bounds.

At the spherical exterior trace write U=M0 x, U'=M1 x, and use the exact preceding T and C: (M1-T M0)x=0, C M0 x=0. C H=0 and T H is the restricted derivative map. Check identity and file SHA of the predecessor before consumption. For the second variant add projected stellar surface J and regular Euler equations to the hard rows; no extra first-jet rows because the trial space already satisfies them. Solve min ||A x-f|| subject to H x=b (H here is the full hard-row matrix) by independent SVD elimination and LS, with column equilibration by residual column norms, hard-row scaling, no normal equations. Compare to unscaled solution on the same equations. Record ranks, compatibility, unscaled hard residual, scaled stationarity and condition numbers. The oversampled bulk uses the previous quadrature and radial points with the new physical-coordinate trial functions; held-out tests use the same prior disjoint radial fractions and angular quadrature with five additional nodes including the equator.

Numerical method context: Bonazzola, Gourgoulhon and Marck, Numerical approach for high precision 3-D relativistic star models, arXiv:astro-ph/9803086v2, https://arxiv.org/abs/astro-ph/9803086 (surface-fitted multidomain method). The specific mask and finite trial-space construction here are derived above; the source does not establish their correctness for G23.

## Executed experiment and interpretation

Three matched cases: BU0 L4/n11/p6, BU8 L4/n7/p4 and L6/n11/p6. Use the same analytic physical field as the previous center/collar experiment. It is a polynomial in the trial radial variable, so the exact target belongs to the new finite space. Its right-hand side is independently generated by differentiating the explicit physical coordinate field, not by multiplying the assembled residual matrix. This is a favorable manufactured control, not an arbitrary-source convergence proof. The previous mapped basis does not represent that target exactly at finite angular/radial truncation. The new formulation separates the effect of representation from the parity background repair.

Two additional BU8 L4 cases are independent manufactured controls: (i) multiply the vacuum target tensor by 1+(.2-.08i)b, giving a nonzero surface second-jet/normal gauge-flux jump while keeping C1 continuity; (ii) augment the tensor field by regular modes with a nonzero boundary trace in the exact admissible subspace. The second uses u_R=.08 times a normalized projection of a deterministic ++ l=0 seed into ker C, d_R=T u_R, and a regular polynomial u_l=(x/R)^l [u_R,l + B_l(1-(x/R)^2)], with B_l=(l u_R,l-R d_R,l)/2. The latter has exactly the required value and derivative at R; the previous compact target vanishes with its derivative there. This is a manufactured use of the finite response relation, not an independent proof that T is the true outgoing stellar DtN. Nonzero flux in (i) is an imposed source control, not a physical homogeneous surface flux to be admitted. Both controls share the same fixed background and operator.

The initial three runs were launched before the optional enriched/nonzero target code was added; they used the same numerical assembly and ordinary polynomial target. The first three JSONs predate the additional optional metadata fields; absent variant flags mean false. The enriched run predates the nonzero variant, which is independently executed. The final direct readbacks use the same physical point operator but reconstruct coefficients with expanded power polynomials rather than the assembled residual matrices. The direct physical-coordinate jet probe differentiates the actual fields at four points and three steps, including both sides of the surface (not through the surface); compare to analytic product jets. No claim of a separate GR operator derivation. Raw coefficient arrays, trace/derivative matrices and mode order are retained in compact NPZ.

## Results and limitations

The table below is generated from actual stored data, not from the intended tolerances. The constrained fit with projected J/Euler is the primary result; outer-only and no-column-equilibration controls are preserved. Field errors use quadrature norm of h in the inherited helicity representation relative to the reference field; the additional field audit measures the three Cartesian displacement helicity amplitudes. For the matched BU8 fine case the unknown count falls from 1655 to 690, yet the held-out Einstein-fluid weighted residual falls from .797677 to approximately 1.47e-6 and metric field errors from .229/.285 to around 1e-8. The residual is already near the independently differentiated source floor. At L6 the unscaled LS condition is ~2.27e7 and equilibrated ~1.28e5, while recovered fields agree much more accurately than coefficient vectors. This is not uniform high-resolution conditioning or general convergence. The previous parity background residual at the axis (~.0517 in a sampled normalized norm), true curved-space radiation and G21 remain open. No physical eigenfrequency, damping, homogeneous perturbation closure or completeness claim is made.


| Case | Unknowns | Core metric error | Collar metric error | Gap metric error | Test weighted residual |
|---|---:|---:|---:|---:|---:|
| BU0_L4_p6 | 414 | 1.4994615e-09 | 1.554711e-09 | 4.8099794e-09 | 3.0188364e-07 |
| BU8_L4_p4 | 276 | 2.6648689e-08 | 4.6277131e-08 | 8.0556229e-08 | 1.466562e-06 |
| BU8_L6_p6 | 690 | 9.2655194e-09 | 9.9660587e-09 | 1.287688e-08 | 1.470272e-06 |
| BU8_enriched_L4_p4 | 276 | 2.6701798e-08 | 4.6280857e-08 | 7.8804792e-08 | 1.4667958e-06 |
| BU8_nonzero_outer_L4_p4 | 276 | 3.9875628e-08 | 6.9169352e-08 | 1.0416814e-07 | 1.5023263e-06 |

| Case | Core displacement error | Collar displacement error | Outer trace absolute error | Outer derivative absolute error |
|---|---:|---:|---:|---:|
| BU0_L4_p6 | 2.4810909e-08 | 7.2772962e-08 | 2.6741146e-10 | 4.3980689e-10 |
| BU8_L4_p4 | 6.6731667e-07 | 6.2802243e-07 | 1.2650721e-08 | 1.9112924e-08 |
| BU8_L6_p6 | 1.6187111e-07 | 3.2263062e-07 | 2.0530558e-09 | 3.2600234e-09 |
| BU8_enriched_L4_p4 | 6.6732084e-07 | 6.2847091e-07 | 1.2663458e-08 | 1.9131009e-08 |
| BU8_nonzero_outer_L4_p4 | 1.135201e-06 | 1.0629435e-06 | 2.1514603e-08 | 3.2475349e-08 |

The enriched target flux norm is 0.763654463; its held-out flux error is 4.69973729e-09. The nonzero outer target norm is 0.08, recovered 0.0799999807; outer DtN defect 1.27224558e-15.
All five direct readbacks agree with the recorded residuals within 2.99387e-13; the maximum full physical-coordinate jet comparison across the 60 point/stencil cases is 3.78031e-08. The shared first-jet jump is exactly zero in these checks. The numerical agreement of scaled and unscaled LS solutions reaches 3.23177e-11 at worst.

The important conclusion is that the prior severe BU8 failure for the *specific polynomial manufactured field* was dominated by trial-space representability/geometry, not by inability of the point operator to evaluate that field after the parity repair. The new physical-radius space is better for that field at this resolution; do not infer spectral convergence for generic rotating-star solutions or arbitrary equations of state. Near-surface field regularity may require additional factors, and the exact continuous gauge subsidiary conditions need physical source closure. Next experiment: use a genuinely non-polynomial manufactured field (not in the trial space), with a controlled approximation/convergence sweep and nonzero exterior trace; then analyze homogeneous operator singular values across W using the same background identity, with explicit physical/gauge discrimination and an independently verified curved outgoing map. Address G21 separately; do not promote the frozen G23 criteria.

## Replay

From repository root with locked G22 packets and fresh output directory:

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_physical_radius
python3 "$d/physical.py" "$G22_PACKET_ROOT" id_BU0_401 "$OUT/BU0_L4_p6.json" --L 4 --p 6 --n 11
python3 "$d/physical.py" "$G22_PACKET_ROOT" id_BU8_401 "$OUT/BU8_L4_p4.json" --L 4 --p 4 --n 7 --cut .4
python3 "$d/physical.py" "$G22_PACKET_ROOT" id_BU8_401 "$OUT/BU8_L6_p6.json" --L 6 --p 6 --n 11 --cut .4
python3 "$d/physical.py" "$G22_PACKET_ROOT" id_BU8_401 "$OUT/BU8_enriched_L4_p4.json" --L 4 --p 4 --n 7 --cut .4 --enriched
python3 "$d/physical.py" "$G22_PACKET_ROOT" id_BU8_401 "$OUT/BU8_nonzero_outer_L4_p4.json" --L 4 --p 4 --n 7 --cut .4 --nonzero-outer
python3 "$d/readback_physical.py" "$G22_PACKET_ROOT" "$OUT" "$OUT/readback.json" --pattern "BU*.json"
# The recorded execution split the five cases into four + one separate readback.
python3 "$d/field_audit.py" "$G22_PACKET_ROOT" "$OUT" "$OUT/field_audit.json"
python3 scripts/validate_full_gr_epoch.py --live
~~~

Native subagent NOT_RUN (not available); actual independent local CPU process lanes used. This is research-only code, no production source changes. Prior accepted evidence is preserved.
