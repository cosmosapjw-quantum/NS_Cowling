# G23: center-regular interior Cauchy trace and core/collar condensation

Parent 7bf622711c4d8203c1ce92381b56e862a250f04a (tree 08d64b39b5c175112a77ed63d6fb5b1d93b167fa). Scoped G23 development. G21 remains PARTIAL_SCOPED, G23 BLOCKED_DEPENDENCY, official next_node null. No accepted rapid full-GR pole or frozen acceptance criterion is added.

## Mathematical and physical contract

Use (-,+,+,+), x=r_iso/r_e, t'=ct/r_e, W=omega r_e/c=1.15-.08i, exp(i m phi-i W t'), m=2. Reuse the G22 immutable BU0_401 and BU8_401 equilibrium packets, the previous 13-component Einstein-fluid operator, the 10-component gap and the finite approximate tensor DtN at x_i=1.25. Previous artificial cut at x=X(theta)-d, d=.18, becomes an interface, with no imposed external inner Dirichlet data in the coupled problem. The new core includes the center in its trial space, but coordinate operators are evaluated only at positive radii.

Use fixed Cartesian helicity covector pairs (tensor) and contravectors (spatial displacement). The scalar azimuth of each tensor component is k=m-s_A-s_B, or k=m-s_A for vector components. For every scalar spherical harmonic choose radial basis

    F_lj(x)=(x/R)^l T_j(2(x/R)^2-1), j=0,...,p-1.

The solid harmonic x^l P_l^{|k|}(cos theta) exp(i k phi) is a homogeneous polynomial in Cartesian coordinates. A constructive proof expands the derivative of the ordinary Legendre polynomial:
x^l P_l^{a}(z_cart/x) exp(i k phi)=(-1)^a (X+i sign(k) Y)^a x^{l-a} P_l^{(a)}(z_cart/x), a=|k|. Its remaining exponents of x are nonnegative even integers. Thus each trial Cartesian component is smooth at x=0. This statement concerns the trial tensor psi and displacement, not smoothness of the tabulated metric or exact GR equation closure. Trace reversal uses the actual background g. At the origin the formal scalar radial operator obeys
(∂²+2/x ∂-l(l+1)/x²)(x^l f(x²))=x^l[(4l+6) f'+4x² f'']; Wolfram checked this identity. Literature context: Grandclément and Novak, Living Rev Relativity 12 (2009) 1, https://doi.org/10.12942/lrr-2009-1, section on coordinate singularities and radial parity. This is not a theorem of regular rotating-star modal existence.

At a fixed artificial core boundary let B0 and B1 be the projections of the Cartesian harmonic coefficient value and physical radial derivative onto the collar harmonic space. B=[B0;B1] and G maps collar coefficients y to the corresponding Cauchy trace. For exact projected equality require B a=G y. For a regular core with fixed trace z solve min ||R a-f||² subject to B a=z. Here R contains original E, reduced D, gauge Z, regular Euler, and the unprojected cut leakage for both value and radial derivative. With any right inverse P of B and orthonormal Q spanning ker B, a=Pz+Qw; the minimum in w is w=(RQ)^+(f-RPz). Hence L=P-Q(RQ)^+ RP, a_f=Q(RQ)^+ f, and a=L z+a_f. In the computed cases B has full row rank and RQ full column rank. The core residual is not dropped when the core is condensed: solve the collar problem with the stacked residual [R L G; A] and rhs [f-R a_f; g], while enforcing the exterior derivative map, outer projected gauge, stellar surface first-jet match, projected stellar surface J and Euler. The predecessor physical-residual weights are retained; core weights are 1,.5,2,1 on E,D,Z,Euler and 1 on each cut leakage. No physical homogeneous trace is arbitrarily fitted as a Dirichlet source. Independently solve the bordered monolithic problem on [a;y] with hard [B,-G]. Use row-scaled SVD for hard equations and SVD LS (not normal equations). For a Dirichlet-only map use B0 in the same construction. This is a finite residual-minimizing trace relation and not a certified physical interior DtN or continuum Cauchy well-posedness theorem. In particular, the core residual is nonzero for arbitrary Cauchy data.

The original oblate cut produces variable radial evaluation of the regular solid harmonics and their derivatives, creating angular leakage even for exact trial fields. Test a spherical cut x=R0=.40 on BU8: q=s+1 in the collar (s in [-1,0]),
x=R0+d q+(X(theta)-R0-d)(3q²-2q³).
The derivative x_s=d at both ends, x_theta=0 at the core boundary and x_theta=X_theta at the stellar surface. The map is monotone in the tested BU8 domain (polar surface ~.60). Keep the existing vacuum gap map. At a sphere B0,B1 have no angular mixing beyond roundoff. The full physical domain and source field stay fixed, but the radial sampling and per-region normalization change; compare combined residuals between cuts as diagnostic values, not as a common invariant volume norm.

## Manufactured controls and finite evidence

The manufactured target has Cartesian helicity amplitudes psi_{++},l0=(1-(x/x_i)^2)^2 and psi_{t+},l1=(.27+.11i)(x/x_i)(1-(x/x_i)^2)^2, plus nonzero displacement modes e_+,l1 and e_z,l2 with amplitudes (.16-.06i)(x/x_i)(1-(x/x_i)^2)^2 and .09i(x/x_i)^2(1-(x/x_i)^2)^2 in matter only. Angular functions use predecessor normalized associated Legendre conventions. The amplitudes vanish with their first derivatives at x_i. Exact polynomial coefficients at the core are reconstructed independently of residual matrices; the collar target is angularly projected at the radial nodes. Generate forced E,D,Z and Euler from finite differences of explicit coordinate fields (h=psi-g tr psi/2), step min(.0003,x/30), on the numerical equilibrium. Gauge is a prescribed manufactured target, not generally zero. These are inhomogeneous forced fields; no pole, conservation theorem for arbitrary imposed sources, or physical homogeneous mode is inferred. Core assembly differentiates the background at min(.0025,x/12); collar/gap use predecessor .0025. Train at 20 angular nodes and core 2p positive radial fractions, collar Chebyshev interior nodes; test at 25 angular nodes and distinct radial fractions. Core and collar norms weight each region's angular quadrature and average radial samples, not a common physical volume measure. Record the large test discrepancy of the analytic reference itself as well.

Flat controls solve regular scalar Helmholtz for l=0..6 and p=3,5,7, compare j_l(W x)/j_l(W R) and exact Bessel DtN. 21 distinct cases, maximum p7 DtN relative error 2.234e-13. Independent explicit Cartesian solid polynomials (405 comparisons, l<=8) and expanded radial polynomials (45 samples) check regularity. Actual central background potentials show angular contrast tending to zero and radial changes approximately O(x²) at sampled x=.08..005, but this is not a proof of differentiability of the metric interpolant.

Six joint forced configurations are run, each with condensed and monolithic solves; maximum 1655 unknowns. BU0 fine core metric field error 1.154e-8, collar metric field error 3.743e-8; combined held-out residual 5.081e-7. The fine BU8 oblate-cut solution has large coefficient error and off-grid derivative leakage; its LS condition is 3.15e7 for monolithic versus 3.01e5 condensed, and finite solutions agree within 1.42e-8. The spherical split eliminates full cut value/derivative leakage and reduces the scaled trace-map condition markedly. It still fails full physical convergence of the manufactured BU8 field: do not promote that case. Six saved fields were independently reconstructed with power-polynomial radial derivatives and the earlier direct collar evaluator. The first four historical cases were generated before adding the spherical-cut option; readback under final code confirms their residuals. No full rerun of all six with final code is claimed.

## Old artificial-trace continuation

Use the exact prior closure artifact at L4,n7, two drives and three variants (reference, closed, fixed_inner_euler). Refit a homogeneous regular core with the old Dirichlet trace or both fixed Cauchy traces, p4 and p6. These are 12 finite cases. Preserve both residuals and the relative derivative discrepancy. Dirichlet-only continuation need not match the old derivative, and fitting both traces gives substantial residual. This is a direct countercheck against calling the previous artificial trace a central-regular physical solution. It is not a continuum obstruction theorem and uses the same finite harmonic truncation. Direct off-grid core residuals for the Cauchy fits are retained. Raw coefficients for all variants are saved.


| Case | core metric error | collar metric error | combined test residual | test radial cut mismatch | trace condition |
|---|---:|---:|---:|---:|---:|
| BU0_L4_n11_p6 | 1.15352e-08 | 3.742907e-08 | 5.080457e-07 | 4.724204e-13 | 2.661411 |
| BU0_L4_n7_p4 | 0.0003435406 | 0.0007342197 | 0.004839634 | 5.839785e-14 | 2.914536 |
| BU8_L4_n7_p4 | 0.4486477 | 0.5837542 | 1.112106 | 0.05628353 | 15.76321 |
| BU8_L4_n7_p4_sphere | 0.345001 | 0.4179641 | 0.9084959 | 1.071918e-13 | 2.914536 |
| BU8_L6_n11_p6 | 0.2877991 | 0.3833282 | 1.630152 | 1.182515 | 58.04992 |
| BU8_L6_n11_p6_sphere | 0.2291377 | 0.2851606 | 0.9106346 | 5.654114e-12 | 2.760353 |

| Radial basis size | drive | prior variant | derivative mismatch | constrained Cauchy residual |
|---:|---|---|---:|---:|
| 4 | fluid | reference | 1.011602 | 10.95746 |
| 4 | fluid | closed | 1.063146 | 6.961892 |
| 4 | fluid | fixed_inner_euler | 1.054568 | 8.894893 |
| 4 | metric | reference | 0.9093931 | 10.60826 |
| 4 | metric | closed | 1.903968 | 11.21725 |
| 4 | metric | fixed_inner_euler | 1.373528 | 7.252572 |
| 6 | fluid | reference | 1.009696 | 7.721417 |
| 6 | fluid | closed | 1.099779 | 5.352335 |
| 6 | fluid | fixed_inner_euler | 1.050722 | 6.29747 |
| 6 | metric | reference | 0.8968977 | 8.262228 |
| 6 | metric | closed | 2.078755 | 10.60954 |
| 6 | metric | fixed_inner_euler | 1.661781 | 6.593965 |

## Newly identified background equator defect

The inherited G22 adapter fits a cubic spline q(s,mu) on mu>=0 and evaluates it at abs(mu). If the one-sided derivative q_mu(s,0+) is nonzero, the reflected function has a derivative jump across the equator. For theta=pi/2+delta, abs(cos theta)=|delta|+O(|delta|³). A five-point centered second difference of |delta| equals 7/(3h). Thus the difference of two numerical second derivatives at steps h1,h2 contains (7/3) q_mu(s,0+)(1/h1-1/h2). This is a background interpolation artifact, not an actual equatorial matter sheet.

The dedicated pointwise probe tests BU0 and BU8, locked and diagnostic symmetric interpolants, x=.2,.4,.55, theta=pi/2 and ±.02, three source steps .0003,.00125,.0025 with background step .0025. 108 comparisons and 12 background slope/cusp checks. At the locked BU8 three radii, derivative norms are 2.778e-5, 8.596e-5 and 1.221e-4; the second-difference changes are .18973,.58715,.83413, with cusp formula errors <=.00166. BU0 slope <=1.41e-13. At BU8 equator the pointwise original-Einstein operator mismatch for the same analytic physical field reaches 1.07423 at h_source=.0003, versus 1.54e-7 at matched .0025. Away from the equator at ±.02 the small-step mismatch is <=1.475e-4. This directly explains a major part of the BU8 held-out reference residual: the odd test quadrature includes the equator, whereas even training quadrature does not. Matching steps is an algebraic-consistency control, not removal of a cusp.

A separate diagnostic copy of the interpolation object builds a mirrored full-mu spline from the same raw data and **same parity-even radial grid**. It preserves retained nodes to <7e-16, forces q_mu(s,0) near machine zero, and reduces the small-step equatorial E mismatch to .01119. Other derivative-step dependence remains (cubic knots, finite differentiation), and off-equator error can change. Initial diagnostic mistakenly used the full radial grid; corrected to the same locked subset and reran. That preliminary result is superseded, locally backed up. The mirrored copy has a distinct diagnostic identity and is never used with the old exterior map in a claimed global run. The production G22 adapter and equilibrium packets are unchanged. Do not attribute all BU8 failure to the cusp; collar angular truncation, cut geometry, source consistency and conditioning remain distinct.

## Replay, remaining work

Run from repo root with the locked G22 packet directory and a fresh output directory. One BLAS thread per process preserves exact predecessor exterior row replay.

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_center
python3 "$d/center.py" "$G22_PACKET_ROOT" "$OUT/BU0_L4_n7_p4.json" id_BU0_401 --L 4 --n 7 --p 4
python3 "$d/center.py" "$G22_PACKET_ROOT" "$OUT/BU0_L4_n11_p6.json" id_BU0_401 --L 4 --n 11 --p 6
python3 "$d/center.py" "$G22_PACKET_ROOT" "$OUT/BU8_L4_n7_p4.json" id_BU8_401 --L 4 --n 7 --p 4
python3 "$d/center.py" "$G22_PACKET_ROOT" "$OUT/BU8_L6_n11_p6.json" id_BU8_401 --L 6 --n 11 --p 6
python3 "$d/center.py" "$G22_PACKET_ROOT" "$OUT/BU8_L4_n7_p4_sphere.json" id_BU8_401 --L 4 --n 7 --p 4 --cut-radius .40
python3 "$d/center.py" "$G22_PACKET_ROOT" "$OUT/BU8_L6_n11_p6_sphere.json" id_BU8_401 --L 6 --n 11 --p 6 --cut-radius .40
python3 "$d/fixed_trace.py" "$G22_PACKET_ROOT" "$OUT/fixed_trace.json"
python3 "$d/equator_probe.py" "$G22_PACKET_ROOT" "$OUT/equator_probe.json"
python3 "$d/audit_center.py" "$G22_PACKET_ROOT" "$OUT" "$OUT/readback_oblate.json" --pattern 'BU?_L*_n*_p[46].json'
python3 "$d/audit_center.py" "$G22_PACKET_ROOT" "$OUT" "$OUT/readback_sphere.json" --pattern 'BU8*_sphere.json'
python3 scripts/validate_full_gr_epoch.py --live
~~~

Native agent not available (NOT_RUN); two independent local numerical lanes, same-context review and distinct algebraic and polynomial checks. This is a scoped science artifact, not a production solver release. No homogeneous physical-center/exterior spectrum, global gauge proof or true curved outgoing map is established.

Next development: repair the differentiability contract of the G22 interpolation as a **new versioned adapter** using the same raw data, verify equilibrium field equations and parity at the center/equator/axis, recompute the exterior tensor map on that exact background identity, and repeat the fixed source spherical-cut MMS at independent grids (including the equator). Preserve the old packet/adapter and old accepted results, and compare derivative consistency without confusing numerical differentiation with physical source closure. Only after convergence attempt homogeneous rotating star poles. G21 remains a separate formal dependency.
