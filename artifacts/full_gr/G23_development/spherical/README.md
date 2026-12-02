# Spherical axial sector of the G23 spectral problem

A global Ritz–Galerkin calculation with exterior complex scaling (ECS) recovers two nonzero-frequency spacetime poles of the smooth nonrotating KR3 star. Each solution is transformed into Lorenz gauge. The calculation builds both volume and gauge matrices from a fresh stellar background. The independent G14/G16 outgoing solutions and the G15 time-domain fits enter only when scoring the result. The spherical perfect-fluid axial sector decouples exactly; the angular harmonic is analytic, so these calculations measure radial and exterior convergence. The polar fluid sector, rapid-rotation mode coupling and full ten-component metric evolution require separate evidence.

## Weak form and domain

Take signature \((-+++)\), phase \(\exp(-i\omega t)\), \(x=r/R\), \(w=\omega R/c\), \(k=\omega M_{\rm geom}/c\), \(A=e^{2\Phi}\), \(B=e^{2\Lambda}\) and \(F=\sqrt{A/B}\). KR3 uses \(p=100\,\mathrm{km}^2\,\epsilon^2\) with \(\epsilon,p\) in geometric \(\mathrm{km}^{-2}\), central mass-equivalent total energy density \(3\times10^{15}\,\mathrm{g\,cm^{-3}}\), and \(M_{\rm geom}/R=0.2110238406401428\). For \(J=\ell(\ell+1)\), \(\ell=2\), the axial potential is
\[
 V=A\left[\frac{J}{x^2}-\frac{6m(r)}{R x^3}
             +4\pi R^2(\epsilon-p)\right].
\]
The dimensionless master equation and its weak form follow by changing variable \(d(r_*/R)=dx/F\) and integrating by parts,
\[
 -(FZ')'+V Z/F=w^2 Z/F,\qquad
 K_{ij}=\int\left(F N_i'N_j'+V N_iN_j/F\right)\,dx,\quad
 M_{ij}=\int N_iN_j/F\,dx.
\]
On the real interval the center condition \(Z(0)=0\) excludes the divergent \(x^{-\ell}\) branch. Schwarzschild \(F=1-2(M_{\rm geom}/R)/x\) is exact outside this spherical star. The exterior contour continues linearly from \(x_s>1\) at angle \(\vartheta\); \(\operatorname{Im}(w e^{i\vartheta})>0\) makes the outgoing solution decay. The integrals are complex bilinear under this analytic continuation, with no conjugation of the contour Jacobian. Shared degrees of freedom impose continuity of \(Z\), with natural flux \(F Z'\) continuous in the variational limit at the stellar surface and the contour kink. A zero at the truncated ECS endpoint is tested by moving that endpoint and measuring the endpoint derivative. This vacuum continuation uses spherical symmetry.

Each panel uses degree \(p\) Lobatto cardinal functions, with a separate \(p+3\) point Gauss rule. The mass matrix is consistent. The full generalized eigenproblem \(KZ=w^2 MZ\) is solved by dense QZ. The positive-real square root identifies the selected branches. Two fixed disks of radius 0.025 in \(k\), centered at \(0.40-0.20i\) and \(0.70-0.33i\), each contain one computed eigenvalue at every resolution. Those counts refer to the discretizations.

## Reconstruction in Lorenz gauge

Write \(p_a=(h_0,h_1)\) for the odd metric coefficients on \((ct/R,x)\), and \(h_2\) for the coefficient of \(S_{AB}=D_{(A}S_{B)}\) on the unit two-sphere. In Regge–Wheeler gauge,
\[
 h_1^{RW}=xZ/F,\qquad h_0^{RW}= iF (Z+xZ')/w,\qquad h_2^{RW}=0 .
\]
For \(\xi_A=\chi(x)S_A e^{-i\omega t}\) the transformed coefficients are \(h_0=h_0^{RW}+i w\chi,\ h_1=h_1^{RW}-\chi'+2\chi/x,\ h_2=-2\chi\). The trace vanishes and the only independent angular component of the Lorenz divergence is
\[
 {\cal C}=\frac{iw}{A}h_0
 +\frac{1}{B}\left[h_1'+(F'/F+2/x)h_1\right]
 -\frac{J-2}{2x^2}h_2.
\]
The RW coefficients give \({\cal C}_{RW}=2h_1^{RW}/(Bx)\). Substitution and multiplication by \(F B\) give the driven gauge problem
\[
 -(F\chi')'
 +\left[\frac{2F'}{x}+\frac{F(2+B(J-2))}{x^2}-\frac{w^2}{F}\right]\chi=-2Z .
\]
We apply regular central and decaying ECS endpoint conditions. At the computed frequency the gauge solve uses a different stiffness matrix and the same mass matrix as the master solve. Direct substitution of the three reconstructed metric coefficients and their derivatives gives the off-grid divergence at \(p+5\) Gauss nodes. Its relative norm uses the quadratic sum of the three terms of \({\cal C}\) in the denominator and \(|dx|\) in the measure. The reconstructed RW invariants also agree to roundoff. The master differential-equation residual uses an independent off-grid strong form and explicitly reports flux jumps between panels.

## Measured convergence and comparisons

| Interior panels, degree | Matrix DOFs | Low-pole strong residual | Low-pole Lorenz divergence | High-pole strong residual | High-pole Lorenz divergence |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8, 3 | 107 | 1.48e−2 | 6.05e−2 | 4.08e−2 | 3.02e−1 |
| 12, 4 | 211 | 3.78e−4 | 1.72e−3 | 1.76e−3 | 2.37e−2 |
| 16, 5 | 354 | 5.13e−6 | 2.54e−5 | 3.81e−5 | 5.57e−4 |
| 18, 7 | 559 | 1.44e−9 | 8.25e−9 | 2.42e−8 | 4.15e−7 |

At 559 degrees of freedom the two poles are \(k=0.411569316293-0.211202575279i\) and \(0.705130531532-0.333917933791i\). Absolute differences from the G16 and G14 frequency-domain anchors are \(8.85\times10^{-12}\) and \(1.57\times10^{-10}\). On the degree-five meshes, varying \(\vartheta=1.15,1.30\), \(x_s=1.4,1.8\), and ray length \(24R,32R\) one factor at a time keeps the respective discrepancies below \(1.9\times10^{-12}\) and \(6.5\times10^{-9}\). The finest surface derivative-flux jumps divided by peak flux are \(1.43\times10^{-11}\), \(5.68\times10^{-11}\). Absolute endpoint flux relative to peak flux is below \(1.3\times10^{-13}\) for both finest solutions.

The G15 independent dynamical comparison is available for the first pole: the median of 20 accepted fits is \(0.41087388-0.21182917i\); the spectral result lies inside both marginal fit ranges. These ranges describe observed scatter with shared initial data, windows and extraction radii. G15 could not resolve the second pole independently in time. Source-code hashing changes the current background identity relative to the archived G15 record. Both identifiers are retained, and the code checks the physical EOS parameters, center coefficients, central enthalpy, radius, geometric mass and compactness against the frozen values.

A second test consumes the G13 stratifiable analytic EOS at three central enthalpies. It compares the independent spectral eigenfunctions with 129 archived areal-radius samples of the axial master field on $0.01 \leq r/R \leq 0.99$. Trapezoidal weights and $1/F$ define the interior tortoise measure. A single fitted complex amplitude removes arbitrary normalization. Frequency and profile comparisons are performed together on each stellar model; the model radius and mass are checked on reconstruction.

| Central enthalpy | Computed $k$ | Absolute frequency difference | Relative profile difference |
| ---: | --- | ---: | ---: |
| 0.1500 | 0.234486750 − 0.234489157i | 3.02e−11 | 1.100e−5 |
| 0.1515 | 0.236143977 − 0.234974305i | 3.31e−10 | 1.099e−5 |
| 0.1530 | 0.237789813 − 0.235444793i | 3.36e−10 | 1.097e−5 |

For all three the overlap exceeds 0.99999999993 and the selected positive-real branch has one matrix eigenvalue in the fixed disk. G13 itself linearly interpolates its propagated master field to the comparison grid; the difference above includes that reference interpolation. [G13 eigenfunctions](../../G13/finite_audit.json)

From repository root, run

~~~sh
OPENBLAS_NUM_THREADS=1 PYTHONPATH=python_frontend python3 \
  artifacts/full_gr/G23_development/spherical/axial_ritz.py \
  --output /tmp/g23_axial_results.json
~~~

The script checks the two disk counts, strong residual and Lorenz divergence convergence, weak-form residuals, G15 time-domain comparison, and complex reference differences. The published axial-potential source is [Benhar, Berti & Ferrari (1999)](https://arxiv.org/abs/gr-qc/9901037). The repository's conventions and the metric reconstruction are in [the spherical axial operator derivation](../../../../theory/fullgr/axial.md). Numerical anchors are [G14](../../G14/finite_audit.json), [G15](../../G15/finite_audit.json) and [G16](../../G16/finite_audit.json).
