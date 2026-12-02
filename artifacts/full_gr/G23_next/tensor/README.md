# Ten-component exterior Einstein operator on real rotating-star patches

The earlier G23 exterior calculation measured the scalar principal part and the Weyl tidal term on G22 equilibrium data. This experiment assembles the local vacuum tensor wave rows, including connection derivative and curvature couplings, in the original quasi-isotropic chart. The same routines form a polynomial in complex frequency acting on the six spatial derivative jets of each independent symmetric metric component. No surface, axis or outgoing spectral boundary is imposed here.

## Equations and independent validation

The packet metric is pulled back to dimensionless \(t'=ct/r_e,\ x=\bar r/r_e,\ \theta,\phi\). The sign convention is \((-+++)\), \(R^a{}_{bcd}v^b=[\nabla_c,\nabla_d]v^a\), and \(\psi_{ab}=h_{ab}-\frac12g_{ab}g^{cd}h_{cd}\) is the trace reverse of the covariant metric perturbation. The spacetime profile is the complex amplitude multiplied by \(\exp(im\phi-iWt')\), \(W=\omega r_e/c\). The analytic tensor components on a real spatial patch can be evaluated at complex \(W\) without continuing the background radius into the complex plane.

For \(Z_b=\nabla^a\psi_{ab}\), the vacuum reduced tensor is
\[
 E^{\mathrm{wave}}_{ab}=-\tfrac12(\square\psi_{ab}+2R_{acbd}\psi^{cd}).
\]
One obtains the original Einstein variation on a general background from
\[
 \delta G_{ab}=E^{\mathrm{wave}}_{ab}
 +\nabla_{(a}Z_{b)}-\tfrac12g_{ab}\nabla_cZ^c
 +R_{c(a}\psi_{b)}{}^c-\tfrac12R\psi_{ab}
 +\tfrac12g_{ab}R_{cd}\psi^{cd}.
\]
In fact, variation of the Levi-Civita connection and contraction give
\[
 \delta R_{ab}
 =-\tfrac12\square h_{ab}+\nabla_{(a}Z_{b)}
 +R_{c(a}h_{b)}{}^c-R_{acbd}h^{cd},\quad
 \delta R=g^{ab}\delta R_{ab}-R_{ab}h^{ab}.
\]
On substituting the inverse trace reverse \(h_{ab}=\psi_{ab}-\frac12g_{ab}\psi\) in \(\delta G=\delta R_{ab}-(g_{ab}\delta R+h_{ab}R)/2\), the terms \(R_{ab}\psi/2\) from the two curvature contractions cancel, as do the scalar-curvature trace products. The remaining Ricci terms above matter when differentiating an approximate vacuum metric.

The implementation stores \(g,\partial_p g,\partial_p\partial_qg\) and computes \(\Gamma,\partial\Gamma\) at each point. It differentiates the first covariant derivative of \(\psi\), subtracting connection terms on **three** covariant indices. The curvature sign and gauge rows are checked by an independent nonlinear method: replace \(g,\partial g,\partial^2 g\) by their values for \(g\pm\varepsilon h\) and central-difference the full nonlinear coordinate Einstein tensor. This evaluates the same continuum derivative by another algebraic path, with independent finite perturbation steps \(\varepsilon=10^{-3},3\times10^{-4},10^{-4}\). The analytic Riemann curvature contraction is separately checked against the exact Kerr and Schwarzschild Kretschmann invariant. The perturbation profiles for this experiment have ten nonzero independent-component amplitudes at generic points.

For a pure coordinate perturbation \(h=\mathcal L_v g\), the two independent controls are
\[
 Z_a=\square v_a+R_{ab}v^b,\qquad
 \delta G_{ab}=\mathcal L_v G_{ab}.
\]
Here the vector \(v^a\) is an explicit analytic Fourier-mode amplitude. Its metric Lie derivative is constructed from the metric derivative and analytic first derivative of \(v^a\). Its wave operator is separately evaluated from \(v_a=g_{ab}v^b\). The Lie derivative of the background Einstein tensor uses a fourth-order stencil on \(G_{ab}\) itself; differentiating the curvature of tabulated backgrounds can amplify their finite interpolation errors. Setting this independently computed \(\mathcal L_v G\) to zero would mix interpolation error into the Ward-identity check.

Both derivative directions use fourth-order centered real stencils. Time and azimuthal derivatives are exact Fourier factors. Coordinates are bounded away from the axis and lie outside the surface even for nested stencils. Tensor defects below use the positive Frobenius norm in the explicitly defined Eulerian tetrad, with normalization for pure gauge given by the sum of the reduced-wave norm and trace-adjusted gauge-row norm. This is a local component error, with units of each operator row set by \(r_e^{-2}\).

## Executed patch checks

There are 72 evaluations of the BU0 401-point spherical packet, rotating BU8 201- and 401-point packets, and mass/spin-matched Kerr, mass-matched Schwarzschild and flat controls. The exterior positions are \((x,\cos\theta)=(1.55,.35),(2.1,.65)\); tested Fourier pairs are \((m,W)=(2,1.15),(-2,1.15-.08i)\). Repeating the calculation at spatial steps .04,.02,.01 exhibits approximately fourth-order reduction of the coordinate-covariance defect for the three analytic metric controls.

At step .01 the maxima over both positions and both Fourier modes are

| Background | Relative nonlinear Einstein agreement \(\varepsilon=10^{-4}\) | Relative vector-wave identity error | Pure-gauge vacuum defect | After subtracting \(\mathcal L_v G\) |
|---|---:|---:|---:|---:|
| BU0 401 | 8.98e-9 | 8.41e-9 | 1.83e-6 | 9.74e-8 |
| BU8 201 | 9.04e-9 | 7.13e-9 | 1.66e-5 | 1.81e-7 |
| BU8 401 | 9.04e-9 | 6.16e-9 | 2.46e-6 | 1.30e-7 |
| matched Kerr | 9.02e-9 | 3.25e-9 | 3.38e-9 | 3.40e-9 |
| Schwarzschild | 9.01e-9 | 3.29e-9 | 3.39e-9 | 3.42e-9 |
| flat | 9.17e-9 | 2.18e-9 | 2.98e-9 | 3.01e-9 |

The Kerr and Schwarzschild Kretschmann invariant relative errors are below \(4.42\times10^{-8}\) at this step. The analytic Kerr covariance defect decreases from \(8.70\times10^{-7}\) at .04 to \(5.44\times10^{-8}\) at .02 to \(3.40\times10^{-9}\) at .01. The largest BU8 401 background Lie-derivative defect, \(2.34\times10^{-6}\), accounts for the principal discrepancy of its pure-gauge residual from exact vacuum. This provides numerical grounds for treating interpolation of the exterior curvature derivatives as a separate error source. Reducing the stencil alone increases the BU8 vacuum defect from \(2.80\times10^{-7}\) at .02 to \(2.46\times10^{-6}\) at .01. Reducing source-grid spacing, in contrast, substantially improves the .01 defect between the BU8 201 and 401 models. These finite-data results bound only the tested jets.

The ratios of the connection term norm to the scalar principal term norm for the arbitrary tensor profile at \((m,W)=(2,1.15)\) on BU8 401 are 4.59 and 6.59 at the two positions; the curvature-to-principal ratios are .253 and .149. Individual terms depend on coordinate component choice and the tested perturbation. Their sizes demonstrate why a componentwise scalar operator on this chart misses substantial terms.

## Frequency-polynomial assembly

Stationarity and axial symmetry give the exact local spatial-jet ansatz
\[
 E^{\rm wave}=\sum_{|\alpha|\le 2}
 (B_{\alpha0}+WB_{\alpha1}+W^2B_{\alpha2})
 \partial_x^{\alpha_1}\partial_\theta^{\alpha_2}\psi,
\]
where each block acts on ten symmetric-component amplitudes in explicit upper-triangular index order. The Lorenz gauge uses the same columns with four output components and polynomial degree at most one. Each local coefficient block is constructed by applying the tensor row to the unit spatial jet at \(W=0,1,-1\), thereby recovering the three polynomial coefficients by exact interpolation. The highest spatial and temporal derivative coefficients must be \(-g^{xx}I/2,\ -g^{x\theta}I,\ -g^{\theta\theta}I/2,\ +g^{tt}I/2\), respectively (the mixed derivative is entered only once). The reconstructed quadratic terms on derivative jets and on the gauge constraints must vanish. Evaluating all these columns against the independently differentiated arbitrary tensor profile at \(W=1.15-.08i\) reconstructs the direct local wave row and the constraint to relative errors \(5.81\times10^{-16}\) and \(2.39\times10^{-16}\), respectively, over 24 cases covering \(m=-2,0,2\). At BU8 401, \(m=2\), the fractions of the local zeroth-spatial-derivative block Frobenius norm carried by off-diagonal entries are 0.931 and 0.967; these are explicitly coordinate-dependent.

This is a reusable local assembly kernel for a future two-dimensional coupled tensor discretization. A global Lorenz-constrained tensor exterior response including a radiation boundary and elimination of residual pure gauge solutions remains necessary. The checks do not determine an outgoing stellar pole or close G23 AC-03/04. The existing G21 predecessor evidence is unaffected.

## Replay

Run with Python, NumPy and the original three G22 checked packet/manifest pairs. The helper inherited from G23 verifies the identities against the pinned packet index. The results also include the identities of all three used input pairs.

~~~bash
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_next/tensor
python3 "$d/tensor_action.py" "$G22_PACKET_ROOT" "$RUN/tensor-results.json"
python3 "$d/frequency_blocks.py" "$G22_PACKET_ROOT" "$RUN/tensor-frequency-blocks.json"
cmp "$RUN/tensor-results.json" "$d/results.json"
cmp "$RUN/tensor-frequency-blocks.json" "$d/frequency_blocks.json"
~~~

See the preceding [covariant G23 strong-form derivation](../../G23_development/action/DERIVATION.md), [finite real-shell exterior](../../G23_development/exterior/README.md), and [Krüger & Kokkotas, time-domain Hilbert gauge](https://arxiv.org/abs/2008.04127) for the relation between the local equations and the intended full stellar calculation.
