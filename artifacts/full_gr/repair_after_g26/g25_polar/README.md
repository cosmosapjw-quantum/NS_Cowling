# G25 polar weak-shear reduction, resonances and forced response

This is supplemental evidence for **AC-G25-01**. AC-G25-03 concerns the Samuelsson–Andersson axial/torsional historical background and uses a separate calculation. Here we fix the previously declared smooth synthetic star, ell=2, core and ocean perfect fluids, solid at x=r/R in [0.8,0.98], s=mu/(epsilon+p)>0 constant in that shell, k=GM omega/c³, w=omega R/c and exp(-i omega t). Both contacts allow tangential slip. The physical normal traction is continuous and T2 vanishes at each contact. We reuse the previous six-dimensional full-GR matching operator with the [Krüger–Sotani Appendix A](https://arxiv.org/abs/2411.03940) solid block.

## Local operator recovery

Write f=x d/dx, let L act on fluid data y=(H1,K,W,V) and let H=epsilon+p in G07 dimensionless units. The scaled solid chart includes h=H0 and t=T2/s. The slow tangential field on fluid states satisfies

```
t0(y) = H [(Ly)_V − exp(Lambda) W − (2−ell)V] .
```

Let P0 y=(H1,K,H0_fluid,W,V,t0) and A_s denote the solid operator. Superscript 6 selects the traction equation. Correct the H0 row by

```
delta H0 = [x t0' + t0 L − (A_s P0)_6] / (A_s)_(6,H0) .
```

Here the rows t0 and H0 act on every basis vector of the four-dimensional fluid space. The prime differentiates the row at fixed fluid coordinates. The coefficient s (A_s)_(6,H0) tends to exp(2 Lambda)[(ell−1)(ell+2)/2+3m/r−4 pi x² epsilon]/(8 pi), with epsilon normalized by R². This follows by differentiating the X,T1 algebraic elimination at s=0. On a smooth compact subinterval where H and the fluid algebraic denominator are bounded away from zero, the nominal 1/s forcing in (A_s P0)_6 cancels by the fluid tangential Euler equation. The remaining numerator and its radial derivative stay finite at fixed nonzero w. Consequently the correction and its derivative are O(s). Rows 1–5 have smooth coefficients there and reduce to the fluid equations. Row 6 equals the transported derivative of t0 by construction. Thus the corrected embedding P_s has full six-row defect O(s) in the smooth bulk. A pointwise assignment t=0 on all fluid data would impose an extra, generally incorrect constraint.

All four fluid basis columns, five radii x=.807,.85,.90,.94,.973, two complex w and two fourth-order derivative spacings were tested. The maximum relative Frobenius defect ||A_s P_s−x P_s'−P_s L||/||x P_s'+P_s L|| is 3.272e−4 at 1e−6, 3.271e−6 at 1e−8, and 3.271e−8 at 1e−10. The uncorrected lift approaches 0.01700 on this grid; its first five rows alone miss the discrepancy. Finite-precision cancellation eventually limits the sixth-row check. Exactly s=0 uses the regular fluid chart; the local estimate imposes no extra tangential condition at the contacts.

## Discriminating shell calculation

For proper shear speed c sqrt(s), radial shear phase at high radial order is w integral exp(Lambda−Phi) dx / sqrt(s). On the shell at the reference fluid frequency the numerator is 0.3689144348. Choose a half-wave index j=18 or 36. The off-resonance material has phase/pi=j+0.5. To find a near-resonance, vary s in the phase interval j±.45 and locate a zero of outer scaled shear traction induced by unit free inner V, with zero initial metric/W and zero inner traction, at the **real** fluid frequency. This is one transfer-matrix coefficient. A scalar elimination dividing by it would introduce an artificial pole. Neither the material search nor the choice of integration window uses an elastic eigenfrequency as input. The physical six-column determinant uses the shear column directly. Double the radial resolution with s held fixed; this independently displaces the tuning pivot from exact zero. Compare collocation and complex-ray outgoing contours at 8 and 16 samples; raw determinant windings agree in every run. Root profiles were polished with collocation in both meshes. Individual damping error budgets remain open.

We fix each window at the same-mesh fluid root and choose radius 0.15 Re(k_fluid)/j for both resonant and nonresonant material. The finest results are:

| Half-wave band | Material s | Winding | Re k values in window | Shell V discrepancy (single fitted common-field amplitude) |
|---|---:|---:|---|---|
| 18, off | 4.02910e−5 | 1 | .1717210335 | 13.94% |
| 18, near pivot zero | 4.24816e−5 | 2 | .1715156168, .1717478119 | 33.43 times, 2.68 times |
| 36, off | 1.03506e−5 | 1 | .1715821118 | 6.94% |
| 36, near pivot zero | 1.06350e−5 | 2 | .1715287233, .1715875616 | 34.09 times, 2.62 times |

The conserved count and split roots distinguish a physical shear response in the finite windows from a singularity of the reduced matching chart. A large V mismatch persists for individual normalized modes even as the metric and radial eigenfunctions approach the fluid profiles. The data span two finite harmonic bands; they do not prove an infinite sequence of crossings or failure of the continuum zero-shear limit.

## Response of the pole pair to a common metric drive

To compare an observable linear response across different numbers of poles, impose unit forcing in the outgoing Zerilli wedge equation, using the same asymptotic normalization, and set all other matching-equation sources to zero. This defines a specified driven boundary problem; the absolute amplitude is in the declared wedge convention. Integrate the four resulting fields as (2 pi i)^{-1} contour integral F(k) dk; the integrals sum residues of every enclosed pole. This gives complex fields with physically matched drive amplitude and phase across the elastic and perfect-fluid calculations. Use 201 radii per component, 16-to-32 angular refinement and two different exterior/mesh combinations.

| Band | Relative H1, K, W, V errors of near-resonant integrated response |
|---|---|
| j≈18 | 2.184%, 2.407%, 2.051%, 18.549% |
| j≈36 | 0.546%, 0.602%, 0.513%, 5.772% |

At j≈36 the off-resonance single-pole response has V discrepancy 7.011%. The prescribed drive sums both members of the resonant pair and substantially reduces the large individual tangential discrepancies. This scoped fluid-like response and the six-row local construction resolve distinct pieces of AC01. A general error estimate controlling stellar interfaces, arbitrary material profiles, eigenprojection norms, and the infinitely many possible elastic overtones as s→0 remains open. Retain partial acceptance for the full node.

To replay on the repository checkout, set PYTHONPATH=python_frontend, OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1 and PYTHONDONTWRITEBYTECODE=1. Use python3, NumPy and SciPy. The historical G25 solver byte hash appears in each n*_j*.json. No external data or native kernel is required.

```bash
d=artifacts/full_gr/repair_after_g26/g25_polar
python3 "$d/fluid_graph.py"
for j in 18 36; do
    n=$((32*j))
    m=$((64*j))
    python3 "$d/weak_shear.py" --n "$n" --harmonic "$j" --out "$d/n${n}_j${j}.json"
    python3 "$d/weak_shear.py" --n "$m" --harmonic "$j" --repeat "$d/n${n}_j${j}.json" --out "$d/n${m}_j${j}.json"
    python3 "$d/residue_packet.py" "$d/n${n}_j${j}.json" --n 32 --method collocation --out "$d/packet_j${j}_collocation.json"
    python3 "$d/residue_packet.py" "$d/n${m}_j${j}.json" --n 32 --method ray --out "$d/packet_j${j}_ray.json"
done
python3 "$d/check_results.py"
```
