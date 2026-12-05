# G25 polar weak-shear spectrum on the smooth synthetic shell

Base 009827852fb78ef78b6fab1f71771df22aafb702. AC-G25-01 remains partial. The earlier G25 polar result provided one converged matching root and several frequency continuations. This experiment counts specific windows, reconstructs common profiles, and measures the unconstrained tangential coordinate. AC-G25-03 has a separate source-dependent test.

## Model, construction and replay

Use the same quadrupolar single-current synthetic barotrope with central enthalpy 0.15, solid between 0.8 and 0.98 times the stellar radius, and uniform ratio s=mu/(epsilon+p) inside the shell. Use the G07/G12 geometric amplitude conventions, exp(-i omega t), k=GM omega/c^3 and w=omega R/c. The backgrounds are shared with the prior DOP853 probe. The new interior propagators use fixed mesh RK4 on three enthalpy segments with geometric spacing towards the corresponding regular singular endpoints. The regional linear operator matrices are affine in w² on this barotrope. Sampling their complex-frequency reconstruction against direct RHS calls gives worst relative discrepancy below 5e-16 on every mesh. For s=0 independently integrate all three regions with the four-variable fluid chart. The mesh comparisons share the center and surface cuts as well as the background, and therefore measure propagation resolution only.

For s>0 the center has two regular amplitudes. The inner solid contact transmits H1,K,H0,W, admits a free solid V, and sets T2=0. The outer contact transmits the same four variables, with zero T2 there; three regular ocean columns supply the remaining unknowns. The sixth equation uses the full two-vector Zerilli wedge. The s=0 determinant uses four fluid matching equations and the outgoing wedge in a 5 by 5 matrix. The previously checked total normal traction follows from the algebraic equation. For positive s the two zero-traction rows act on the solid side. On the fluid-only system both disappear.

The count uses the **raw determinant** on a fixed circle with 32 points and the interleaved 16-point ring. Column-normalized matrices enter only residuals and local root polishing. On the tested right-half-plane disks, fixed RK4 updates have polynomial frequency dependence in the barotropic bulk; the vacuum master map has no frequency denominator. The primary outgoing ray uses fixed angle 0.5, endpoint 200 in mass units, order 14 and relative tolerance 2e-10. This avoids a frequency-dependent endpoint and division by an exterior solution component. Asymptotic series denominators exclude k=0. Compactified collocation provides an independent exterior comparison. Adaptive ray error and finite sampling preclude rigorous zero counts. The negative imaginary axis is outside all disks. Check the integer winding, maximum phase increment, and off-window control directly in each grid result.

Run from repository root (Python 3 with NumPy and SciPy; versions in the JSON).

```bash
d=artifacts/full_gr/followup_20261202/g25
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 96 192 384 768 1536; do
    python3 "$d/shell_window.py" --n "$n" --out "$d/grid_$n.json" || exit 1
done
python3 "$d/check_shell_window.py"
```

## Measured outcomes

The fixed radius is 0.00015 in k. For s=.003 the circle is centered on the historical elastic DOP853 root. For s=0 and 1e-5 the same circle is centered on the historical fluid seed. Each yields winding +1 for both exterior solvers on meshes with 192, 384, 768, 1536 steps per segment at both angular resolutions. The s=.003 control displaced by four radii along the real axis has winding zero. The maximum 16-point phase increment over the finest seven experiments is 0.631 rad. A 96-step mesh generates a spurious unstable off-window solution at s=1e-5 (0.171103 + 0.0005124 i) and winding zero within the target window. This failure survives the root solver's success flag and an extremely small local matrix residual. All coarsest data are retained.

Finest s=.003 gives k=0.166035790434 - 2.01553629e-7 i, within 2.1e-11 of the prior adaptive root. Finest s=0 gives Re k=0.171533929151. Only the regular fluid solution supplies the reference. The common-coordinate metric weights each of H1,K,W by its fluid radial Euclidean norm, samples 201 equidistant radii 0.01 to 0.999, and fits a **single complex amplitude** by least squares. The shell V uses this same amplitude on a separate 201-point shell grid. The weights are numerical comparison conventions; a canonical mode-energy norm would require a separate derivation.

| s | Re k | Relative common-profile error | Relative shell V error |
|---:|---:|---:|---:|
| .003 | .166035790 | .212895 | 36.6750 |
| .001 | .175544019 | .052128 | 1.10557 |
| .0003 | .172879595 | .018619 | .40263 |
| .0001 | .171988447 | .006364 | .37844 |
| .00003 | .171672807 | .001963 | .11089 |
| .00001 | .171580442 | .0006594 | .08706 |

The last weak-shear real shift relative to the same-mesh fluid solution is 2.71e-4 fractionally. The matched determinant has one well-separated small singular value at this root (3.55e-17 versus 0.274 after column scaling). T2 relative to the maximum common-component amplitude is 2.19e-7 there, while the inner and outer tangential slips remain 0.0879 and 0.1611 times the reference shell V RMS. Mesh refinement 768 to 1536 changes the weak-shear V discrepancy from 0.08749 to 0.08706. Apparent metric and frequency recovery significantly precedes full tangential-profile agreement. A result from a single small singular value is especially unreliable at low shear if the oscillatory shell propagation is underresolved.

In these charts the fluid barotropic V equation and the solid V equation would require t/H = (2xg-2)V + x²H1 - 2 exp(Lambda) W for a smooth matched pointwise limit of their derivatives with t=T2/s. Setting T2 to zero at a contact for each positive s does not impose a zero value for that fluid combination across the bulk. The experiment allows tangential slip and tests the actual fluid chart at exactly zero shear. It demonstrates finite-window recovery of one metric/displacement-dominated response and quantifies the remaining difference in V. Singular-limit control of all families, treatment of possible shear-mode crossings and a damping error budget remain open. No change to the production solver, global count, or public mode labels follows.
