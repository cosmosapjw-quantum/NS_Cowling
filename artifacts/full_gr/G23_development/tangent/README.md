# Stationary axisymmetric tangent of the rapid BU4 star

Vary the polar-to-equatorial coordinate axis ratio \(q=r_p/r_e\) at fixed central rest density \(0.00128\), uniform rotation and \(p=100\rho_0^2\) in the G22 geometric mass units. The unperturbed BU4 member has \(q=0.8\), \(\Omega/\Omega_K=0.5911\) on the 401-point mesh. Fourteen new Einstein–Euler equilibria cover two source meshes (201×101 and 401×201) and \(q=0.8,0.8\pm0.008,0.8\pm0.004,0.8\pm0.002\). Each central solution has the exact stdout SHA-256 of the original G22 BU4 run at its resolution.

Use fixed quasi-isotropic coordinates \(x=\bar r/r_{e0}\) and \(t'=ct/r_{e0}\) across each sequence, with \(r_{e0}\) the radius of its central solution. At each point evaluate the two neighbors at their own compactified \(s=xr_{e0}/(xr_{e0}+r_e(q))\). Difference field values only after this pullback. Every member has the same asymptotic lapse normalization. Differentiating these stationary axisymmetric spacetimes gives an \(m=0\), zero-frequency tangent through equilibria with moving matter boundaries. The field packet records all five nonzero metric components and the energy density, pressure, enthalpy and contravariant four-velocity components on 3,600 common points strictly inside or strictly outside the star. The circular metric symmetry supplies the zero components. Metric and four-velocity use \((t',x,\theta,\phi)\) with the line element divided by \(r_{e0}^2\); energy and pressure are scaled by \(r_{e0}^2\). Exterior fluid variables are represented by zeros and the explicit support mask. The moving surface is excluded from the sampled field and has no junction residual here.

## Independent equations

In the quasi-isotropic line element let \(N=e^\nu,A=e^\alpha,B=e^\beta\) and \(w\) be the dimensionless frame dragging. The spatial metric is a warped product of \(A^2(dx^2+x^2d\theta^2)\) with a circle of radius \(F=Bx\sin\theta\). For \(L=\partial_x^2+x^{-1}\partial_x+x^{-2}\partial_\theta^2\),

\[
{}^{(3)}R=-2A^{-2}(L\alpha+F^{-1}LF),\qquad
K_{ij}K^{ij}=\frac{F^2}{2N^2 A^2}\left[w_x^2+x^{-2}w_\theta^2\right].
\]

The stationary azimuthal shift gives \(K=0\), and the normal-observer energy is \(E=(\epsilon+p)/(1-v^2)-p\). Evaluate the Fréchet derivative of \({}^{(3)}R-K_{ij}K^{ij}-16\pi E\) by a complex step in the perturbation of the real metric potentials and raw fluid fields; a fourth-order physical-coordinate stencil supplies spatial derivatives. The JSON also stores direct secants of the nonlinear constraint components. The raw Euler first-integral residual tests \(\delta H+\delta\nu-\delta(v^2)/[2(1-v^2)]-\delta\nu_c\); central enthalpy is fixed. A separate velocity check evaluates \(\delta[(\Omega-w)^2F^2/N^2]\) against the derivative of the original source velocity.

At the finest source mesh and parameter step 0.002 the derivatives per unit axis ratio were \(M'=-0.82320738,\ M_b'=-0.90385017,\ J'=-4.08857013\). The 0.004-step values were −0.82301368 and −4.08789291 for \(M',J'\). The 201-point results at step 0.002 were −0.82129883 and −4.08491367. Three independent vacuum-sphere Komar evaluations at \(x=3,5,8\) reproduce the finest source derivatives to within \(9.0\times10^{-5}\) relatively for mass and \(4.2\times10^{-5}\) for angular momentum. The isentropic first-law residual \(|M'-\Omega J'-e^{H_c+\nu_c}M_b'|/|M'|\) is \(4.23\times10^{-5}\).

| Sample \((x,\theta)\) | \(\delta{}^{(3)}R-\delta K_{ij}K^{ij}-16\pi\delta E\), in \(r_{e0}^{-2}\) per unit \(q\) | Relative defect |
|---|---:|---:|
| (0.32, 0.65) | +0.000864 | 0.124% |
| (0.52, 1.05) | +0.001515 | 1.078% |
| (0.68, 0.88) | +0.000600 | 0.210% |
| (1.45, 0.72), vacuum | −0.0000099 | 2.28% |

Here the relative defect divides by the largest magnitude of the three differentiated terms, and the spatial stencil step is 0.025 in both dimensionless coordinates. On the interior the maximum Euler residual is \(8.36\times10^{-9}\). At the vacuum point the differentiated terms are small and their cancellation depends on the stencil: the relative defect ranges from 0.82% at step 0.035 to 46% at step 0.012. The field is supplied with these empirical errors and finite support. The derivative steps do not establish uniform second-order convergence through the moving fluid surface.

Finally \(C_\mu=\nabla_\nu\bar h^\nu{}_\mu\) was calculated on the unchanged base connection with independent centered differences. The radial covector component per unit \(q\) at the first sample is −0.13345 (−0.13346 at spatial step 0.035). The derivative in the native quasi-isotropic coordinates thus needs a further gauge transformation for a Lorenz-gauge solver. Its nonzero asymptotic mass and angular momentum charges also distinguish this stationary variation from any residual gauge vector decaying sufficiently at infinity, and from a fixed-charge free stellar oscillation. No oscillation frequency or QNM count is inferred.

## Reproduction

From the repository root, let `BUILD` contain the original G22 archive’s `build/id_201_101/rnsid` and `build/id_401_201/rnsid` (set `BUILD` to its `build` directory). The driver verifies both binaries against the G22 tracked receipts. Select an empty `RUNS` scratch directory, and set `OUT` to an existing result directory. Each raw stdout digest, input command and global charge vector is included in `tangent.json`.

```bash
study=artifacts/full_gr/G23_development/tangent
OPENBLAS_NUM_THREADS=1 python3 "$study/make_models.py" "$BUILD" "$RUNS"
OPENBLAS_NUM_THREADS=1 python3 "$study/stationary_tangent.py" "$RUNS" "$OUT"
```

The original solver/source identities and cold-equilibrium conventions are recorded in [the G22 handoff](../../G22/background_handoff.json).
