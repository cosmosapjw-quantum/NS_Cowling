# Opposite-parity test of the G21 density-derivative hypothesis

The `n=1` rest-density polytrope has `p=K rho²` and `epsilon=rho+p` in geometric units. Work at leading order in uniform rotation with `x=r/R`, `C=GM/(Rc²)` and positive `kappa=-omega_co/Omega`. With `H=epsilon+p`, the relativistic baryon-flux constraint in these variables is

```text
[x H exp(Phi+Lambda) W_l]' = l(l+1) H exp(Phi+Lambda) V_l .
```

Primes denote x derivatives. In the expanded row alone, replace `H' -> H' - alpha p'`, holding the TOV solution, dragging function, vorticity, metric and vacuum conditions fixed. Hydrostatic equilibrium gives `-p'=H Phi'`. For n=1, alpha=1 tests using the rest-density derivative in place of the total-energy derivative. The conserved current requires alpha=0. For n=0 the rest-density hypothesis also predicts alpha=0, since `epsilon=rho`. The saved n=0, alpha=1 rows test the distinct universal suppression of the pressure derivative. [Lockitch, Friedman & Andersson, Eqs. (5), (19)–(22) and Table IV, preprint version](https://arxiv.org/abs/gr-qc/0210102v1) · [Earlier axial-branch experiment](../../G23_development/g21_bridge/README.md)

## Opposite parity

Track the first tabulated positive polar-led mode for each m from its printed Newtonian frequency at C near zero. Subsequent steps predict the next eigenvalue by continuation and choose the fluid profile of greatest normalized overlap inside the search window. The published finite-C frequencies enter the comparison after this selection. Center regularity and W(1)=0 are built into the radial basis. The metric satisfies the decaying near-zone exterior condition. The solver retains equal numbers of axial and polar harmonics and includes the metric and flux equations in its oversampled pencil.

At C=0.165 the polar-led comparisons are:

| m | n | Table IV | Physical alpha=0 | Rest-density hypothesis | Relative error of hypothesis |
|---:|---:|---:|---:|---:|---:|
| 2 | 0 | 1.0039 | 1.003176 | 1.003176 | −0.0721% |
| 3 | 0 | 0.8438 | 0.843852 | 0.843852 | +0.0061% |
| 2 | 1 | 0.8780 | 0.873946 | 0.880142 | +0.244% |
| 3 | 1 | 0.7213 | 0.718019 | 0.722789 | +0.206% |

The n=0 controls use nine harmonic pairs. The n=1 sequences extend from seven to fourteen pairs with sixteen radial coefficients per field on the final seven cutoffs. Append a fifteenth pair at zero amplitude and evaluate its discarded equations on a displaced radial grid. At fourteen pairs the maximum absolute appended-row residual across the two n=1 m values and both alpha values is 3.35e−5, and the retained-row residual is below 7e−7. Both normalize the individually row-scaled equations by the largest sampled fluid-field amplitude. Adjacent-cutoff fluid overlaps exceed 0.99999 on the final step. At fourteen pairs with 14, 16 and 18 radial coefficients and newly centered test spaces at each alpha, m=2 yields [0.873923, 0.874048] (physical) and [0.880105, 0.880299] (diagnostic). The corresponding m=3 ranges are [0.718018, 0.718023] and [0.722788, 0.722795]. The spread is an empirical discretization check. Both compressible diagnostic predictions miss the 0.1% tolerance. Agreement of the earlier axial secondary modes with the substitution therefore does not extend across parity. The remaining discrepancy could arise from other equations, numerical truncation in the historical calculation, or differences in how the reference was generated. Its origin remains undetermined.

## Adjoint localization

For a simple real eigenpair in the fixed SVD test/trial spaces solve `(A+alpha D)v=kappa Bv` and the transpose system for y. Differentiating the projected equation gives `d kappa / d alpha = (yᵀDv)/(yᵀBv)`. Resolve D by harmonic and multiply its collocation rows by the five degree-four Bernstein polynomials on [0,1]. These polynomials sum to one and their weighted sum with coefficients j/4 equals x. Summing each signed response thus recovers the total derivative and its first radial moment without assigning a radial bin edge. The signed kernel can exhibit cancellations.

At C=0.165 and seven pairs, the n=1 axial secondary responses are −0.00185878 (m=2) and −0.00094599 (m=3). The lowest polar harmonic supplies 124.0% and 126.7% of these signed totals. The next harmonic supplies −23.7% and −26.1%. The signed first moments divided by the total are 0.664R and 0.731R. The n=1 polar-led branches at nine pairs respond with the opposite sign, +0.00603849 and +0.00465514. This mode dependence rules out interpreting the diagnostic as one uniform shift of the spectrum.

Eight individual harmonic/radial perturbations reproduce their adjoint derivatives by centered differences to 4.0e−12 in absolute kappa slope. Across forty integrated checks the largest centered-difference error is 1.4e−10 and the largest error integrating the slope from alpha=0 to 1 by Simpson's rule is 1.7e−9. These checks validate sensitivity of the projected operators. The result retains the open G21 physical-frequency gate. All frequencies and slopes here are dimensionless and leading order in spin.

## Reproduction

From the repository root with Python, NumPy and SciPy:

```bash
d=artifacts/full_gr/G21_cubic/sensitivity
python3 "$d/study.py" --output /tmp/g21-parity-adjoint.json
python3 "$d/study.py" --verify --output /tmp/g21-parity-adjoint.json
```

The driver uses two workers with one BLAS thread each, reuses the existing benchmark backgrounds and writes intermediate measurements in a temporary directory. `results.json` contains the continuation, harmonic-cutoff, radial/test-space, and local perturbation runs, including individual residuals, nearby candidate frequencies in the cutoff study and signed adjoint responses.
