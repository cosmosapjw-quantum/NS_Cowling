# G26 counter-moving spherical spectrum

## Operator and domain

For equilibrium npe matter set the coupling s=0 and the ordinary displacement and metric perturbations to zero. In Gualtieri et al., [arXiv:1404.7512](https://arxiv.org/abs/1404.7512), Eqs. (64)–(69), let U=x^l δμ_lm with x=r/R, where R is the full stellar radius. Write g_tt=−exp(2Φ)c² and g_rr=exp(2Λ). For B=(∂δμ/∂n_e) at fixed n_b and h=exp(Φ) n_e²/(μ_n n_b y), the decoupled homogeneous equation reduces to

```text
−(p U′)′ + q U = k² w U,       k = ω R/c
p = x² h exp(−Λ)
q = l(l+1) h exp(Λ)
w = −x² exp(Λ−Φ)/B .
```

All derivatives here use x. The sign B<0 gives w>0; the longitudinal counter-current characteristic speed squared in the local frame is −h B exp(−Φ) in units of c². B and h are in reciprocal units. The code allows center-to-crust, center-to-thermal and thermal-shell intervals. At a regular center U behaves as x^l. At an impenetrable crust with h>0 require U′=0. At a thermal edge with h tending linearly to zero, regularity suppresses the logarithmic solution and requires pU′→0. Integrating the strong equation gives the finite-edge derivative U′=(q−k²w)U/p′. These two surface cases share the natural flux condition of the weak form and differ in the strong boundary condition. The l=0 constant chemical potential is present as a zero solution of the spatial operator; it needs a separate physical conserved-number constraint if used in a dynamical monopole calculation. The Table I experiment uses l=2. The earlier [Kantor–Gusakov radial study](https://arxiv.org/abs/1105.4040) motivates the temperature dependence and shrinking domain. The nonradial decoupled treatment is [Gusakov et al., arXiv:1211.2452](https://arxiv.org/abs/1211.2452).

The code assembles the conforming P1 bilinear forms for the gradient, angular term and positive mass using six Gauss points per cell, rejecting unstable or acausal sampled profiles. Independent two-sided shooting evolves U and pU′, matches their normalized determinant and uses explicit DOP853 integration and bracketed roots. Input coefficient profiles are shape-preserving cubic interpolants. These are real decoupled eigenfrequencies. They supply no radiative imaginary part or coupled complex QNM.

## Controls from known spectra and an explicit analytic material

The flat constant-coefficient sphere gives k=v z_ln/x_c with j'_l(z_ln)=0. A thermal sphere with h=1−x² and constant B has squared eigenfrequencies (−B)[(l+2j)(l+2j+3)−l(l+1)], as follows by acting on the highest power of the finite polynomial in x² times x^l. Tests check the first three roots of both systems, shooting versus FEM, the l=0 static root, and a shell with two thermal ends. A test found cancellation at a thermal PCHIP endpoint when the interpolated zero was compared bitwise. The shooting initialization now uses q(edge)=0 from the validated exact endpoint samples. All three radial test functions passed.

For the independent stellar control take constant x_e=0.1 and energy density ε_0(n_b)+A(n_b)(n_e−x_e n_b)²/2, where ε_0 is the n=1 relativistic rest-density polytrope and A=3μ_n/n_b. Thus B=−A and (∂P/∂n_e) at equilibrium vanishes exactly. Choose y=x_e/[(1−x_e)(1−θ²)] with θ=T∞/Tc∞, no relative-current penetration at r/R=.88. This is an explicitly prescribed nondissipative effective material. Its kinetic row is equivalent to a positive effective neutron entrainment coefficient Y_eff=n_b/[μ_n(1+y)] after charge neutrality eliminates the proton current. The TOV solution has M=1.22205 M_sun, R=12.03005 km, and C≈.15. The l=2 FEM values at θ=0 and 128 cells are 1.6373363, 2.9473921, 4.1786440. Shooting returns 1.6373310 and 4.1780562 for the first and third, relative differences 3.21e−6 and 1.41e−4. At θ=.4,.8 the three frequencies follow sqrt(1−θ²), since h alone changes by the uniform factor (1−θ²). The source-sampled grid was varied independently of the eigenfunction mesh. These synthetic controls support the solver's limiting behavior.

## Reconstructed Model A against Table I

The independent source pipeline in the neighboring reference directory reconstructed the author-drawn h(x,T) centerlines from Fig. 3, HHJ npe beta-equilibrium susceptibility B, the core TOV metric and the thermal/crust endpoints. Source frequencies were withheld from the eigenproblem. The eigenvalues k are frequencies measured in c/(2πR) when frequency denotes cycles/s. The compact NPZ inputs are reproducible from the source archive and reference code. `run_table.py` records each input hash and exports radial eigenfields for the 256-cell results.

| T∞ (K) | k from the source reconstruction, R=12.17 km | Gualtieri Table I | R=12.2 km, same plotted edge |
|---|---|---|---|
| 0 | .827459, 1.608345, 2.308952 | .8309, 1.6137, 2.3166 | .830439, 1.611879, 2.313420 |
| 3.16e7 | .793352, 1.558348, 2.140740 | .8008, 1.5794, 2.2203 | .796406, 1.562920, 2.149655 |
| 6e7 | .705400, 1.115730, 1.635921 | .7088, 1.1220, 1.6364 | .708795, 1.122590, 1.641327 |

All nine entries now have independently computed comparison values. At the nominal radius, only sf2 at 6e7 K lies inside the per-row mesh shift (128 to 256 cells) plus the half-step in the exported vertical coordinate and half the last printed table digit. The mesh shift is a finite-resolution diagnostic. Ref. [42] columns, signed residuals to both tables and all individual error terms appear in `table_score.json`. All nine sf0–sf2 node counts follow 0,1,2 for this separated fixed-l scalar problem.

The largest miss, sf2 at 3.16e7 K, has k=2.14074 versus 2.2203, a 3.58% deficit; the 128–256 mesh shift is .00325. Perturbing the Fig. 3 logarithmic h ordinate by up to one graphical half-stroke gives |δk/k|≤0.771% on a fixed domain with fixed B and geometry. This follows from the min–max principle because both stiffness terms are linear in h and the mass term is independent of h. The much smaller half-quantization estimate is based on the source vector centerline. The 0.000335 central lapse difference between source reconstructions would give |δk/k|≈0.000168 for a uniform lapse shift with the other data fixed.

The radius marker has independent provenance in the literature. At R=12.2 km, using the text density boundary of 2e14 g/cm³ at x=.8915635 instead of the Fig. 3 edge at x=.8929905 gives k=2.18441 for the discrepant mode, still 1.62% low. Those two alternative finite-crust models have k=(.831496,1.614425,2.317452) at zero T and (.798731,1.571643,2.184412) at intermediate T. For the hottest model, a 32-point terminal extrapolation gives x=.8849326; the joint 96-cell/edge variant is separately marked as a combined diagnostic. The supplied h graph does not identify an exact entrainment tensor, an exact crust matching radius or a uniform bound on all EOS/model errors. The detailed comparison is **PARTIAL_SCOPED**.

## Cost and reproduction

Core research measurements used single-thread BLAS under the shared lane lock. The TOV control used seven FE matrices, 4,416 quadrature points and two shooting roots, 18,900 RHS evaluations. The nominal Table I, radius variant and edge sensitivity added 9+3+3 matrices, and 8,064+4,608+2,880 quadrature points, respectively. Total is 22 matrices and two shooting roots, 38,868 scalar-site evaluations. Source acquisition, separate coefficient-background generation, development and pytest are outside this local operator count. `control.json`, `table_modes.json`, `table_radius.json`, `table_edges.json` and `table_score.json` preserve the measured results.

```bash
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=artifacts/full_gr/G26/radial
python3 "$d/run_control.py"
python3 "$d/run_table.py" "$COEFF_NOMINAL" "$d/table_modes.json"
python3 "$d/run_table.py" "$COEFF_R122" "$d/table_radius.json" --variant radius
python3 "$d/run_edges.py" "$COEFF_R122" "$d/table_edges.json"
python3 "$d/score_table.py"
python3 -m pytest -q python_frontend/tests/full_gr/test_superfluid_radial.py
```
