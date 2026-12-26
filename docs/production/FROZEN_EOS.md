# Cold npe response from the locked SFHo slices

The two SHA-256 pins in `compose_modes/frozen_eos.py` cover
`package_inputs/sfho/beta_slices.json` and `sfho_slices.npy`. The adapter
uses `compose_eos.rkte_lagrangian_star.EOS` for both the background and
the perturbed material. The equilibrium reconstruction integrates the
pressure of the 0.1 MeV beta slice, anchored near 0.331 fm⁻³. The model
takes this as its s = 0 baseline. This is a calibrated approximation.
For example, the maximum fractional discrepancy in reconstructed versus
source energy per baryon at the tabulated cold nodes is 2.82e−4.

## Derivatives

Let x = ln(n / 1 fm⁻³), let a prime denote d/dx, and measure the energy
per baryon e in MeV including rest energy. At fixed zero entropy the model
closes the composition dependence with one charge-neutral npe fraction Y,

$$
e(x,Y)=e_\beta(x)+\tfrac12 H(x)[Y-Y_\beta(x)]^2,\qquad
q=e_\beta'=P_\beta/n,\qquad \mu=e_\beta+q.
$$

The RKTE base takes H from the composition derivative of the baryonic
chemical difference and the degenerate electron response at equilibrium.
The calibrated core starts at 0.15848932 fm⁻³. Between that density and
0.08 fm⁻³ the base extends log H and tapers the response with a quintic
weight. Below 0.08 fm⁻³ it sets H = 0. The low-density equilibrium tail
uses a 4/3 polytrope below 10⁻⁶ fm⁻³. Muons, finite-rate relaxation,
crustal composition buoyancy, elasticity, neutrino transport and thermal
stratification are all outside this closure.

Along beta equilibrium, dP/dn = q + q′. Holding Y fixed at its initial
equilibrium value adds H(Yβ′)² to this derivative. The energy density
derivative is μ on both paths because the first composition derivative
vanishes at equilibrium. Hence, in units of c²,

$$
\chi_\beta=(q+q')/\mu,\qquad
\chi_Y=\chi_\beta+H(Y_\beta')^2/\mu,\qquad
D=\frac{\chi_Y-\chi_\beta}{\chi_\beta\chi_Y}.
$$

Along the background, dh = dP/(ε+P) = d ln μ. Using the vacuum chemical
potential gives h = ln(μ/μvac). The response table spans the surface
cutoff through the center. It includes every source density knot in the
composition layer as well as a separate log-density grid. The solver checks
the material on the sampled interval and checks interpolant bounds on the
common partition. The perturbed operator directly inverts enthalpy on each
original pressure interval, including the analytic tail. It evaluates
χβ there and combines it with the interpolated D. Causality is tested on
the propagation grid. This gives no continuum bound on a nonlinear derivative. The high-density end of the pinned table contains
acausal states. Successful tests at two central densities do not license
that entire table.

## Reproduction

Run in the checkout with `PYTHONPATH=python_frontend:.` and a qualified
Fortran builder. `source_dir` can instead point to the directory containing
the two pinned files. A missing file or changed digest stops the calculation.

```python
from compose_modes.frozen_eos import prepare_sfho
from compose_modes.buoyancy import identify_stratified

bg, response, source = prepare_sfho(.35, native_samples=32769, response_points=2049)
result = identify_stratified(bg, (30., 400.), ell=2, inverse_gap=response,
                             step_hz=1.)
print(source, result["status"], result["reason"])
for row in result["modes"]:
    print(row["label"], row["frequency_hz"])
```

The surface cutoff here is h = 3e−8. Frequencies use asymptotic time.
The labels come from oriented radial nodes and endpoint phases within
this model. They do not assign a continuously tracked family between stars.

| Central density (fm⁻³) | M (IAU nominal solar units) | R (km) | g2 (Hz) | g1 (Hz) |
|---|---:|---:|---:|---:|
| 0.35 | 0.81448659 | 12.05770926 | 45.627202 | 123.733927 |
| 0.55 | 1.51769638 | 11.83237916 | 36.621261 | 104.165446 |

For 0.35 fm⁻³, the full spreads across response and TOV meshes of
513/8193, 1025/16385 and 2049/32769 were 0.000290 Hz and 0.000585 Hz.
The [path and refinement study](SIGNED_ORDERS_20261226.md) reports the
additional propagation shifts and physical scope.
The pressure-variable cross-check integrates in log radius with DOP853,
sampling direct material derivatives on its own density grid. It uses the
same equilibrium geometry. Each root brackets a sign change within
±0.01 Hz. The fixed-Y and beta derivatives are also checked by differences
of P and ε along both paths.

For 0.55 fm⁻³, the independent pressure-coordinate RKTE TOV integration
on the same EOS agreed within 5.0e−8 km in geometric mass and 1.1e−7 km
in radius. Comparison uses GM/c² in km since the solar mass conversions
in the two TOV codes differ. These checks are reproduced by
`python3 -m pytest -q python_frontend/tests/production/test_frozen_eos.py`.
The finest pressure brackets are reproduced by the separate
`validation/reference/check_sfho_sequence.py` experiment. These tolerances
measure discretization and numerical consistency. The
uncertainty due to the physical approximations in the EOS remains open.
