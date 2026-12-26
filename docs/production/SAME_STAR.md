# SFHo polar oscillations on a common equilibrium model

`compose_modes.same_star.compare_sfho_poles(closure)` compares two
linearized stellar models at $n_c=0.55$ fm⁻³, $\ell=2$, $m=0$. Both use
the same [cold npe reconstruction](FROZEN_EOS.md), including its low-density
continuation, composition taper and pinned inputs. The accepted closures
are `equilibrated` and `frozen_composition`. Neither one has weak-reaction
damping. The only dissipative channel in this GR calculation is the
outgoing gravitational field. Frequencies use $\exp(-i\omega t)$, with
$t$ measured at infinity.

## Same physical model, two independent TOV integrations

Cowling uses the existing Adams background to $h=3\times10^{-8}$. GR
uses DOP853 with the same central enthalpy and tabulated pressure knots,
and reaches zero pressure at $h=0$. At a given resolution the two solvers
read the same inverse-gap table with linear interpolation in enthalpy.
Below the composition taper the gap vanishes, including through the
analytic vacuum completion. Both geometric mass and areal radius must
agree to relative $2\times10^{-7}$ before any spectra are compared. The
finest GR equilibrium gives $GM/c^2=2.241068475$ km and $R=11.83238033$ km.
In particular the finite-pressure Cowling endpoint is never used as the
vacuum junction for GR.

## Regular surface for the SFHo continuation

In the [LD operator](../../python_frontend/compose_modes/polar.py), write
$x=r/R$, $H=(\epsilon+P)R^2$ in geometric units and let $X$ be the
unscaled LD pressure variable. The outer law has $\Gamma=4/3$,
$\chi_{\rm eq}=dP/d\epsilon\sim h/3$ and $H\sim h^3$. Since
$h\sim C(1-x)/(1-2C)$ at compactness $C=GM/(Rc^2)$, define
$F_s=\lim_{x\to1^-}xX'/H$ evaluated on the free columns $(H_1,K,W)$
at $X=0$. The regular solution satisfies

$$
X(x)=-\int_x^1 H(u)\,[F_s+O(1-u)]\,du,
\qquad Q=X/H=-\frac{1-x}{4}F_s+O((1-x)^2).
$$

The implementation evaluates this leading coefficient at the small
positive cutoff, inserts $Q$ in the three displacement and metric slope
equations and takes a first-order inward step from the exact surface.
The exterior master map acts on the original $X=0$ surface columns.
The existing index-one matching engine keeps its original scope.

With $t_h=\log[(h_c-h)/h]$, the prefactor multiplying $x\,d/dx$ is
$h(1-h/h_c)/(r\,d\Phi/dr)$. The $Q$ equation adds
$r\Phi'(1+1/\chi_{\rm eq})Q$ before multiplication, from the hydrostatic
derivative of $H$. The alternative chart propagates $(H_1,K,W,V)$
directly with the [low-frequency equations](../../python_frontend/compose_modes/lowfreq.py).
In both charts the matrix is a linear combination of $1,w^2,w^{-2}$,
$w=\omega R/c$. Three real samples determine these coefficients once
per grid point. The mesh includes pressure and response knots, takes
separate one-sided derivatives at the tail join and subdivides each
pressure interval. Three RK4 passes vary the cutoffs, match point,
TOV and material resolutions, chart and exterior treatment.

## Counting and comparison

The five-dimensional matching matrix imposes four interior continuity
conditions and the exterior outgoing wedge. The complex-ray integration
and compactified collocation use fixed parameters within each disk.
A pilot scan selected these local disks. Numerical windings at 4, 8 and
16 points with off-grid checks must each give one, followed by rank-one
[inverse contour moments](RADIATIVE_CHECK.md) on 8 and 16 points and
local residual checks. The two low-frequency disks centered at 36.82
and 105 Hz also undergo negative controls. They must each have count
zero under the equilibrated closure.

The labels in the table refer to [signed Cowling orders](SIGNED_ORDERS_20261226.md)
from the windows 34–110 Hz (frozen only) and 1900–10500 Hz. For the
two $V$ passes we project the matched complex displacement into the
same normalized kinetic comparison space as Cowling, weighted by
$[H\exp(\Lambda-\Phi)]^{1/2}x^\ell$ for $(W,\sqrt{\ell(\ell+1)}V)$.
Both absolute overlaps with the target must exceed 0.99. Every competing
overlap within the tested set must be below 0.2. This correspondence
depends on LD gauge and the chosen comparison space. It gives neither
a GR nodal theorem nor a completeness guarantee for other poles.

| Closure | Cowling order | Cowling Hz | GR Hz | Minimum overlap | GR Im ω (rad/s) |
|---|---|---:|---:|---:|---:|
| Equilibrated | f | 2403.34517 | 1948.13444 | 0.99553 | −5.63798 |
| Equilibrated | p1 | 6737.12432 | 6217.25627 | 0.99402 | −0.249945 |
| Equilibrated | p2 | 9642.68743 | 9230.54381 | 0.99367 | −0.000116067 |
| Frozen | g2 | 36.62128 | 36.81890 | 0.99895 | unresolved |
| Frozen | g1 | 104.16541 | 104.91545 | 0.99959 | unresolved |
| Frozen | f | 2403.42964 | 1948.14423 | 0.99554 | −5.63812 |
| Frozen | p1 | 6755.56814 | 6232.33959 | 0.99411 | −0.249787 |
| Frozen | p2 | 9675.35439 | 9265.25173 | 0.99364 | −0.000183486 |

The sensitivity is the sampled range plus the maximum Cowling shooting
shift or, for GR, the sum of moment drifts, projected corrections and
roundoff indicators. Each cyclic frequency must meet the larger of
0.001 Hz and $10^{-5}$ times its value. The largest measured GR
sensitivity is 0.000685 Hz. The tabulated digits allow replay comparisons.
They do not establish equivalent physical accuracy. A negative imaginary
part is reported only when the corresponding sensitivity in rad/s is
positive and at most 0.1% of its magnitude. The g-mode poles fail that
test, so their reported rates and amplitude lifetimes are null. The
levels preserve the original complex trials. These checks cannot bound
correlated errors, missing microphysics or the uncertainty of the crust.

## Reproduction

See the [measured controls, overlaps and sensitivities](../../artifacts/production/continuation_20261226/same_star.json).
Use the production reference dependencies and a non-synced temporary
directory with a working Fortran toolchain.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$PWD/python_frontend:$PWD"
out=$(mktemp -d)
python3 validation/reference/check_same_star.py "$out/same_star.json"
python3 -m pytest -q -p no:cacheprovider --basetemp="$out/tests" \
    python_frontend/tests/production/test_same_star.py
```
