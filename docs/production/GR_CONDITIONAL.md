# What does a fifth radiating g mode add?

Two positive profiles on the same joined SFHo star have **g1–g4 real
frequencies and amplitude decay rates within one part per million** of
one another on two material grids. Their g5 decay rates differ by
**2.047%** on the finer grid. This is a constructed counterexample to
unique recovery at a specified numerical tolerance. It sets no threshold
for observation. The answer changes considerably if the four lower
complex frequencies are required to agree exactly to first order.

![Linearized upper envelope of the g5 contrast for three radial bases](gr_conditional_20261228/tolerance.svg)

Each point solves a separate linear program. The horizontal coordinate
bounds the absolute pair difference in each lower log frequency. The
vertical coordinate is the largest first-order g5 log decay difference
in the stated family. The budget and the four lower decay derivatives
are constrained exactly. Only selected cases below have nonlinear
solutions. The lower left of the plot extrapolates the discrete
derivatives to idealized tolerances, below the demonstrated accuracy of
individual frequencies.

## Scope and convention

We keep the [joined material](JOINED_RESPONSE.md) and
[earlier rate experiment](MODAL_KERNEL.md) fixed. The nonrotating star
has central baryon density 0.55 fm$^{-3}$, entropy $0.08\,k_B$ per baryon,
mass $1.50605944\,M_\odot$ and radius 11.80267550 km. We use polar
$\ell=2$, $m=0$, time dependence $\exp(-i\omega t)$ and
$\omega=2\pi f_R-i\Gamma$ at infinity. Here $f_R$ is in Hz and
$\Gamma>0$ is an amplitude decay rate in s$^{-1}$. In particular,
$\Delta\ln\Gamma=\ln(\Gamma_+/\Gamma_-)$, and the fractional change
relative to the minus model is $\exp(\Delta\ln\Gamma)-1$.

The centre is regular, the surface expansion enforces vanishing
Lagrangian pressure at the physical surface through a first-order
correction at the cutoff, and the exterior is outgoing.
The metric and fluid perturbations are both evolved. The fixed
thermodynamics and two-current kinetic closure are the same for every
trial. Both proper mobilities receive a common factor at each material
knot, leaving the local inverse-compressibility weights fixed and scaling
both proper relaxation rates. Four atoms contribute between two knots.
Inactive material stays inactive. These are effective kinetic variations.
We have no microscopic error distribution for them.

[Counsell, Gittins and Andersson](https://arxiv.org/abs/2310.13586)
and [Zhao et al.](https://arxiv.org/abs/2504.12230) study the effect of
chemical relaxation on composition modes. Here we ask an inverse
question at fixed material and thermal structure. How different can a
fifth mode be when the lower modes are constrained?

## Identifying and transporting the old pair

The two signed Cowling modes in 30–44 Hz have orders −5 and −4.
The frozen GR displacement has kinetic overlap above 0.996 with its
assigned Cowling profile and below 0.061 with the alternative. We compare
the frozen integration with the zero-rate two-stage solver. For each
sign and the baseline we then sample half and full rates in the same
local disks, centred at 40.7 and 33.4 Hz with radius 0.7 Hz. We check the
stage bound, local count, residue rank, outgoing mismatch, singular
residual, movement and damping curvature. The finite-rate label uses
this local continuation. A finite set of samples cannot exclude every
intervening crossing.

The original eight-shell pair is reused byte for byte on the two
common grids. The final grid gives the following values.

| Mode | Baseline GR $f_R$ (Hz) | Baseline GR $\Gamma$ (s$^{-1}$) | Cowling $\Delta\ln\Gamma$ | GR $\Delta\ln\Gamma$ |
| --- | ---: | ---: | ---: | ---: |
| g4 | 40.672332 | 0.5441543 | 0.00020656 | 0.00063799 |
| g5 | 33.417282 | 0.4876740 | 0.00786450 | 0.00978585 |

For each split we sum the absolute 1025-to-2049 change and the
1025-point change under the alternate integration and outgoing ray
settings. These sums are $6.45\times10^{-8}$ and $1.35\times10^{-6}$
(rounded up). They quantify sensitivity to the sampled controls only.
The smaller response of g4 alone does not establish an extra independent
measurement from g5.

## Discrete derivative in outgoing GR

Let $F(k)$ be the five by five matching matrix in the displacement
chart, $k=\omega GM/c^3$. For left and right null vectors $l,r$ at a
simple pole, differentiating $Fr=0$ and contracting gives

$$
\delta \omega=-\frac{c^3}{GM}
\frac{l^\dagger(\delta F)r}{l^\dagger F_k r}.
$$

We undo the column scaling of the right singular vector and hold the
exterior chart fixed. The denominator uses centred differences at
$h=10^{-5}|k|$ and $h/2$ with Richardson cancellation. A second
direction $ih$ checks local analyticity. Only the numerator uses the
discrete adjoint. Varying the rates at fixed $k$ leaves the exterior
matching row unchanged. The inner and outer columns enter with
opposite signs.

For cell stage matrices $m_i$ including the step, put
$M_s=\mathrm{diag}(m_1,m_2)$, $A_s=A_{\rm GL}\otimes I_4$,
$E=(I_4,I_4)^\mathsf{T}$ and $B=I-M_s A_s$. The stage derivatives and
transfer obey

$$
K=B^{-1}M_s E,\quad T=I+\tfrac12 E^\mathsf{T}K,\qquad
\delta K=B^{-1}(\delta M_s)(E+A_sK).
$$

Propagate the right state forward and the left covector backward.
The transpose solve uses no additional conjugation after forming
$l^\dagger$. For $q=b/(b-iw)$ the response to a common log rate at a
parent knot is $q(1-q)$ times that atom's normalized residue. In the
stages $w=\omega R/c$ and $b$ includes the lapse and $R/c$.
The centre uses $\omega$ and the redshifted rate in inverse seconds,
and multiplies the difference of equilibrated and frozen bases.
Accumulating at the two parent knots gives every material derivative
in one forward and backward pass per mode, linear in the number of
cells for fixed matrix size.

A noncommuting complex transfer test differentiates each stage
separately. A separate positive and alternating profile perturbs all
active shells and the centre. Relative discrepancies of the ten
centred finite responses against the projected derivatives are at most
$1.07\times10^{-6}$. This probes a direction independent of the fit.

## A conditional inverse problem

On $N$ equal intervals of baryon density in $[0.16,0.55]$ fm$^{-3}$,
let $\phi_i$ be $\sin^2(\pi x)$ for local coordinate $0<x<1$, zero
elsewhere. The continuous maximum of $|\phi u|$ is $\|u\|_\infty$.
Use multipliers $1\pm\epsilon\phi u$ with $\epsilon=0.05$ and
$\|u\|_\infty\le1$. The linearized log-rate difference is
$2\epsilon\phi u$. Positivity holds at finite amplitude.

Write $p$ for the shell projection of the normalized background
first-moment quadrature in the earlier study, proportional to
$\int dV\,(\varepsilon+P)e^{2\Phi}\sum_j D_j b_j$ with proper rates.
It is linear in the multipliers. The two finite budgets agree on the
design grid when $pu=0$. Let $R_j,D'_j$ be the shell derivatives of
$\ln f_{R,j}$ and $\ln\Gamma_j$, respectively. Stack $p,D'_{1:4},R_{1:4}$
as rows of $A$, and set $t=D'_5$. With row scaling applied consistently,

$$
\max_{Au=0,\ \|u\|_\infty\le1}tu
=\min_y\|t-y^\mathsf{T} A\|_1 .
$$

Indeed the right side bounds the objective for every feasible $u$ by
Hölder's inequality. The feasible set contains zero and is compact, so
finite-dimensional linear programming duality gives equality. Both
witnesses are stored. We compare the normalized matrix $[A;t]$ with
other grids using the original row scales on every grid. The separation
check compares its smallest singular value against the sum of the
spectral norms of the material and ray changes. This is an empirical
stress test. For eight columns a positive smallest reported value tests
full column rank, since there are more rows than columns.

| Shells | Linear optimum $2\epsilon tu$ | Smallest singular value | Material change | Ray change | Separation |
| ---: | ---: | ---: | ---: | ---: | --- |
| 8 | 0 | 1.341e-3 | 7.604e-5 | 3.01e-8 | Full column rank |
| 12 | 2.93225e-5 | 7.060e-5 | 1.244e-4 | 3.01e-8 | Inconclusive |
| 16 | 7.83631e-5 | 2.343e-4 | 1.398e-4 | 3.01e-8 | Separated |

With eight columns, the budget and g1–g3 leave a direction to which
g5 responds. Including g4 saturates this basis. In the 12-column test
the first-order signal is nonzero but the separation check fails.
We retained it and tested 16 columns as a follow-up. Each new set of
shells changes the function space. This comparison does not establish
convergence in basis size.

### Nonlinear replay without refitting

We chose each direction on the 1025-point collocation model and used
it unchanged in the original outgoing solver. Mesh counts precede
insertion of material anchors. Each split below is signed. The last
column is the largest absolute lower log decay split on the 2049 grid.

| Shells | 1025 collocation | 1025 ray | 2049 collocation | Lower leakage |
| ---: | ---: | ---: | ---: | ---: |
| 12 | 2.93249e-5 | 2.93246e-5 | 2.98958e-5 | 2.89e-7 |
| 16 | 7.83550e-5 | 7.83552e-5 | 7.99664e-5 | 2.92e-7 |

At half amplitude the 12-shell calibration gives $1.46616\times10^{-5}$.
For 16 shells on the finer grid the largest lower absolute frequency
difference is $2.79\times10^{-9}$ Hz or less. The relative first-moment
difference is $-4.50\times10^{-7}$, so an exact design constraint does
not imply exact transfer. The refitted maxima in the audit are linear
diagnostics only. No refit enters these nonlinear pairs.

Across 36 repeated extractions with 32 contour nodes in place of 16,
the largest changes are $1.09\times10^{-11}$ Hz and
$1.39\times10^{-10}$ in log decay. These repeats cover both pairs
and all five modes on the fine material grid, both ray g5 pairs,
both design g5 pairs and the other four 16-shell design modes.
The repeat measures quadrature sensitivity with the same differential
equations. The material changes dominate the g5 contrast. Tiny
lower-mode differences below these diagnostics should be treated as
unresolved.

## Precision of the four lower frequencies

The frequency rows can be very small. For 16 shells the g1 row norm
is $2.52\times10^{-9}$ before normalization. To expose this dependence,
partition $A$ into equality rows $A_0$ for the budget and lower decays,
and four frequency rows $B$. Replace $Bu=0$ by
$|Bu|\le d$ where $d_i=\tau/(2\epsilon\|R_i\|_2)$ after row scaling.
The optimum of $tu$ now has dual objective

$$
\min_{y,z}\ \|t-y^\mathsf{T}A_0-z^\mathsf{T}B\|_1+d^\mathsf{T}|z|.
$$

The two signed inequality multipliers combine into $z$.
All 30 sampled primal and dual values agree to within $10^{-9}$
after multiplication by $2\epsilon$. At $\tau=10^{-6}$ the
16-shell optimum reaches the decay-only value 0.02025779.
We re-solved this extremizing direction at finite amplitude using
the baseline material and a second grid.

| Material points | Max lower $\lvert\Delta\ln f_R\rvert$ | Max lower $\lvert\Delta\ln\Gamma\rvert$ | $\Delta\ln\Gamma_5$ | $\Gamma_{5,+}/\Gamma_{5,-}-1$ |
| ---: | ---: | ---: | ---: | ---: |
| 1025 | 9.8051e-7 | 3.9630e-9 | 0.02025848 | 2.04651% |
| 2049 | 9.8067e-7 | 7.2992e-7 | 0.02026125 | 2.04679% |

The first-moment difference relative to the undeformed star is
below $10^{-16}$ in calibration and $-6.90\times10^{-7}$ on transfer.
The one-part-per-million condition is a numerical example, without
an instrument model. The finite replay supplies a feasible example.
The optimality statement applies to the tangent problem only. The
relaxed endpoint has two material grids but has no separate ray or
32-node repeat. Other stars, microphysical families, transport,
rotation, superfluid effects, spectral completeness and the radiative
damping of the frozen branches remain open.

## Reproduction

Use the pinned Python and native inputs of the [parent experiment](MODAL_KERNEL.md).
Keep the native and run caches outside the synced tree. The signed
replay takes the archived Cowling and GR records as inputs. Each command
writes a new record with its parents identified by hash. Run in order.

~~~sh
set -e
export PYTHONPATH="$PWD/python_frontend:$PWD:$PWD/scripts:$PWD/python_frontend/tests/full_gr"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python3 validation/reference/check_high_gr.py "$out/high.json"
python3 validation/reference/check_gr_tangent.py "$out/high.json" "$out/tangent.json"
python3 validation/reference/check_gr_conditional.py "$out"
python3 validation/reference/check_gr_refinement.py "$out"
python3 validation/reference/check_gr_moments.py "$out"
python3 validation/reference/audit_gr_conditional.py "$out" "$out/audit.json"
python3 validation/reference/check_gr_tolerance.py "$out" "$out/endpoint.json"
python3 docs/production/plot_gr_tolerance.py "$out/endpoint.json" "$out/tolerance.svg"
python3 -m pytest -q -p no:cacheprovider python_frontend/tests/production/test_gr_conditional.py
~~~

For a faster check, use the archived directory below as the first
audit argument and a fresh path for its output. The audit rebuilds
the tables and checks the original and conditional pairs. The tests
also check the relaxed dual witnesses and recompute the endpoint
profile hashes and ratios. The archived evidence is split into
[signed GR poles](gr_conditional_20261228/high.json),
[tangents](gr_conditional_20261228/tangent.json),
[designs and 12-shell replay](gr_conditional_20261228/pairs.json),
[16-shell replay and coarse control](gr_conditional_20261228/refinement.json),
[contour repeats](gr_conditional_20261228/moments.json),
[audit](gr_conditional_20261228/audit.json) and
[tolerance curve and finite endpoint](gr_conditional_20261228/endpoint.json).
