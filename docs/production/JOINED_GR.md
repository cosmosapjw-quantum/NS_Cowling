# Local full-GR check of the joined composition law

The [calculation](../../validation/reference/check_joined_gr.py) follows
three candidate $\ell=2$, $m=0$ polar modes at $n_c=0.55$ fm$^{-3}$
and $s/k_B=0.08$ per baryon on the [joined SFHo model](JOIN_DERIVATIVES.md).
It retains the prescribed equilibrium barotrope and the quadratic
off-equilibrium extension. The composition partition runs from 0.10 to
0.115 fm$^{-3}$. Both modified-Urca mobilities switch on between 0.16
and 0.22 fm$^{-3}$. The outer composition can contribute frozen buoyancy
where both mobilities vanish. Vanishing mobility in this region is a
model assumption. See the [threshold check](MUON_ONSET.md) for the
limits of the degenerate rate.

## Local complex frequency problem

Use the displacement chart, centre and surface regularity, and outgoing
vacuum solution of the [radiating comparison](MUON_GR.md). The material
is common to the Cowling and relativistic calculations. The GR equations
include the dynamical metric. For the [positive spectral interpolation](CAUSAL_RESPONSE.md),
at a fraction $t$ of a material enthalpy interval retain the four atoms
of the left and right endpoints. Their weights are respectively
$(1-t)D_{Lj}$ and $t D_{Rj}$ for $j=1,2$. Their proper inverse-response
rates are $b_{Lj}$ and $b_{Rj}$. Write $a_i$ for those weights, $D=\sum_i a_i$,
$\lambda$ for the mobility multiplier and $B_i=\lambda b_i e^\Phi$.
With time dependence $\exp(-i\omega t_{\rm coord})$, the multiplier of
the difference of equilibrium and frozen GR matrices is

$$
v(\omega)=\sum_i\frac{a_i}{D}\frac{B_i}{B_i-i\omega}.
$$

This is the ratio of the local change in inverse derivative to the
total frozen-to-equilibrium gap. The V-chart interior equations are
affine in this derivative. At $D=0$ the matrices coincide and the
implementation uses zero. Each implicit stage and the second-order
centre coefficients use this response. Exchanging the labels of the
two poles at either knot leaves the multiplier invariant. The material
poles are on the imaginary axis. The bounds on the implicit linear
solves use the sum of the absolute variations of all four weighted
terms over the disk.

The pilot used a secant search starting near 52, 70 and 170 Hz.
The retained complex-frequency disks have real centres 53.2, 70.93 and
171.59 Hz, each of radius 1 Hz. Each sample requires one numerical
winding, consistent contour moments, a relative singular value below
$10^{-7}$ and an outgoing mismatch below $2\times10^{-6}$. At each
resolution sample $\lambda=0,1/2,1$. The zero-rate imaginary floor and
the half-rate linearity defect must each be below 0.001 of the final
decay rate. These three local samples do not determine an
entire analytic root curve.

## Discretization and interpretation

The 513, 1,025 and 2,049 nominal material grids include additional fixed
anchors. All use the same 129-row equilibrium. The fine integration
uses 2,048 nominal cells per side, subdivisions at material and
equilibrium knots, and exterior collocation. At 1,025 material points
repeat with 1,280 nominal cells, a different matching radius and a
complex exterior ray. Also compare the frozen limit to independent RK4
propagation with kinetic overlaps against the signed Cowling orders.
The latter overlaps use one displacement gauge. They support a local
identification without an invariance claim.

For the real part, require a smaller final material step than the
preceding one. Add the last material change, the integration-control
difference and the sum of the moment, projected-correction and roundoff
indicators over all samples of that branch. The limits are 0.001 Hz
in the real frequency and 0.001 relative in $\operatorname{Im}\omega$,
with the pole-finding indicators converted from cyclic Hz to angular
inverse seconds in the latter test. These empirical sensitivities
exclude uncertainty from the chosen equilibrium and composition model.

[Stored comparison](joined_gr_20261227.json) for the 2,049-point response
at full rate, with $f=\omega/(2\pi)$ at infinity and
$\tau_{\rm amp}=-1/\operatorname{Im}\omega$.

| Order | $\Re f$ (Hz) | $\Im\omega$ (rad/s) | $\tau_{\rm amp}$ (s) | Real indicator (Hz) | Imaginary indicator (rad/s) |
|---|---:|---:|---:|---:|---:|
| g3 | 53.19846034 | −0.44694498 | 2.23741 | 0.0000863 | $6.16\times10^{-7}$ |
| g2 | 70.92370167 | −0.17377697 | 5.75450 | 0.0003435 | $3.01\times10^{-6}$ |
| g1 | 171.58864978 | −0.01488199 | 67.19531 | 0.0002290 | $1.29\times10^{-7}$ |

The 513 to 1,025 step in g2 reached 0.0013533 Hz, exceeding the
0.001 Hz target. The 1,025 to 2,049 change was 0.0003434 Hz or less.
The largest implicit-stage bound across 36 checks was 0.02823 or less.
Relative singular values and outgoing mismatches were below
$2.12\times10^{-13}$ and $2.51\times10^{-14}$. All three frozen
kinetic overlaps exceeded 0.9954. The largest competing overlap was
below 0.09132. The signed imaginary parts at zero rate have magnitudes
below $3.83\times10^{-11}$ rad/s and include both signs, so the
frozen radiative damping remains unresolved. These finite-disk checks
give no global spectral count or microscopic validation of the material
partition.

## Replay

From the source checkout with the native toolchain and pinned inputs,
use a new output file in an admitted workspace.

~~~sh
export PYTHONPATH="$PWD/python_frontend:$PWD:$PWD/scripts:$PWD/python_frontend/tests/full_gr"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python3 validation/reference/check_joined_gr.py "$out/gr.json"
~~~

For a permutation test, interchange the two weights and the corresponding
two pole rates in every odd row of the 2,049-point profile. At 1,024
uniformly spaced enthalpies from the first to the last row, use test
lapses linearly spaced from 0.6 to 0.8, $\lambda=1$ and
$\omega=(100-0.4i)$ rad/s. The maximum absolute change in $v$ was
$2.09\times10^{-17}$ or less. Negative controls changed the finest
full-rate g1 record one field at a time. Replacing the implicit bound by
1, count by 0, relative singular value by 1, outgoing mismatch by 0.1,
or imaginary angular frequency by $+0.1$ rad/s each caused the branch
assessment to reject the record.
