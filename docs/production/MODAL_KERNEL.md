# Which modes resolve a change in the radial reaction law?

Three complex frequencies can respond strongly to the position of a
reaction ramp and still miss a large deformation elsewhere in the same
star. We construct a pair of positive rate profiles using g1–g3. The
two profiles differ by as much as 30.45% of the reference rate at a
knot. Their g5 amplitude decay rates differ by 0.789% in Cowling.
An independent pressure integration reproduces this difference.

![Rate multipliers and the change of five damping rates](mode_kernel_20261228/pair.svg)

Panel A shows the two continuous multipliers evaluated at material
knots. The solver interpolates their spectral measures. Panel B shows
$|\ln(\Gamma_+/\Gamma_-)|$ on two material grids. The changes of
g1–g3 depend on the grid. There is no claim of numerical equality or
observational detectability.

## Physical question and fixed inputs

Use the [joined SFHo star](JOINED_RESPONSE.md) at $n_c=0.55$ fm$^{-3}$,
entropy $s=0.08\,k_B$ per baryon, $M=1.50605944\,M_\odot$,
$R=11.80267550$ km, polar $\ell=2$, $m=0$. The common background,
composition, thermodynamic Hessian, and inverse-compressibility
residues are fixed. A common positive multiplier of the two mobilities
at each density scales both proper pole rates by the same amount.
Neither the equilibrium nor the frozen composition problem changes.
This is an effective kinetic deformation, with no new microscopic
reaction matrix assumed. The unreactive outer region remains frozen.

For context, [Counsell et al.](https://arxiv.org/abs/2310.13586) and
[Zhao et al.](https://arxiv.org/abs/2504.12230) discuss suppression
and damping by chemical equilibration. The experiment here asks how
well a *finite* spectrum determines a spatially varying rate even
with the equilibrium model fixed. The equilibrium barotrope and
composition completion remain subject to the limitations of the
[derivative](JOIN_DERIVATIVES.md) and [threshold](MUON_ONSET.md) tests.

## Positive work and a signed frequency shift

Use $e^{-i\omega t}$, $\omega=2\pi f=\Omega-i\Gamma$ at infinity,
$\Omega>0$, $\Gamma>0$ in inverse seconds. Here $f$ is cyclic Hz and
$\Gamma^{-1}$ is the amplitude decay time. For
$ds^2=-e^{2\Phi}c^2dt^2+e^{2\Lambda}dr^2+r^2d\Omega_2^2$ set
$B_j=e^\Phi b_j$ for each proper rate $b_j$.
The [positive interpolation](CAUSAL_RESPONSE.md) gives four atoms at
an interior query, two at either parent knot. With the interpolation
weights absorbed into $D_j$, the inverse derivative is
$a=a_f+\sum_jD_jB_j/(B_j-i\omega)$. A zero rate is a conserved
direction. There is no extra factor $2\pi$ on the rates.

Adopt the variables of the [Cowling flux identity](FINITE_REACTIONS.md).
Let $\lambda=(\omega/c)^2$, $L=\ell(\ell+1)$, $g=\Phi'$,
$U=re^{\Lambda-2\Phi}$, $q=\lambda v$, $X=q+gw/U$,
$F=(\epsilon+P)e^{-\Phi}r^{2\ell+1}$ and $M=Fe^\Lambda/r$.
All radii use km and $c$ is in km/s. A constant normalization of $F$
cancels. Write $I_{12}$ for the unconjugated product

$$
I_{12}=\int_{r_0}^{R_s}M(w_1w_2+Lv_1v_2)\,dr
+\frac{F(r_0)}{\ell}w_1(r_0)w_2(r_0).
$$

The cutoffs are $r_0=0.001$ km and $h(R_s)=3\times10^{-8}$. The inner
condition is $v=-w/\ell$, the outer condition $X=0$. Using the positive
inertia $I=I_{\bar 1 1}$, the imaginary part of the flux gives

$$
\Gamma=\frac{c^2}{2I}
\int F U |X|^2 \sum_j\frac{D_j B_j}{(B_j-\Gamma)^2+\Omega^2}\,dr .
$$

This is a positive attribution of the damping. On the primary grid the
relative difference from $-\Im\omega$ is below $2.3\times10^{-9}$ for
g1–g3. The following fractions group each atom by the density of its
**parent knot**, including the upper edge. The mean uses the same
assignment. They are not sharp spatial boundaries.

| Mode | Mean density (fm⁻³) | 0.16–0.22 | 0.22–0.30 | 0.30–0.40 | Above 0.40 |
|---|---:|---:|---:|---:|---:|
| g1 | 0.26870 | 34.30% | 36.41% | 21.47% | 7.82% |
| g2 | 0.34607 | 6.56% | 24.85% | 39.70% | 28.89% |
| g3 | 0.41198 | 0.49% | 3.56% | 35.02% | 60.93% |

To predict a **change** in a mode, take two solutions of the same
background problem with different rate laws. Substitution of the first
order equations into $(F(w_1q_2-q_1w_2))'$ cancels the common trace.
The remaining terms are $-FUX_1X_2\Delta a$ and
$-M(w_1w_2+Lv_1v_2)\Delta\lambda$. Integrating and using both boundary
conditions yields $\Delta\lambda I_{12}=-\int FUX_1X_2\Delta a\,dr$.
There is no complex conjugation in this calculation.

Let $\Delta$ denote state 2 minus state 1 and $\langle\cdot\rangle_2$
the arithmetic mean of the two states. With
$P_j=(B_{1j}-i\omega_1)(B_{2j}-i\omega_2)$, subtract the fractions
in $a$ to get
$\Delta a=i\sum_j D_j(\langle B_j\rangle_2\Delta\omega-
\langle\omega\rangle_2\Delta B_j)/P_j$. Hence

$$
\Delta\omega=
\frac{i\langle\omega\rangle_2
  \int FUX_1X_2\sum_j D_j\Delta B_j/P_j\,dr}
 {2\langle\omega\rangle_2 I_{12}/c^2+
  i\int FUX_1X_2\sum_j D_j\langle B_j\rangle_2/P_j\,dr}.
$$

Independent complex normalizations cancel. The expression requires a
nonvanishing denominator and identical geometry, cutoffs and $D_j$.
At coincident states use $\delta B_j=B_j\delta\ln b_j$ and the
unperturbed displacement twice. This gives the derivative used below.
The finite formula uses the two perturbed eigenfunctions. Its signed
contributions sum to the full shift, even when there is cancellation.
To attribute $\Delta\ln\Gamma$, divide $-\Im\Delta\omega$ contributions
by the logarithmic mean of the two positive decay rates.

[Implementation](../../validation/reference/modal_kernel.py) uses
cellwise Simpson quadrature in the transformed RK coordinate, cubic
Hermite reconstruction of midpoint displacements and the same
hydrostatic weight as the endpoint check. Direct centered differences
with log-rate amplitude 0.002 and a sinusoidal radial direction agree
with the complex derivative to $5.43\times10^{-7}$ relative or better
on the three reference modes. This is an empirical discretization test.

## Intrinsic width, interpolation and radial mixing

For $T_j=B_j/(B_j-i\omega)$ use normalized weights proportional to
$FU|X|^2D_j\,dr$. This weights the pressure response before multiplying
by the loss factor. Since $|T|^2=\Re T+(\Gamma/\Omega)\Im T$,

$$
\mathrm{Var}(T)=\Re E[T]+(\Gamma/\Omega)\Im E[T]-|E[T]|^2 .
$$

The real-axis formula omits a positive term, $3.46\times10^{-6}$ for
g3. It can even give a negative answer for a single pole. Condition
first on the radius and parent knot, then on radius alone. The three
nonnegative terms are the mean within-parent variance, the variance
between interpolated parents at fixed radius, and the variance of the
shell means. The first includes multiple chemical poles, the second
measures mixing introduced by interpolation, the last includes changes
of lapse and frozen regions. All vanish for a single constant $T$.

| Mode | Within parent | Between parents | Between radii |
|---|---:|---:|---:|
| g1 | 7.543e−10 | 1.464e−13 | 1.133e−8 |
| g2 | 9.709e−8 | 1.784e−11 | 1.324e−6 |
| g3 | 7.782e−7 | 1.598e−10 | 9.125e−6 |

Radial variation accounts for 92.1–93.8% of this **variance**, not
of the dissipated power. For the previous matched one-rate model the
within-parent term is below $10^{-36}$ while both other terms survive.

## Holding an integrated moment fixed

For a uniform fractional pressure drive at high frequency use the
mode-independent normalization

$$
A=\int 4\pi r^2 e^\Lambda dr\,(\epsilon+P)e^{2\Phi}\sum_j D_j b_j .
$$

It has units of energy per time. It fixes a weighted first moment of
the proper inverse response. It is neither an event count nor the
heating rate of a given mode. The two lapse factors account for energy
and time redshift as in [Gusakov et al., Eqs. 74–75](https://arxiv.org/pdf/1211.2452).
They differ from the single factor in $B_j$. Only ratios enter.
The numerical measure is evaluated over the same finite stellar domain.

Keep the original material knots, including the 0.22 endpoint. Move
the upper edge of the quintic mobility ramp from 0.22 to 0.205
fm$^{-3}$ by multiplying both rates at active nodes by the ratio
of the two gates. This raises $A$ by 2.670603%. Divide all resulting
rates by 1.02670603 on the reference grid to restore $A$. The
[three-mode contrast](JOINED_RESPONSE.md) uses the original fixed
weights $(1,-0.342061589615,-0.657938410385)$ in g1, g2, g3 order.

| Perturbation | Cowling $N$ | GR $N$ |
|---|---:|---:|
| Uniform increase matching the extra moment | 0.00000254 | — |
| Earlier ramp, unnormalized on fixed knots | 0.08551712 | — |
| Earlier ramp, matched moment, 1,025 points | 0.08551472 | 0.07848611 |
| Earlier ramp, matched moment, 2,049 points | 0.08551486 | 0.07848620 |

The fine-grid GR calculation uses the corresponding Cowling
normalization on the same material profile. We did not refit the
moment in GR. The comparison isolates a shape effect in this family.
It does not uniquely locate a physical reaction threshold.

## A finite-data obstruction

Assume that the three selected complex mode frequencies depend
continuously on a small ball of admissible rate perturbations. This
holds locally for three separated simple roots of a regular analytic
matching problem if the coefficients depend continuously on the
rates and each root has its own contour free of singularities and
boundary zeros. The unnormalized determinant can then be used with
Rouché's theorem. A discontinuous relabeling or an unresolved crossing
would require a different argument.

Choose eight independent smooth or $C^1$ unit-height bumps $\phi_k$
with disjoint interiors where the rates are positive. Put
$b_j^\pm=(1\pm\sum_k u_k\phi_k)b_j$. The condition preserving $A$
is one linear constraint on $u$. Its kernel is seven-dimensional.
An orthonormal map $Q$ into this kernel sends $x\in S^6$ to $Qx$.
Use $u=\rho Qx/\|Qx\|_\infty$ with $0<\rho<1$ small enough that all
these profiles lie in the continuity domain. The map is odd, the
rates stay positive on the active region, and both profiles have the
same moment. The three complex frequencies give six real coordinates.
By the [Borsuk–Ulam theorem](https://doi.org/10.4064/fm-20-1-177-190)
([statement, Corollary 1.4](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2021/11/borsuk.pdf)),
some antipodal pair has exactly the same six coordinates.

The profiles of that pair differ by $2\rho$ in the sup norm of the
multiplier. Any deterministic reconstruction from these frequencies
and $A$ has worst-case error at least $\rho$ in that norm, by the
triangle inequality. This is conditional on the admitted family of
profiles and continuity. It does not specify the radius of such a
neighborhood, single out the undeformed star, or establish that a
parametric microscopic EOS has this freedom. It applies separately to
each continuous forward model. Taking $2m+2$ bumps gives the same
argument for $m$ complex frequencies and one linear moment constraint.

## Numerical construction and an independent test

Use eight equal intervals of $[0.16,0.55]$ fm$^{-3}$. In each interval
use $\sin^2(\pi t)$ on its local unit coordinate $t$, zero outside.
Compute seven rows from the first moment and the imaginary and real
frequency derivatives of g1–g3. Normalize each row in Euclidean norm.
The seven singular values range from 0.001460 to 2.30344.
Scale the right null vector to Euclidean length 0.25 and fix the sign
of its largest absolute component to be positive. The maximum absolute
coefficient is 0.152279. The two profiles have identical first-order
spectral shifts and exactly matched discrete $A$ at calibration, up
to roundoff. For a smooth map the even powers cancel in the antipodal
difference. We did not fit the nonlinear roots or g4 and g5.

The initial one-sided inverse iterations were unstable at the selected
amplitudes. The symmetric construction tests a different question about
two nearby profiles. It makes no assertion about an exact second
solution at the central spectrum. The numerical pair is only an
approximation to degeneracy. It is not asserted to be the exact pair
in the existence result.

| Unchanged coefficients | Maximum absolute complex g1–g3 split (Hz) | Maximum absolute log decay split | $(A_+-A_-)/A_0$ |
|---|---:|---:|---:|
| 1,025 material points, 4,096 cells | 1.027e−10 | 1.504e−9 | < 1e−16 in magnitude |
| 1,025 points, 8,192 cells and shifted match | 1.030e−10 | 1.508e−9 | −1.575e−12 |
| 2,049 points, 4,096 cells | 4.783e−8 | 7.030e−7 | −5.646e−7 |
| Second star, $n_c=0.50$ fm$^{-3}$ | 7.930e−6 | 1.600e−4 | 6.145e−4 |

Nominal cell counts exclude added knots. The quoted splits are **full**
differences. The tiny reference value is grid dependent. At fixed
coefficients the GR log decay difference reaches $3.19\times10^{-5}$
at 2,049 points. Transferring from Cowling to GR does not preserve the
null direction. The 18 new outgoing GR samples check the two profiles
and the normalized ramp in three existing disks at two material
resolutions. They inherit the [local scope](JOINED_GR.md).

We next identify signed frozen modes in 30–44 Hz and follow them to
finite rates without recalibration. At the reference resolution the
baseline g4 and g5 frequencies are respectively $39.9936664-0.0868399i$
and $33.0938376-0.0770060i$ Hz. The overlap with the corresponding
frozen modes exceeds 0.9998. The baseline gets a local winding check.
The perturbed roots are checked by matching, work, overlap and an
independent pressure equation.

| Decay ratio minus one | 1,025 points | Twice the integration cells | 2,049 points |
|---|---:|---:|---:|
| g4 | 0.020679% | 0.020679% | 0.020658% |
| g5 | 0.789433% | 0.789432% | 0.789551% |

The independent logarithmic-radius DOP853 calculation of both signs
at 1,025 points gives log ratios within $5.18\times10^{-11}$ (g4)
and $3.26\times10^{-10}$ (g5) of the displacement calculation. These
additional modes distinguish this particular pair. Five modes still
cannot determine an arbitrary function under the hypotheses above.
No measurement noise, mode excitation or population prior enters the
test. Full-GR g4 and g5, other material families, superfluidity,
rotation and nonuniform crust kinetics remain untested here.

## Reproduce and inspect

Use the source checkout with its qualified Fortran builder, pinned
SFHo inputs, lock and archived [reference seeds](joined_controls_20261227.json).
The analysis retains the existing solver and uses local corrections to
archived roots. The first command after setup creates the calibration.
Each subsequent program checks its parents and writes to a fresh path.

~~~sh
export PYTHONPATH="$PWD/python_frontend:$PWD:$PWD/scripts:$PWD/python_frontend/tests/full_gr"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python3 validation/reference/check_modal_kernel.py "$out/experiment.json"
python3 validation/reference/check_kernel_gr.py "$out/experiment.json" "$out/gr.json"
python3 validation/reference/check_kernel_holdout.py "$out/experiment.json" "$out/holdout.json"
python3 validation/reference/check_kernel_pressure.py "$out/experiment.json" "$out/holdout.json" "$out/pressure.json"
python3 validation/reference/audit_modal_kernel.py "$out" "$out/audit.json"
python3 docs/production/plot_mode_pair.py "$out/audit.json" "$out/pair.svg"
python3 -m pytest -q -p no:cacheprovider python_frontend/tests/production/test_modal_kernel.py
~~~

To verify the committed records without new root solves, pass
`docs/production/mode_kernel_20261228` as the audit input and a fresh
output filename. The audit rebuilds the material quadrature. It checks
source and parent identities, the null vector, the transferred rates,
the two-sided differences and the pressure comparison. Exact runtime
checks intentionally restrict replay of the stored parents to their
recorded environment. Generate fresh records for a new runtime.
The `native` field under the individual Cowling cases lists TOV
settings. The audit separately records the native library at replay.

[Work and pair](mode_kernel_20261228/experiment.json) ·
[Outgoing GR](mode_kernel_20261228/gr.json) ·
[Additional modes](mode_kernel_20261228/holdout.json) ·
[Pressure](mode_kernel_20261228/pressure.json) ·
[Audit](mode_kernel_20261228/audit.json)
