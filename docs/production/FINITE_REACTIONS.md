# Local complex frequencies with one relaxing composition

The [cold SFHo npe approximation](FROZEN_EOS.md) and the [signed mode
calculation](SIGNED_ORDERS_20261226.md) supply initial conditions for a
dissipative continuation. The [reaction model](BETA_RATES.md) specifies
the local rate. The [pressure calculation](FINITE_PRESSURE.md) tests the
Cowling discretization. The [radiating calculation](#radiating-star)
uses the same cold material with dynamical metric perturbations.

## Local law and time convention

Consider a static star with lapse $e^\Phi$, radial metric $e^{2\Lambda}$
and a single comoving charge-neutral fraction. Write $\Delta$ for a
Lagrangian perturbation and use $\exp(-i\omega t)$ with $\omega=2\pi f$,
where $t$ is time at infinity in seconds. The proper decay rate $\nu$
has units s$^{-1}$. No factor of $2\pi$ belongs in $\nu$.
For the quadratic energy in the cold model, take

$$
\partial_\tau \Delta Y=-\nu(\Delta Y-Y_\beta'\Delta\ln n),
\qquad Y_\beta'=dY_\beta/d\ln n .
$$

Eliminating $\Delta Y$ gives a frequency-dependent derivative
$\chi=\Delta P/\Delta\epsilon$ with both densities in the same units.
Let $\chi_e$ and $\chi_f$ denote equilibrium and frozen $c_s^2/c^2$.
Putting $s=-i\omega e^{-\Phi}$ gives

$$
\chi=\chi_e+(\chi_f-\chi_e)\frac{s}{s+\nu},\qquad
a=\frac1\chi=\frac1{\chi_f}+D_f\frac{B}{B-i\omega},
\qquad D_f=\chi_e^{-1}-\chi_f^{-1},\quad
B=\nu e^\Phi\chi_e/\chi_f .
$$

Inverting the derivative introduces the factor $\chi_e/\chi_f$ in $B$.
At fixed nonzero frequency the zero-rate limit is frozen and the
arbitrarily fast limit is equilibrated. They coincide wherever $D_f=0$.
For $\Re\omega>0$, $\Im a=D_f B\Re\omega/|B-i\omega|^2\ge0$.
The elimination is singular on parts of the imaginary axis. No purely
decaying solutions are inferred here. For the physical motivation see
[Andersson and Pnigouras](https://arxiv.org/abs/1905.00010) and
[Counsell, Gittins and Andersson](https://arxiv.org/abs/2310.13586).
Their numerical results are not used as reference values for this EOS.

This closure holds entropy fixed in the linear pressure perturbation.
Chemical heating is quadratic about kinetic balance. The background is
static by assumption. Secular cooling, perturbed neutrino losses, muons,
pairing, diffusion, crustal shear and thermal buoyancy are omitted.
The temperature in the modified-Urca experiment affects the rate only.

## Cowling work integral

Use the original Cowling variables $w=W/r^{\ell+1}$ and $v=V/r^\ell$,
$r$ in km, $\lambda=(\omega/c)^2$, $L=\ell(\ell+1)$, $g=\Phi'$,
$U=r e^{\Lambda-2\Phi}$, $q=\lambda v$ and $X=q+gw/U$.
The equations become

$$
w'=-(\ell+1)w/r+a U X-L e^\Lambda q/(\lambda r),
\quad q'=-\lambda e^\Lambda w/r+(2g-\ell/r)q+
(\chi_e^{-1}-a)gX .
$$

Taking the imaginary part of $(w^*q)'$ combines the two terms in $a$
into $-\Im(a) U |X|^2$. Hydrostatic balance gives
$(\epsilon+P)'/(\epsilon+P)=-(1+\chi_e^{-1})g$. Thus the integrating
factor $F=(\epsilon+P)e^{-\Phi}r^{2\ell+1}$ cancels the trace term and

$$
(F\Im(w^*q))'=-F\left[\Im(a)U|X|^2+
\Im(\lambda)\frac{e^\Lambda}{r}(|w|^2+L|v|^2)\right].
$$

At the finite outer cutoff $X=0$. At $r_0=0.001$ km the central
approximation is $v=-w/\ell$. In particular the inner boundary term
does not vanish identically at a finite starting radius. Integration gives

$$
\Im\lambda =
-\frac{\int_{r_0}^R F\Im(a) U|X|^2\,dr}
{\int_{r_0}^R F e^\Lambda (|w|^2+L|v|^2)\,dr/r+
F(r_0)|w(r_0)|^2/\ell}.
$$

The quotient has units km$^{-2}$. Divide by $2(2\pi/c)^2\Re f$ to obtain
$\Im f$ in Hz. The work check integrates the joined displacement on the
radial nodes with trapezoid weights. It can catch a sign or normalization
error without another root solve. A shared error in the material law
could survive both this identity and a frequency comparison.

## Local continuation and evidence

The solver inserts the response and rate knots into the shooting grid.
The complex matching determinant uses two legs, the same RK4 stages as
the frozen problem and positive normalization on each leg. Each branch
starts at a signed, checked real root. The name remains its frozen
ancestor. Two rate steps with nominal matching radius $0.53R$ are repeated
with four steps, twice as many radial cells and $0.68R$. The steps are
uniform in the multiplier of the final rate. The solver rejects relative
frequency changes of 20 percent or more, kinetic overlaps at or below
0.97, competitors within 0.06, mismatches at or above $10^{-9}$, and
relative work defects at or above 0.001. It checks both discretizations
at every shared rate and requires final profile overlap above 0.999.

For each final root a circle of radius $0.002\Re f$ must have one
sampled turn on 12 and 24 points with phase increments below $\pi/2$.
These are local checks. Normalization preserves phase but is not
holomorphic. Aliasing, unobserved nearby branches and unsampled
collisions remain possible. Missing, crowded or incomplete paths withhold
the entire window and retain diagnostic trials. For example, at
$n_c=0.55$ fm$^{-3}$ with 8193 background samples, 513 response points,
a 32–120 Hz window and eight coarse increments, trials at constant
490 and 900 s$^{-1}$ were unresolved. They left the positive-frequency
domain and exceeded the step limit respectively. Neither trial establishes
a physical cutoff.

[Measured study](finite_reactions_20261226.json) at the same density,
$m=0$, $h(R)=3\times10^{-8}$. The first seven entries use a **trial**
constant local rate of 100 s$^{-1}$. The last two use the neutron-spectator
modified-Urca profile with $k_B T_\infty=0.5$ MeV. Entries are cyclic Hz.

| Rate | $\ell$ | Ancestor | $\Re f$ | $\Im f$ |
|---|---:|---|---:|---:|
| Constant | 2 | g2 | 36.139713 | −5.915713 |
| Constant | 2 | g1 | 103.998956 | −5.886301 |
| Constant | 2 | f | 2403.429632 | −0.000413668 |
| Constant | 2 | p1 | 6755.568047 | −0.03201953 |
| Constant | 2 | p2 | 9675.354136 | −0.03999928 |
| Constant | 3 | g2 | 50.651078 | −5.922307 |
| Constant | 3 | g1 | 143.249773 | −5.887873 |
| Modified Urca | 2 | g2 | 36.621261 | −0.000261240 |
| Modified Urca | 2 | g1 | 104.165446 | −0.0000683836 |

The paired background/response sizes were (8193,513), (16385,1025)
and (32769,2049). For each real part the sampled spread plus the
largest complex shooting change had to be within
$\max(0.001\ {\rm Hz},10^{-5}\Re f)$. For the imaginary part the target
was 0.002 relative, using its own changes. The independent pressure roots
used the same tolerances. All nine comparisons passed. The largest
complex discrepancy was $6.77\times10^{-5}$ Hz or less and the largest
relative work defect was below $1.52\times10^{-4}$. These are empirical
diagnostics. Printed digits facilitate regression testing.

## Radiating star

The [same-star control](SAME_STAR.md) compares frozen and equilibrated
closures with the outgoing gravitational-wave boundary condition. The
[reactive GR experiment](../../validation/reference/radiative_reactions.py)
keeps that exterior, the $4/3$ surface law and the $\ell=2$ g-mode disks.
It samples multipliers 0, 0.5 and 1 of the modified-Urca profile, with
separate integrations on all three control meshes. Each run uses its
matching density grid and rate table. Material samples for this experiment
are 513, 1025 and 1537, as in the GR control. The rate uses the finite
Cowling surface normalization for the temperature, and the frequency
uses the GR lapse in the GR equations. The TOV cutoff discrepancy is
included in the limitations of this common-model comparison.

At fixed $r,\omega$ the LD interior matrix is affine in $a$. Hence
$M=M_f+\frac{B}{B-i\omega}(M_e-M_f)$ is evaluated at each integration
stage. The central leading columns and $A_0$ are independent of $a$.
In the Frobenius recurrence $(2I-A_0)y_2=A_2 y_0$ the first material
difference is already of order $r^2$. Multiplying by the central weight
therefore gives the correct mixture of the order-two columns. The
outer composition gap is zero. There is no change to the vacuum match.
This is a single complex pole solve for each rate multiplier. We make
no assumption that two decay rates add.

Use two-stage, fourth-order Gauss–Legendre propagation in the
displacement chart, with rate and material knots on cell boundaries.
The implicit stage matrix $L=I-\mathrm{diag}(\Delta t M_i)(A\otimes I)$
must remain invertible. In dimensionless frequency $w=\omega R/c$, on
$|w-w_0|\le\rho<w_0$, bound the changes in $w^2$ and $1/w^2$ by
$\rho(2w_0+\rho)$ and this quantity divided by $[w_0(w_0-\rho)]^2$.
For $b=BR/c$ the change of the mixing factor is bounded by
$b\rho/[d(d-\rho)]$ with $d=|b-iw_0|$. Apply these entrywise to the
three Laurent coefficients of each point operator. A positive diagonal
scaling tests the infinity norm of $|L_0^{-1}|\,|\Delta L|_{\rm bound}$.
A value below one suffices in exact arithmetic. The largest computed
value was 0.02386 or less. An earlier pressure-chart trial exceeded one
on the coarsest grid. That trial could not exclude spurious stage poles.
The calculation uses floating point and sampled exterior checks. It
does not provide an interval-arithmetic certificate.

For each label the frozen frequency must agree with the RK4 calculation
within 0.001 Hz on every mesh. Each local disk must retain a single
sampled pole, and the zero-rate imaginary floor and the half-rate
linearity defect must each be below 0.001 of the final decay rate.
To the full-rate spread we add the sum of moment differences, projected
root corrections and roundoff indicators over all nine samples, in
consistent units. Targets are 0.001 Hz and 0.001 relative in the
angular imaginary part. The [retained record](radiative_reactions_20261226.json)
gives the following values.

| Ancestor | $\Re f$ (Hz) | $\Im\omega$ (s$^{-1}$) | Imaginary sensitivity (s$^{-1}$) | Amplitude time (s) |
|---|---:|---:|---:|---:|
| g2 | 36.818897 | −0.00170374 | 3.12e−7 | 586.95 |
| g1 | 104.915446 | −0.000441987 | 1.01e−7 | 2262.51 |

Amplitude time is $-1/\Im\omega$. The real-frequency shifts due to
reactions and the gravitational damping alone remain unresolved.
The table tests one approximate normal-fluid model, one star and two
local branches. A dense reaction sweep, transport calculation and
uncertainty study of the physical rates are outside this experiment.

## Reproduction

Use a checkout with the pinned inputs, the reference lock and the qualified
native builder. Use a fresh output directory outside synced storage.

~~~sh
export PYTHONPATH="$PWD/python_frontend:$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python3 -m compose_modes.cli sfho-reactive --density-fm3 .55 \
  --window-hz 32 120 --murca-kbt-infinity-mev .5 --output "$out/single.json"
for case_name in buoyancy acoustic octupole urca
do
  python3 validation/reference/check_reactive.py --case "$case_name" \
    --directory "$out/receipts" || exit 1
done
python3 validation/reference/check_reactive.py --directory "$out/receipts" \
  --output "$out/finite.json"
python3 validation/reference/check_same_star.py "$out/control.json"
python3 validation/reference/radiative_reactions.py "$out/radiating.json"
~~~

The CLI also accepts a constant via `--rate-s-inv` or an explicit JSON
array of `[h, proper_rate_s_inv]` rows via `--rate-table`. The latter must
span the star with strictly increasing enthalpy and nonnegative rates.
The stored response, rate and runtime identities are checked on replay.
Use the same checkout and native build as the committed control for the
GR comparison. Exit 1 with a receipt records a failed numerical check.
The CLI uses exit 2 for syntax and 3 for invalid input or environment.

## Verification snapshot

On the workstation the 12 Cowling receipts, the common-star control and
the radiating reaction study all used the same frontend source fingerprint.
Two fresh radiating runs produced identical JSON bytes. The first full-GR
regression returned 1 because a production test file was added during
execution. The rerun with unchanged sources returned 0 with all 458 tests
passing, using the actual G22 packets. The selected frontend suite passed
210 tests, plus eight tests of the implicit step and radiative record.
All three final test commands returned 0. The counts apply to these
selections and do not cover the entire monorepo or an installed wheel.

For the same test selection, set `G22_PACKET_ROOT` to the local G22 packet
directory, use the Python path above with `scripts` and
`python_frontend/tests/full_gr` appended, and run in Bash.

~~~sh
export PYTHONPATH="$PYTHONPATH:$PWD/scripts:$PWD/python_frontend/tests/full_gr"
export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1
python3 scripts/run_unified_regression.py --suite full-gr --output "$out/full-gr"
python3 -m pytest -q -p no:cacheprovider --tb=short --basetemp="$out/selected" \
  python_frontend/tests/production/test_{frozen_eos,signed_orders,stratified_survey,mode_survey,mode_cli,extended_multipoles,mode_identity,native_source_state,root_conditioning,beta_rates,reactive,finite_pressure,same_star}.py \
  python_frontend/tests/test_{direct_overtones,storage_cache}.py
python3 -m pytest -q -p no:cacheprovider --tb=short --basetemp="$out/radiative" \
  python_frontend/tests/production/test_radiative_reactions.py
~~~
