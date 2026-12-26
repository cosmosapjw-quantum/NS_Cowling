# Two-channel SFHo pressure and radiating-mode checks

Consider the [fixed-entropy star](MUON_STAR.md) at $n_c=0.55$ fm$^{-3}$,
$s/k_B=0.08$ per baryon. Its native TOV mass is $1.50605944\,M_\odot$,
with radius 11.80267550 km at $h=3\times10^{-8}$. All roots below are
local polar $\ell=2$ comparisons. The two
[modified-Urca currents](MUON_RATES.md) are evaluated at the local
temperature on this isentrope. Comparing these numbers directly with
those of the older cold npe star changes the equilibrium, stratification,
temperature and kinetic law together. It cannot isolate a muon effect.

## One constitutive table, two perturbation problems

Define $s_\omega=-i\omega e^{-\Phi}$ and take $e^{-i\omega t}$.
Interpolate each column of the rows $(h,D_1,D_2,b_1,b_2)$ linearly
in enthalpy. Here $b_i$ are the two proper pole rates of the **inverse**
compressibility, in s$^{-1}$. The $D_i$ are dimensionless residues.
In terms of the equilibrium sound-speed derivative $\chi_e=dP/d\epsilon$,
the local inverse derivative is

$$
a=\frac{1}{\chi_e}-\sum_i D_i\frac{s_\omega}{s_\omega+b_i}
 =\frac{1}{\chi_f}+\sum_iD_i\frac{b_i}{s_\omega+b_i},
\qquad \frac{1}{\chi_f}=\frac{1}{\chi_e}-\sum_i D_i .
$$

The first form is used in the independent
[pressure integration](../../validation/reference/matrix_pressure.py).
Its independent variable is $\ln r$ and its displacement and Eulerian
pressure equations follow the [pressure formulation](FINITE_PRESSURE.md).
It uses DOP853 with restarts at material knots, adjacent thermodynamic
cells and rate knots. Equilibrium derivatives are sampled on a cubic
spacing of $\ln h$ and evaluated through the original isentropic energy
spline. A complex secant corrects the seed. This checks the differential
equations, discretization and pole search with a shared constitutive
table. A faulty common table could escape this test.

For example, using only the original equilibrium rows plus the taper
and centre points (`response_points=None`), native samples 8193, and
the 129-row core, we obtained the following cyclic frequencies in Hz
from real seeds. This sparse-grid diagnostic is separate from the refined
responses below.

| Ancestor | Seed | Pressure solution at 32,769 samples | Absolute change at 65,537 samples (Hz) |
|---|---:|---:|---:|
| g1 | 61.61319 | $61.6129340891-0.0722879615i$ | $8.1\times10^{-8}$ |
| g2 | 38.76427 | $38.7632959079-0.1542581127i$ | $3.4\times10^{-8}$ |
| g3 | 27.8615 | $27.8598160821-0.1829536512i$ | $6.5\times10^{-9}$ |

The matching radius changed from $0.44R$ to $0.60R$ at fixed relative
tolerance $2\times10^{-11}$. Small pressure mesh changes give no bound
on sensitivity to the number of thermodynamic or kinetic knots.

## Dynamical metric and exterior radiation

The relativistic [Gauss–Legendre propagation](FINITE_REACTIONS.md#radiating-star)
uses the second form. At a given stage put $D=D_1+D_2$.
For $D>0$ the mixing coefficient multiplying the difference of the
equilibrium and frozen interior matrices is

$$
v(\omega)=\sum_i\frac{D_i}{D}\,\frac{B_i}{B_i-i\omega},
\qquad B_i=b_i e^\Phi .
$$

The factor $\chi_e/\chi_f$ that converts a scalar chemical rate into
an inverse-response rate has already been included in the pole reduction.
If $D=0$ both matrices coincide and the correction vanishes. The same
weight is applied to the difference of the order-two Frobenius columns
at the centre. The regular leading columns agree. No kinetic variable
reaches the vacuum matching surface because the composition response
vanishes in the inherited outer layers. The thermal energy correction
there scales as $n^{2/3}$ and the leading cold energy above the vacuum
value as $n^{1/3}$. The index-three surface law therefore remains valid.

For a disk $|\omega-\omega_0|\le \rho<\omega_0$ with real positive
$\omega_0$, the triangle inequality gives

$$
|\delta v|\le\sum_i\frac{D_i}{D}
 \frac{B_i\rho}{d_i(d_i-\rho)},\qquad
 d_i=|B_i-i\omega_0|.
$$

Use the same units for the centre, radius and rates. The interior
implementation scales each by $R/c$. This bound enters the scaled
implicit stage invertibility check, whose largest computed indicator
was below 0.00443. It is a floating-point estimate.

## Numerical scope

The [stored comparison](muon_gr_20261226.json) uses a fixed 129-row
equilibrium, a 257-point response and three nested sets of integration
controls from the [common-star comparison](SAME_STAR.md), always using
the displacement chart. A fourth calculation retains the finest controls
and replaces the 257-point response by 513 points. All four use the
same equilibrium inputs, and each samples mobility multipliers 0, 0.5, 1.
A frozen RK4 comparison at 257 points checks both GR frequencies and
kinetic overlaps of GR displacements with signed Cowling modes.
The two overlaps are above 0.9985. Overlaps in this gauge are indicators
of correspondence only.

An initial disk near 62 Hz put a pole too close to the rim and failed
the sampled phase test. The retained searches use disks centred at
39.9 and 64.65 Hz, both with radius 1 Hz. For each sample, require
one numerical pole, successful implicit-stage diagnostics, relative
singular value below $10^{-7}$ and outgoing mismatch below
$2\times10^{-6}$. Check the zero-rate imaginary floor and the
half-rate linearity defect independently at 0.001 of the full decay rate.
Add moment differences, projected corrections and roundoff indicators
from all samples to the four full-rate spreads. The targets are 0.001 Hz
and 0.001 relative in the angular imaginary part.

| Ancestor | Frozen $\Re f$ (Hz) | Full-rate $\Re f$ (Hz) | Full-rate $\Im\omega$ (s$^{-1}$) | Amplitude time (s) |
|---|---:|---:|---:|---:|
| g2 | 39.897686 | 39.896758 | −0.963594 | 1.03778 |
| g1 | 64.651031 | 64.650773 | −0.479581 | 2.08515 |

Both entries use the 513-point response. Real-frequency sensitivity
indicators are $5.56\times10^{-5}$ and $9.82\times10^{-5}$ Hz, respectively.
The angular imaginary indicators are $1.28\times10^{-5}$ and
$8.42\times10^{-6}$ s$^{-1}$. These measure variations at a fixed
equilibrium resolution. The frozen radiative damping alone remains
unresolved. The experiment gives no bound for EOS, temperature,
interaction, pairing or transport uncertainty. It cannot certify spectral
completeness or exact additivity of independently calculated damping rates.

## Replay

Use the pinned inputs and native builder at the project root with an
empty output path outside synced storage.

~~~sh
export PYTHONPATH="$PWD/python_frontend:$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python3 validation/reference/check_muon_gr.py "$out/radiating.json"
python3 -m pytest -q -p no:cacheprovider --basetemp="$out/tests" \
  python_frontend/tests/production/test_{matrix_pressure,muon_gr}.py
~~~

For the pressure-only mesh comparison use the same environment.

~~~python
from compose_modes.npemu import prepare_reactive_npemu
from validation.reference.matrix_pressure import pressure_root

bg, p, _ = prepare_reactive_npemu(.55, response_points=None)
for seed in (61.61319, 38.76427, 27.8615):
    a = pressure_root(bg, seed, p)
    b = pressure_root(bg, seed, p, samples=65537, match=.60)
    print(a, b, abs(a-b))
~~~
