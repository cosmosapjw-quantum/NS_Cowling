# What do three g-mode decay rates distinguish?

We vary the composition and the spatial profile of the weak reaction
rates separately, keeping a prescribed isentropic SFHo equilibrium.
We then test a contrast of three decay rates calibrated in Cowling
against outgoing full-GR solutions. On this grid it responds to a change
in the density range of the reaction ramp. It does **not** resolve a
second chemical relaxation time against a one-rate control matched at
each material knot.

This is a conditional forward comparison. Composition degeneracy on a
barotrope is discussed by [Mondal & Gulminelli](https://arxiv.org/abs/2111.04520).
[Alford et al.](https://arxiv.org/abs/2209.04717) studied bulk viscosity
of npeμ matter with direct Urca, [Gavassino](https://arxiv.org/abs/2304.05455)
derived a two-relaxation bulk response, and
[Zhao et al.](https://arxiv.org/abs/2504.12230) studied chemical damping
and suppression of composition modes. Here the question is how much
information about **where** the fluid relaxes survives the loss of a
common normalization and one prescribed composition uncertainty.
These comparisons use modified Urca and a low fixed entropy. They do
not reproduce those papers' temperature sequences or rate tables.

## Two independent material choices

Use the [coupled response](MULTICOMPONENT.md), $s/k_B=0.08$ per baryon,
$x=\ln(n/1\,{\rm fm}^{-3})$ and $Y=(Y_e,Y_\mu)^T$. The [implementation](../../python_frontend/compose_modes/joined.py)
prescribes an energy per baryon in MeV locally about equilibrium,

$$
e(x,Y)=e_\beta(x)+\tfrac12(Y-Y_*)^T H_*(Y-Y_*).
$$

For a window $[l,u]$ in baryon density, put
$t=\mathrm{clip}(\ln(n/l)/\ln(u/l),0,1)$ and $w=t^3(10-15t+6t^2)$.
Join the outer electron tangent $Y_o=(Y_{e,o},0)^T$,
$H_o=\mathrm{diag}(a,0)$ to the homogeneous isentropic fit $Y_c,H_c$
over $[0.10,j]$ in fm$^{-3}$. Linearly blend both $Y$ and $H$ with
weight $w$ on the core. At the moving minimum,

$$
d_*=\frac{dY_*}{dx}=(1-w)d_o+w d_c+w_x(Y_c-Y_o),\qquad
\chi_f-\chi_e=\frac{d_*^T H_*d_*}{\mu_b}.
$$

Here $\mu_b=d(ne_\beta)/dn$ and $\chi=dP/d\epsilon=c_s^2/c^2$.
The gap follows from the fixed-$Y$ second derivative of the quadratic
term. On the equilibrium curve the term and its gradient vanish, so
the pressure, mass and radius remain fixed at the same central density.
Use only the electron coordinate below the join. The outer electron
stiffness retains its inherited taper. The [derivative test](JOIN_DERIVATIVES.md)
checks 14 knots. Dropping $w_x$ biases the quadratic form by up to
3.76% on three interior samples.

Independently set $L=w(n;0.16,r)L_{\rm modified\ Urca}$ for both
neutron-spectator mobilities, with $(j,r)=(0.115,0.22)$ by default.
The fixed equilibrium retains its original 0.16–0.22 blend even when
$r$ changes. Zero mobility outside the active region allows frozen
buoyancy without equilibration. This cut and the composition join are
modelling assumptions. The [homogeneous threshold test](MUON_ONSET.md)
gives a cold onset near 0.119245 and a nonzero thermal population near
$\mu_\mu=m_\mu c^2$ at this entropy. The degenerate formula is unreliable
there. A nonuniform crust calculation and finite-temperature threshold
rates remain open. The earlier `sfho-npemu` model remains available.
Comparing its g1 frequency to this one changes the outer buoyancy law
and cannot isolate a muon effect.

## A counterexample to counting channels

At a knot let $D_j\ge0$ be the inverse-derivative weights and $b_j$
the inverse-response rates in a common time coordinate. For $D=\sum D_j>0$
write $p_j=D_j/D$ and $G(z)=\sum p_j b_j/(z+b_j)$. The
[control](../../validation/reference/check_matched_rates.py) keeps $D$
and replaces the finite rates by $\bar b=\sum p_j b_j$. It preserves
the frozen gap and the leading high-frequency moment. A purely conserved
knot remains conserved. Mixed conserved and active weights in the same
knot are rejected. At $D=0$ the term drops out. With $p=p_1$,

$$
G(z)-\frac{\bar b}{z+\bar b}=
-\frac{z p(1-p)(b_1-b_2)^2}{(z+b_1)(z+b_2)(z+\bar b)} .
$$

This follows by clearing the three denominators. The controlled
difference starts at order $z^{-2}$ and vanishes for coincident rates or
a single populated direction. This approximation is distinct from the
[exact scalar limit](MULTICOMPONENT.md). Between knots we interpolate
positive measures, including for the control. Thus “one rate” applies
at the nodes. [A crossing example and a causal initial-value test](CAUSAL_RESPONSE.md)
show why sorting and interpolating individual poles can lose accuracy.

Let $T=b/(b-i\Omega)$ with $\Omega>0$ and rates redshifted to infinity.
Since $\Re T=|T|^2$, conditioning the complex variance on the shell gives

$$
\Re E[T]-|E[T]|^2
=E[\mathrm{Var}(T\mid n)]+\mathrm{Var}(E[T\mid n]).
$$

At $1\,{\rm rad\,s^{-1}}$ the first and second terms are 0.010386 and
0.124188 for the two-rate model, 0 and 0.131179 for the matched control.
This uses normalized trapezoid weights in $\ln n$ above 0.22, **not**
an eigenmode work kernel. Radial heterogeneity alone can produce an
apparent spread of relaxation times. The nodal test is exact for its
chosen positive weights. Signed or complex observational kernels need
a separate calculation.

## A contrast and its two failure tests

Use $\exp(-i\omega t)$ at infinity, $f=\omega/(2\pi)$ and
$\Gamma_i=-\Im\omega_{g_i}>0$. All log differences are log ratios of
like quantities relative to the default star at the same central
density. First try $Q=\Delta\ln\Gamma_1+3.5432983\,\Delta\ln\Re f_1$,
using the Cowling secant from $j=0.11$ to 0.12 at $n_c=0.55$ and unit
mobility multiplier. It suppresses the join variation on the internal
points, but adding a common log damping offset changes $Q$ by that
offset.

Instead define $d_i=\ln(\Gamma_i^{0.12}/\Gamma_i^{0.11})$ on that same
calibration pair and take the unique weights orthogonal to both
$\mathbf{1}$ and $d$ with unit g1 coefficient, provided $d_2\ne d_3$.

$$
b=\frac{d_1-d_3}{d_2-d_3}=0.342061589615,\qquad
N=\Delta\ln\Gamma_1-b\Delta\ln\Gamma_2-(1-b)\Delta\ln\Gamma_3 .
$$

Multiplying all three decay rates of either star by a common positive
number cancels exactly. This also removes the calibration **secant**,
without imposing linearity elsewhere. A common multiplier on microscopic
mobilities need not scale the three decay rates equally. We tested it
by recomputing the modes. We never refit the weights in GR.

| Solver and test set | Largest absolute control $N$ | $N$ for $r=0.205$ |
|---|---:|---:|
| Cowling, two central densities | 0.00030713 | 0.0854599 to 0.095702 |
| Outgoing full GR, $n_c=0.55$ | 0.001704 | 0.078445 to 0.080111 |

![Magnitude of the matched difference, control maxima and changed ramp minima](damping_contrast_20261227.svg)

[Contrast data](damping_contrast_20261227.json) and
[calculation](../../validation/reference/check_damping_contrast.py).
The calibration endpoints are excluded from the control envelope.
Cowling compares five control and six changed configurations, crossing
the two independent multipliers from {0.25, 0.5, 0.75, 1} in each pair.
These include self-comparisons, intermediate $j$ values 0.1125 and
0.1175, a 2,049-point changed case and transfer to $n_c=0.50$.
GR compares two controls and two changed configurations on 1,025
nominal material points with multipliers {0.5, 1}. The repeated pairs
share inputs and are not independent observations or confidence limits.
A separate +10% mobility test on four Cowling configurations gave
$|N|<9.86\times10^{-6}$.

The two-rate minus matched one-rate comparison gives
$N=4.51\times10^{-6}$ in Cowling, inside the control envelope.
The g3 and g1 real differences are $-2.013\times10^{-5}$ and
$-6.39\times10^{-8}$ Hz, smaller than the respective absolute mesh
sensitivities. No channel count follows. Moreover a density-dependent
rescaling $L\mapsto (w_{\rm new}/w_{\rm old})L$ on the shared positive
support gives exactly the changed ramp. Below the common lower boundary
both vanish. Even ideal data cannot identify the ramp separately from
that rate freedom. The contrast constrains a shape of the effective
response within a specified model family.

## Numerical scope

The reference star has $n_c=0.55$ fm$^{-3}$, $M=1.50605944\,M_\odot$,
$R=11.80267550$ km. The second has $M=1.35978393\,M_\odot$.
For $\ell=2,m=0$ the [Cowling records](joined_controls_20261227.json)
use a 44–190 Hz seed window. The [outgoing GR calculation](JOINED_GR.md)
uses three local disks. Values below use 1,025 and 2,049 nominal
material points respectively and unit rate multiplier.

| Order | Cowling $\Re f$ (Hz) | Cowling $\Im f$ (Hz) | GR $\Re f$ (Hz) | GR $1/\Gamma$ (s) |
|---|---:|---:|---:|---:|
| g3 | 51.753515 | −0.0680310 | 53.198460 | 2.23741 |
| g2 | 69.593660 | −0.0223555 | 70.923702 | 5.75450 |
| g1 | 169.995019 | −0.00213213 | 171.588650 | 67.19531 |

The largest complex difference from an independent pressure integration
is $2.96\times10^{-6}$ Hz or less. Varying material resolution, core rows,
TOV sampling and continuation/integration controls gives at most
0.000735 Hz in the real part and $4.87\times10^{-5}$ relative in the
imaginary part. Changing $j$ between the calibration endpoints alone
moves the real g1 frequency from 171.103 to 169.017 Hz.
Model uncertainty dominates the numerical spread here. The frozen GR
radiative damping, global mode completeness, other entropies and EOS,
rotation, other sources of dissipation and detectability remain open.

## Reproduce

Use the pinned native dependencies and inputs in a source checkout.
Choose admitted scratch space. The first command below the environment
setup runs one star. The subsequent scripts run the 21 Cowling cases,
including a byte-level repeat, matched controls and transfer checks.
They read the committed [GR grid](joined_gr_20261227.json), which can
also be regenerated separately following [these instructions](JOINED_GR.md).

~~~sh
export PYTHONPATH="$PWD/python_frontend:$PWD:$PWD/scripts:$PWD/python_frontend/tests/full_gr"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python3 -m compose_modes.cli sfho-joined --density-fm3 .55 \
  --window-hz 44 190 --response-points 1025 --output "$out/run.json"
python3 validation/reference/check_joined.py --generate "$out/cases" "$out/report.json"
python3 validation/reference/check_damping_contrast.py "$out/cases" "$out/contrast.json"
# Check the published weights and GR pairs and rebuild the figure from the stored records.
python3 docs/production/plot_damping.py "$out/contrast.svg"
cmp "$out/contrast.svg" docs/production/damping_contrast_20261227.svg
~~~

Use fresh paths. The CLI defaults to 513 material points. The numerical
controls above use the explicit finer settings. Retain the raw cases to
check hashes and rerun either analysis without repeating the scan.
