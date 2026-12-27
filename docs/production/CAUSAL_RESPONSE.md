# Pressure-driven relaxation, causal memory and pole crossings

A local check of the [two-current response](MULTICOMPONENT.md) can
avoid diagonalizing the chemical and pressure generators.
The [time-domain calculation](../../validation/reference/check_causal_response.py)
uses a static fluid element, proper seconds and the same equilibrium
derivatives as the frequency-domain model. All amplitudes in this
linear test are coefficients of an infinitesimal driving amplitude.
Work entries are per squared driving amplitude.

Two ideas transferred from earlier cosmology calculations enter the test.
The [REI finite-age consumer](https://github.com/cosmosapjw-quantum/rei_bianchi/blob/505996e343f2638afcca05b70c12f1e8129e50d9/research/rei_expanded_event_consumer/causal_prefix_consumer_20261027/implementation/consumer.py)
computes windows from a common cumulative history, retaining the same
boundary for adjacent intervals. Here that history is the delayed
pressure-step response. The [BASS whole-panel analysis](https://github.com/cosmosapjw-quantum/bass/blob/0fd95e4baadf8982cdb1f9f81725b7b8e8fd0aa1/research/ce1g_20261029/THEORY_KO.md)
accounts for knot jumps separately from evolution on each open panel.
Here a prescribed pressure jump changes the storage functional even
though the composition stays continuous. The source physics and the
interval proofs in those projects do not transfer to this test.

## Independent state and work equations

Set $p=\Delta P/(n\mu_b)$, $y=\Delta Y$, $x=\Delta n/n$,
$v=Hd$, $\chi_f=\chi_e+d^THd/\mu_b$. Inverting the instantaneous
pressure constraint gives $x=p/\chi_f+q^T y$. Define

$$
K=H-\frac{vv^T}{\mu_b\chi_f},\qquad
u=v/\chi_f,\quad q=u/\mu_b,\quad R=LK,\quad r=Lu .
$$

The proper-time IVP is $\dot y=-R y+r p$.
Cauchy–Schwarz in the $H$ metric gives
$K\succeq(\chi_e/\chi_f)H\succ0$. The propagator contracts in the
$K$ norm for $L\succeq0$, including rank loss. A step at zero from
equilibrium therefore has the cumulative delayed response

$$
F(t)=q^T\int_0^t e^{-R a}r\,da
=\sum_j D_j(1-e^{-b_j t}),\qquad t\ge0 .
$$

The IVP side uses a real augmented matrix exponential with a constant
third coordinate. It requires no inverse at zero rate. An input held
at $p_i$ over $[t_i,t_{i+1})$ contributes
$p_i[F(t-t_i)-F(t-t_{i+1})]$ at $t\ge t_{i+1}$. Compare the combined
history to a sequential state update including reversals of the drive.
Only the delayed part is in $F$. The instantaneous term $p/\chi_f$
is separate. For a null pole $b_j=0$ the delayed contribution stays
zero, even when $D_j>0$.

For $a=Ky-up$ the storage function is
$E=y^TKy/2-pu^Ty$ in MeV per baryon. On each open panel
$\dot E=-a^T L a$, and at a knot $[E]=-[p]u^Ty$. Since
$\dot a=-KL a$ on a panel, a separate matrix exponential propagates
$a\otimes a$ and accumulates the integrated heat $W=\int a^TLa\,dt$.
The test checks nonnegative panel heat and the full balance
$E+W=\sum [E]$ after every panel, starting at equilibrium.

## Real impulse transform

At $z=-2\pi i f/e^\Phi$, an impulsive drive leaves $y(0^+)=r$.
Propagate the cosine and sine quadratures of $e^{-zt}e^{-Rt}r$ and
both integrals of their projections onto $q$. This real six-state
calculation checks the complex delayed response
$\sum_j D_j b_j/(b_j+z)$. For $\Re z>0$ the neglected transform tail
beyond $T$ has the bound

$$
\|q\|_2\|r\|_2\sqrt{\kappa_2(K)}
\,e^{-\alpha T}/\alpha,\qquad \alpha=\Re z .
$$

For the central SFHo row at real and damped frequencies we use
$\alpha=\Re z+\lambda_{\min}((R+R^T)/2)>0$ and omit the condition
factor by Euclidean contraction. The check requires $\alpha T=48$.
Analytic continuation outside this convergence region cannot be
tested by the same time integral. The tail estimate excludes roundoff
and error in the computed matrix exponentials.

## Positive interpolation of the inverse response

For a row at enthalpy $h_k$ let $\rho_k=\sum_j D_{kj}\delta_{b_{kj}}$.
At fractional position $\theta$ in an enthalpy cell the
[measure interpolator](../../python_frontend/compose_modes/measure.py)
uses

$$
\rho(h)=(1-\theta)\rho_k+\theta\rho_{k+1}.
$$

The four weights and rates are local quadrature entries from two
adjacent rows, with no additional physical current. At fixed local
$z$ both the delayed step and the delayed frequency response are
linear functionals of this measure. This preserves nonnegativity,
the linearly interpolated total inverse gap, and invariance under
independent permutations of the atoms or splitting a coincident
residue. The lapse must be evaluated at the query point. The local
equilibrium inverse derivative comes from the background. Zero-rate
weights contribute only through the frozen term.

For fixed $z$ away from poles, suppose the exact scalar delayed
response $B(h,z)$ has two continuous derivatives on the cell.
The integral remainder of linear interpolation gives
$|B-B_{\rm interp}|\le(\Delta h)^2\sup|B_{hh}|/8$. This follows by
integrating the absolute Green function of the second derivative
with zero endpoint values. The integral at fraction $\theta$ is
$\theta(1-\theta)(\Delta h)^2/2$. Smoothness here is required of
the scalar observable only. At an actual discontinuity the argument
does not apply, and the interpolation could smooth a genuine
phase boundary. Near a zero-rate onset the error need not be
uniform as $z\to0$.

### A crossing control

Use normalized units with $\chi_e=0.2$, $\mu_b=1$, $H=I$,
$d=(0.2,0)^T$, $L=\operatorname{diag}(1.2(1+t),1-t)$ and
$t=h-1$. The visible pole has rate $1+t$ and residue $5/6$.
The other has rate $1-t$ and zero residue. At $t=0$ the rates
coincide. Bracket the crossing with $t=-a,2a$ and evaluate at zero.
Sorting the rates at each end and separately interpolating their
weights gives rates $1\pm4a/3$ with respective weight fractions
$1/3,2/3$ (higher, lower). The first moment divided by total
weight is then $1-4a/9$. Interpolating the measures gives mean
rate exactly one. The asymmetric bracket prevents accidental
cancellation of the first-order term.

For $\omega=1$ proper rad/s and eight successive spacings from
$2^{-3}$ to $2^{-10}$, the last two spacings give orders 1.00282
for sorted columns and 1.99930 for the measure interpolation.
The latter also gives order 1.99981 for the delayed step at
0.4 proper seconds. The legacy method remains selectable for
historical replay. Request `interpolation="measure"` in
`continue_matrix` to use this interpolation in Cowling stages.
No claim about global eigenvalue order follows from this local test.

## Evidence and reproduction

The [receipt](causal_response_20261227.json) covers the
[stored SFHo centre](npemu_20261226.json), a noncommuting pair,
pure lepton exchange, a conserved fraction, zero mobility, a
mobility ratio of $10^6$, both sides of a crossing and its double
pole. Each case uses nine time boundaries and eight signed pressure
panels. The 23 impulse transforms include the two damped Cowling
frequencies of the stored SFHo star at its central lapse. The
thermodynamic and kinetic inputs are shared with that experiment.

| Test | Largest absolute difference |
|---|---:|
| 324 finite windows | $2.14\times10^{-13}$ or less |
| Sequential state versus pressure history | $1.92\times10^{-14}$ or less |
| Heat plus storage change minus jump work | $1.43\times10^{-14}$ MeV per baryon or less |
| Frequency-domain versus integrated impulse | $3.77\times10^{-14}$ or less |
| Estimated truncation tail alone | $6.26\times10^{-18}$ or less |
| Local permutation and coincident-pole split | $1.58\times10^{-16}$ or less |

The calculations use floating-point matrix exponentials. They test
the local constitutive law with time-independent coefficients, and
supply no uncertainty estimate for the microscopic rates or the
stellar spectrum.

~~~sh
export PYTHONPATH="$PWD/python_frontend:$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python3 validation/reference/check_causal_response.py "$out/causal.json"
python3 -m pytest -q -p no:cacheprovider --basetemp="$out/tests" \
  python_frontend/tests/production/test_measure.py
~~~
