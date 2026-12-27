# Muon onset and the limits of the degenerate rate model

The [threshold check](../../validation/reference/check_muon_onset.py)
continues the homogeneous [SFHo fit](MUON_STAR.md) down to
$0.10$ fm$^{-3}$. The inherited stellar equilibrium starts its join
at $0.16$ fm$^{-3}$. The thresholds below are diagnostics of a
homogeneous extension, **not** measured crust transition densities.
The zero-temperature calculation extrapolates the polynomial in
$(k_B T)^2$ from a table whose lowest thermal energy is 0.1 MeV.

## Regular cold limit

Use $x=\ln(n/1\,{\rm fm}^{-3})$, the common equilibrium lepton
chemical potential $\mu$, and rest energies $m_e c^2=0$ and
$M=m_\mu c^2=105.6583755$ MeV as in the thermodynamic model.
Set $K=3\pi^2(\hbar c)^3$, and write $p_i$ for momentum times $c$ in MeV.
At zero temperature

$$
p_e=\mu,\quad p_\mu=\sqrt{\max(0,(\mu-M)(\mu+M))},\quad
n_i=p_i^3/K,\qquad Y_p=(n_e+n_\mu)/n .
$$

The homogeneous baryonic energy per baryon $B(x,Y_p)$ gives
$B_Y+\mu=0$. Below the crossing $B_Y+M\geq0$ is the one-sided
cost of creating a muon at $Y_\mu=0$. A nonexistent Fermi sea
has no independent linear response. At onset solve
$B_Y(x,M^3/(Kn))+M=0$. Above onset define

$$
q_i^2=\frac{1}{n}\frac{\partial n_i}{\partial\mu}
=\frac{3\mu p_i}{Kn},\qquad r_i=\frac{p_i^2}{3\mu}.
$$

Here $q_i^2r_i=Y_i$. Implicit differentiation of the equilibrium
condition and charge balance gives

$$
w=\frac{d\mu}{dx}=\frac{B_{YY}Y_p-B_{Yx}}{1+B_{YY}q^Tq},
\qquad d_i=\frac{dY_i}{dx}=q_i^2(w-r_i).
$$

The composition Hessian in the populated directions is
$H=B_{YY}\mathbf 1\mathbf 1^T+\mathrm{diag}(q_i^{-2})$.
In a local linearization use the rescaled coordinates

$$
\widehat H=I+B_{YY}qq^T,\quad
\widehat d_i=q_i(w-r_i),\quad
d^THd=\widehat d^T\widehat H\widehat d.
$$

This last expression extends to $p_\mu=0$ without forming an infinite
diagonal entry. At fixed baryon fractions the derivative of each
lepton pressure contributes $Y_i r_i$ to $\partial P/\partial n$.
With $\mu_b=B+B_x+\mu Y_p$, the frozen and equilibrium derivatives are

$$
\chi_f=\frac{B_x+B_{xx}+\sum_i Y_i r_i}{\mu_b},\qquad
\chi_e=\chi_f-\frac{\widehat d^T\widehat H\widehat d}{\mu_b}.
$$

The local subcharacteristic test for a reacting material is
$0<\chi_e\le\chi_f\le1$. Indeed the positive excess of the frozen
bulk modulus over the equilibrium one is
$n\Vert\widehat H^{1/2}\widehat d\Vert^2$.
A coordinate with zero pressure weight can be absent from the acoustic
response even if its homogeneous evolution admits an internal mode.
Counting visible pressure poles alone cannot establish completeness.

At a transverse crossing with $w>0$, write $\delta=n/n_0-1$.
Then $p_\mu=O(\delta^{1/2})$, $Y_\mu=O(\delta^{3/2})$,
$d_\mu=O(\delta^{1/2})$ and $\widehat d_\mu=O(\delta^{1/4})$.
Both the diagonal lepton term and the cross term involving the
muon in $d^THd$ vanish as $O(\delta^{1/2})$. The accessible response
therefore contracts continuously to the electron sector.
The acoustic derivative can still have a cusp. The rescaling is local
and gives no license to differentiate the singular change of basis as
a global coordinate chart.

## Finite entropy and the kinetic domain

For $\theta=k_B T>0$ and $f_\mp=[1+\exp((E\mp\mu)/\theta)]^{-1}$,
write $p=\sqrt{E^2-M^2}$. An independent quadrature in
$u=\sqrt{(E-M)/\theta}$ evaluates both

$$
n_\mu=\frac3K\int_M^\infty p E(f_- - f_+)\,dE,\quad
\frac{\partial n_\mu}{\partial\mu}=\frac3{K\theta}
\int_M^\infty p E\,[f_-(1-f_-)+f_+(1-f_+)]\,dE.
$$

The two signs differ because antiparticles carry the opposite charge.
For positive $\mu$ the net fraction is positive even below $\mu=M$.
The equality is a crossover marker. Thermal muon production also occurs
in the very different environment studied by
[Bollig et al. (2017)](https://arxiv.org/abs/1706.04630).

The degenerate neutron-spectator formula assumes a well-defined
Fermi surface and includes a muon speed factor $p_\mu/\mu$
[Haensel, Levenfish and Yakovlev (2001), after Eq. (11)](https://arxiv.org/abs/astro-ph/0103290).
In that asymptotic expression $L_{\mu\mu}\propto\theta^6p_\mu/\mu$.
Thus $L_{\mu\mu}/q_\mu^2$ remains finite in the cold degenerate
scaling limit where $\theta$ is much smaller than the kinetic
Fermi energy. At fixed positive $\theta$ that hierarchy fails near
onset. Setting the muon abundance to zero below $\mu=M$ loses the
thermal response. Applying the Fermi-surface rate there also lacks
justification. A finite-temperature kinetic calculation is needed.

## Numerical evidence

[Stored results](muon_onset_20261227.json) use SFHo with
massless electrons, ideal muons and neutrino-free chemical equilibrium.

| Diagnostic | Density (fm$^{-3}$) | Net $Y_\mu$ | $\theta/K_{F\mu}$ |
|---|---:|---:|---:|
| Cold threshold | 0.11924501 | 0 | undefined |
| $s/k_B=0.08$, $\mu=M$ | 0.11920208 | 0.000062955 | 0.98315 |
| Muon degeneracy diagnostic | 0.13444470 | 0.0020020 | 0.10000 |
| First inherited core row | 0.16000000 | 0.0064020 | 0.04811 |

Here $K_{F\mu}=\sqrt{M^2+(Kn_\mu)^{2/3}}-M$ is evaluated by
rationalization. The 0.1 test concerns the muon alone. All other
species, reaction kinematics and the calibration range of the
effective masses must also pass the [rate checks](MUON_RATES.md).
Changing the baryon polynomial degree from nine to seven or eight
shifted the three density markers by at most $5.65\times10^{-7}$
fm$^{-3}$. This variation excludes errors from the chosen EOS,
temperature dependence, missing phases and weak reaction model.

The two finest positive offsets $10^{-8},10^{-10}$ gave exponents
1.500008 for $Y_\mu$, 0.499997 for $d_\mu$, and 0.499996 for the
absolute change in $\chi_f-\chi_e$ upon setting only
$\widehat d_\mu=0$ at the same state. The largest difference in
either acoustic derivative across relative offsets $\pm10^{-10}$
was $5.40\times10^{-8}$ or less. At five densities on either side
of onset, differencing $\ln\mu_b$ and $Y_\mu$ along independently
re-equilibrated states recovered $\chi_e$ and $d_\mu$ within
$4.56\times10^{-12}$ in absolute value. The energy-space quadrature
agreed with the momentum integrals at seven thermal states to within
$1.85\times10^{-11}$ relative in density and susceptibility.

~~~sh
out=$(mktemp -d)
OPENBLAS_NUM_THREADS=1 PYTHONPATH="$PWD/python_frontend:$PWD" \
  python3 validation/reference/check_muon_onset.py "$out/onset.json"
~~~
