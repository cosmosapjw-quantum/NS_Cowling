# Independent pressure-variable check of finite-rate Cowling roots

The reference calculation in `validation/reference/finite_pressure.py`
shares the cold SFHo TOV background, source thermodynamics and proper
reaction rates with [the continuation study](FINITE_REACTIONS.md). It
independently discretizes the material derivatives, propagates the two
solutions in log radius and refines nearby zeros with a complex secant.
This tests the finite-rate eigenproblem for specified inputs. The
temperature model, neglected reactions, background uncertainties and the
Cowling approximation lie outside this comparison.

## Pressure equations

Take the areal radius in km, $g=d\Phi/dr$, $E=e^\Lambda$, $U=e^{2\Phi}$,
$\omega=2\pi f$ in inverse seconds as seen at infinity and
$k=\omega/c$ with $c=299792.458$ km/s. For $e^{-i\omega t}$ set $s=-i\omega$.
Let $\chi_e$ and $\chi_f$ be the dimensionless equilibrium and frozen
pressure derivatives with respect to energy density. The local relaxation
rate $\nu$ acts in proper seconds. Using $s_\mathrm{local}=s e^{-\Phi}$
and eliminating the lagged abundance gives

$$
\chi=\frac{\chi_f s+\chi_e\nu e^\Phi}{s+\nu e^\Phi},
\quad D=\frac1{\chi_e}-\frac1\chi=
\left(\frac1{\chi_e}-\frac1{\chi_f}\right)
\frac{s}{s+\nu e^\Phi\chi_e/\chi_f}.
$$

The reference interpolates the frozen inverse gap and the lapse times
$\chi_e/\chi_f$ from directly sampled SFHo derivatives. It evaluates $D$
in this factored form. Profile rates use piecewise linear interpolation in
$h=h(R)+\Phi(R)-\Phi(r)$.

Use $X=E\xi^r/r^{\ell-1}$ and $Y=\delta p/[(\epsilon+p)k^2r^\ell]$. In the
displacement convention of the production system these are $W/r^{\ell+1}$
and $-V/(U r^\ell)$. Substitution with $d\log U/dr=2g$ gives

$$
\frac{d}{d\log r}\binom X Y =
\begin{pmatrix}
rg/\chi-\ell-1 & E[\ell(\ell+1)U-r^2k^2/\chi]\\
E/U-Dg^2/(Ek^2) & rgD-\ell
\end{pmatrix}\binom X Y .
$$

The leading regular central ratio is $Y/X=1/(\ell U)$. Vanishing
Lagrangian pressure at the fixed finite cutoff gives
$Y/X=g/(E R k^2)$. Each side starts with $X=1$. DOP853 restarts at
thermodynamic and rate knots and the cells adjacent to the material knots.
Without restarts, adaptive steps sometimes skipped sharp changes, leaving
a noisy determinant and failed secant convergence. The secant uses the
unnormalized determinant. Acceptance requires normalized mismatch below
$10^{-7}$ and a correction below $\max(10^{-7},10^{-9}\Re f)$ Hz. The
search is local to a radius of $0.05\Re f_\mathrm{seed}$. Mode labels are
inherited from the frozen continuation.

## Fixed-background repeat

At $n_c=0.55$ fm$^{-3}$ and $h(R)=3\cdot 10^{-8}$, compare 32,769 and
65,537 density samples, matching radii $0.44R$ and $0.58R$, and relative
tolerances $2\cdot10^{-11}$ and $10^{-11}$. The first seven rows use a
constant proper rate of 100/s. The last two use the
[modified-Urca diagnostic](BETA_RATES.md) at $k_B T_\infty=0.5$ MeV.
Differences measure the change in the computed complex roots under these
joint variations. They do not bound the error.

| $\ell$ | Frozen ancestor | Rate | $\lvert\Delta f\rvert$ (Hz) | $\lvert\Delta\Im f\rvert$ (Hz) |
|---:|:---|:---|---:|---:|
| 2 | g1 | constant | 5.67e-6 | 6.68e-8 |
| 2 | g2 | constant | 1.81e-6 | 3.63e-9 |
| 2 | f | constant | 1.90e-6 | 9.87e-12 |
| 2 | p1 | constant | 8.76e-6 | 4.41e-9 |
| 2 | p2 | constant | 1.05e-5 | 3.25e-9 |
| 3 | g1 | constant | 7.34e-6 | 1.07e-8 |
| 3 | g2 | constant | 2.32e-6 | 7.25e-9 |
| 2 | g1 | modified Urca | 5.55e-6 | 1.14e-12 |
| 2 | g2 | modified Urca | 1.71e-6 | 2.97e-14 |

Run at the repository root with its Python frontend and root on `PYTHONPATH`.

```python
from compose_modes import prepare_sfho
from compose_modes.beta_rates import sfho_modified_urca
from validation.reference.finite_pressure import pressure_root

bg = prepare_sfho(.55, native_samples=32769, response_points=2049)[0]
profile, meta = sfho_modified_urca(bg, kbt_infinity_mev=.5, points=2049)
print(meta["rate_sha256"])
cases = [(2, 103.999-5.886j, 100.), (2, 36.14-5.916j, 100.),
         (2, 2403.43, 100.), (2, 6755.56, 100.), (2, 9675.35, 100.),
         (3, 143.25-5.89j, 100.), (3, 50.66-5.91j, 100.),
         (2, 104.1654463-.0000683862j, profile),
         (2, 36.6212611-.000261245j, profile)]
for ell, seed, rate in cases:
    a = pressure_root(bg, seed, rate, ell=ell)
    b = pressure_root(bg, seed, rate, ell=ell, samples=65537, match=.58, rtol=1e-11)
    print(ell, seed, a, b, abs(a-b), abs(a.imag-b.imag))
```
