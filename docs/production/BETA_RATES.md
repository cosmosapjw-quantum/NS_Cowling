# Proper-time beta rates for the cold SFHo diagnostic

The two entry points in [beta_rates.py](../../python_frontend/compose_modes/beta_rates.py)
return rows `[h, nu]` in increasing enthalpy and a provenance dictionary.
Pass the rows directly as `rate_s_inv` to `continue_reactive`. The rates
use the proper time of a static fluid element. The mode solver supplies
the conversion to asymptotic time.

## Net slope to relaxation

Keep the [cold npe equilibrium and its Hessian](FROZEN_EOS.md). For
charge-neutral matter, let $Y=Y_e=Y_p$, $A=\mu_n-\mu_p-\mu_e$ and
$\Gamma=\Gamma_{\rm decay}-\Gamma_{\rm capture}$ per proper volume and
proper second. The sign of $A$ is the negative of the RKTE model's
$\partial e/\partial Y$. At fixed baryon density $n$ and entropy per baryon,

$$
 A=-H(Y-Y_\beta),\qquad
 n\frac{dY}{d\tau}=\Gamma=\lambda A+O(A^2),\qquad
 \nu=\frac{\lambda H}{n}.
$$

A positive $H$ and $\lambda\ge0$ give a restoring source. For a
Lagrangian compression the departure is
$\Delta Y-(dY_\beta/d\ln n)\Delta n/n$. At balance, derivatives of the
rate prefactor multiply zero affinity. This reduction presumes the
reaction vanishes on the same beta line at **each** density.

`sfho_beta_rates(bg, samples)` accepts rows of $n$ in fm⁻³,
$Y_\beta$ and $\lambda=\partial\Gamma/\partial A$ in fm⁻³ MeV⁻¹ s⁻¹.
It checks the cold SFHo composition to absolute tolerance $10^{-9}$,
interpolates the slope linearly in density and evaluates $H$ in MeV
from the same background. The caller must establish kinetic balance
and the units of a supplied slope. Neither the warm off-equilibrium
RKTE_INTERNAL06 fluxes nor the HHJ npeμ mobilities of `legacy_ns_urca`
meet this contract.

Both adapters explicitly adopt the support of
[RKTE_INTERNAL09](../../validation/rkte_internal09/reaction_direction.py).
Supply **ungated** slopes covering $0.16$ through $n_c$ in fm⁻³.
The source is multiplied once by $t^2(3-2t)$, where
$t=\operatorname{clip}[(n-0.16)/0.04,0,1]$ using these density units.
Below this layer the composition perturbation remains frozen. This
support is a model choice. The stratification taper in the cold
equation of state is a separate input. The adapters restrict $n_c$ to
$(0.16,1]$ fm⁻³, subject to the existing background checks. The generic
mode solver accepts other independently established rate profiles.

## Neutron-spectator modified Urca

`sfho_modified_urca` uses one linearized channel with freely escaping
neutrinos, unpaired neutrons and protons and a degenerate electron gas.
There is no proton spectator, direct Urca, muon, pairing, opacity,
thermal feedback, or finite-width correction. These approximations
limit the interpretation of the computed damping.

1. Recover the leading density of states from the **baryonic** entropy
   per baryon in column 4 (zero based) of the pinned `sfho_slices.npy`.
   The [slice extractor](../../validation/rkte_internal09/extract_sfho.py)
   keeps the electron contribution separate. Using spin degeneracy two
   and the leading Sommerfeld term in
   [Constantinou, Lalit and Prakash, Eq. (12)](https://arxiv.org/abs/1608.04713)
   gives

   $$
   \frac{S_b}{N_b k_B} =
   \frac{\theta_0}{3n(\hbar c)^3}
   \sum_{i=n,p} q_i \sqrt{q_i^2+M_i^{*2}}+O(\theta_0^3),
   \qquad q_i=\hbar c(3\pi^2 n_i)^{1/3}.
   $$

   Here $\theta_0=0.1$ MeV is the source value of $k_BT$, $q_i=p_{Fi}c$
   and $M_i^*=m_i^*c^2$ is a Dirac mass energy. The Landau mass energy
   of a momentum-independent relativistic mean field is the square
   root in this expression. A common scalar shift fixes
   $M_n^*-M_p^*=1.29334$ MeV. The right-hand side increases with
   $M_n^*$ for positive masses. Solve at each source density from
   $0.15848932$ to $1$ fm⁻³ at the cold $Y_\beta$, using PCHIP in $Y$
   for the entropy. Interpolate $M_n^*$ in $\ln n$ by PCHIP.

2. Set the local thermal energy to
   $\theta=k_BT_\infty\exp(-\Phi)$ using the same positive-pressure
   cutoff normalization as the native TOV background. The thermal
   energy affects only the rate. Reject a sampled point if the
   direct-Urca triangle opens or $\theta$ exceeds one tenth of either
   nucleon's kinetic Fermi energy. This last criterion is a declared
   degeneracy check, without a bound on omitted thermal effects.

3. Use the neutron-spectator prefactor from
   [RKTE mu_spectrum](../../python_frontend/compose_eos/rkte_nc_transport.py).
   It follows the Fermi-surface form in
   [Alford et al., Universe 7, 399, Eqs. (16)–(19)](https://doi.org/10.3390/universe7110399)
   with the repository's electron Fermi velocity factor. For
   $f_5(z)=(z^2+\pi^2)(z^2+9\pi^2)/[24(1+e^z)]$ and $\eta=A/\theta$,
   the net phase integral is the integral of
   $z^2[f_5(z-\eta)-f_5(z+\eta)]$ over positive $z$. Its derivative at
   zero is $4\int_0^\infty z f_5(z)\,dz=367\pi^6/1512$, the
   [RKTE MREF](../../python_frontend/compose_eos/rkte_urca_shell.py)
   normalization. The rate prefactor scales as $\theta^7$ and
   $d\eta/dA=1/\theta$. Hence the slope scales as $\theta^6$, with
   an exact zero-temperature limit. The prefactor already includes
   $1/[(\hbar c)^3\hbar]$ for proper volume and seconds.

## Checks and reproduction

```python
from compose_modes.frozen_eos import prepare_sfho
from compose_modes.beta_rates import sfho_modified_urca

bg, gap, source = prepare_sfho(.55)
rate, meta = sfho_modified_urca(bg, kbt_infinity_mev=.5, points=513)
print(meta)
```

With these settings the 344 knots give a peak local rate
$0.0232936010$ s⁻¹, peak local thermal energy $0.82702344$ MeV and
maximum sampled degeneracy ratio $0.06219$. The direct-Urca momentum
deficit times $c$ stays above $76.85$ MeV on this grid.

Run `python3 -m pytest -q python_frontend/tests/production/test_beta_rates.py`
with `PYTHONPATH=python_frontend:.` and the qualified Fortran builder.
Tests differentiate the fixed-density source, integrate the difference
of the spectral emission rates over neutrino phase space, verify the
sixth power and cold limit, and reject incompatible tables.

The mass anchors in the test come from
[SFHo_core_slice.json](../../campaigns/RKTE_INTERNAL06_20261130/data/SFHo_core_slice.json)
(SHA-256 `bbfae7fc877199b5189b7ac8f62a977ef7867b367ed4cc5e061fb4d6928c7a5f`).
For each density select $k_BT=1$ MeV, evaluate the two mass ratios
by PCHIP in $Y$ at the cold $Y_\beta$, then multiply by 939.56535 and
938.27201 MeV respectively.

| $n$ (fm⁻³) | Inferred $M_n^*$ (MeV) | Reference $M_n^*$ (MeV) | Reference $M_p^*$ (MeV) |
|---:|---:|---:|---:|
| 0.33113112 | 558.761 | 558.775 | 557.481 |
| 0.63095734 | 391.740 | 391.748 | 390.454 |
| 1.00000000 | 284.019 | 284.023 | 282.730 |

Both masses agree to $3\times10^{-5}$ relative at these three points.
This is a check against different observables of the same SFHo model
at nearby temperatures. It gives no general error bound on the mass
interpolation, the reaction law or a physical mode lifetime.
