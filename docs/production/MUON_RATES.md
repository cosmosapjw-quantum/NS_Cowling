# Electron and muon mobilities on the SFHo isentrope

## Variables and local rates

For the homogeneous [isentropic core](MUON_STAR.md), take
$Y=(Y_e,Y_\mu)^T$, $Y_p=Y_e+Y_\mu$ and the energy gradient
$g_\ell=\mu_p+\mu_\ell-\mu_n$ in MeV. Each forward neutron decay
produces one proton and one lepton of the chosen species. With no
lepton conversion, a channel changes only its own lepton fraction.
For $A_\ell=-g_\ell$ the decay-minus-capture rate per proper volume
and time is $\Gamma_\ell(A_\ell)$. To linear order about balance,

$$
\left(\frac{dY}{d\tau}\right)_{\rm weak}=-L g,\qquad
L_{\ell k}=\frac{\delta_{\ell k}}{n}
\left.\frac{\partial\Gamma_\ell}{\partial A_\ell}\right|_0 .
$$

Each slope has units fm$^{-3}$ MeV$^{-1}$ s$^{-1}$, so $L$ has units
MeV$^{-1}$ s$^{-1}$. The susceptibility $H$ is measured in MeV.
The homogeneous relaxation matrix is $LH$ in proper s$^{-1}$.
Both channels respond to $Y_p$, so $H_{e\mu}$ couples them even when
$L$ is diagonal. At fixed density and entropy the linear source removes
chemical free energy at rate $g^T Lg\ge0$ per baryon. This calculation
omits the independent changes in entropy and neutrino energy.

The [mobility function](../../python_frontend/compose_modes/muon_rates.py)
takes beta-equilibrated rows from `prepare_npemu`, where both chemical
residuals, entropy and charge neutrality are checked. Its own checks
concern the local Fermi surfaces and rate domain. Direct calls on
perturbed fractions return a prefactor evaluated at those fractions.
They do not solve the equilibrium problem.

## Neutron spectator approximation

Use the normal, neutrino-transparent neutron-spectator kernel
[mu_spectrum](../../python_frontend/compose_eos/rkte_nc_transport.py)
with the proton branch disabled. The nucleon prefactor follows
[Alford et al. (2021)](https://doi.org/10.3390/universe7110399).
For the lepton velocity and phase integral see
[Haensel, Levenfish and Yakovlev (2001), Eqs. (8)–(17)](https://arxiv.org/abs/astro-ph/0103290).
Write $\theta=k_B T$ in MeV and $\eta=A_\ell/\theta$. The repository
prefactor $P_\ell(\theta)$ scales as $\theta^7$ at fixed Fermi momenta
and effective masses. The remaining dimensionless net integral is

$$
I(\eta)=\int_0^\infty z^2 [f_5(z-\eta)-f_5(z+\eta)]\,dz,\quad
f_5(z)=\frac{(z^2+\pi^2)(z^2+9\pi^2)}{24(1+e^z)}.
$$

Thus $I(0)=0$ and $I'(0)=4\int_0^\infty z f_5(z)\,dz=367\pi^6/1512$.
Derivatives of the prefactor multiply $I(0)$. The Jacobian needs only

$$
L_{\ell\ell}=\frac{P_\ell(\theta)}{n\theta}\frac{367\pi^6}{1512}.
$$

The code evaluates $P_\ell$ at 1 MeV and uses the sixth power of the
local thermal energy in MeV. This prescription has an exact zero
temperature rate limit. No extra lapse or factor of $2\pi$ enters
the mobility. On the isentrope the temperature varies with density.
The earlier cold calculation uses a different prescribed temperature.

The inherited kinetic prefactor uses $v_{F\ell}/c=p_{F\ell}c/E_{F\ell}$
with mass energies 0.51099895 MeV and 105.6583755 MeV, respectively.
The SFHo isentrope treats electrons as massless for its thermodynamics.
Keeping the electron mass in the kinetic factor matches the previous
electron kernel. Both Fermi-surface direct-Urca triangles must be closed
and $\theta$ must be at most 0.1 times each kinetic Fermi energy. The
latter is a diagnostic cutoff. It does not bound thermal broadening or
the error of the rate model. Densities must lie in $[0.22,0.55]$
fm$^{-3}$ with two populated lepton seas. The implementation omits
direct Urca, proton spectators, lepton interconversion, pairing, medium
corrections and neutrino transport.

## Effective masses and reduction

The historical microphysics interpolation in the transport campaign
requires a separate array absent from this checkout. Instead use the
same leading degenerate entropy inversion as the
[one-component branch](BETA_RATES.md), now evaluated at the star's
**total** proton fraction. Interpolate the pinned 0.1 MeV baryonic
entropy in log density and then in $Y_p$ by PCHIP. The assumed common
scalar shift leaves the neutron-proton mass difference unchanged.
At $n=0.33113112$ fm$^{-3}$, for the eleven tabulated proton fractions
from 0.03 through 0.13, the maximum fractional difference from the
[1 MeV mass anchors](../../campaigns/RKTE_INTERNAL06_20261130/data/SFHo_core_slice.json)
is $2.913\times10^{-5}$ or less across both species. This is a comparison
of two observables at nearby temperatures, with shared underlying matter
physics. It cannot certify the masses throughout the entire core.

To reduce to the previous kinetic law, retain the same electron-only
equilibrium, $Y_p=Y_e$, masses, temperature and scalar susceptibility.
At the common density knot $0.33113112$ fm$^{-3}$ on the cold benchmark
with $k_BT_\infty=0.5$ MeV, $L_{ee}H_{ee}$ and the earlier proper rate
$0.015588810365727183$ s$^{-1}$ agree to a relative difference of
$1.12\times10^{-16}$ or less in the tested environment. Setting
$L_{\mu\mu}=0$ on a populated muon background retains a frozen muon
fraction and generally changes the pressure response. Removing the
muon degree of freedom also changes the equilibrium and thermodynamics.

## Numerical checks

For the [129-point source](../../campaigns/RKTE_INTERNAL13_20261201/data/npemu_129_core.json)
and $n_c=0.55$ fm$^{-3}$, the working core has 69 samples including
both ends and the taper boundary. At the centre the diagonal entries
of $L$ are 0.00407712 and 0.00338324 MeV$^{-1}$ s$^{-1}$. The eigenvalues
of $LH$ there are approximately 4.74694 and 9.02680 s$^{-1}$. The
minimum electron and muon direct-Urca momentum deficits times $c$ are
72.46 and 108.32 MeV. The maximum sampled ratio of thermal to kinetic
Fermi energy is 0.05997.

A finite difference at $A_\ell/\theta=10^{-4}$ integrates the emitted
spectra over $0\le E_\nu\le80\theta$ with the proper neutrino phase-space
measure. For each species at the first, middle and last eligible source
rows the maximum fractional difference from the analytic slope is below
$5.22\times10^{-10}$. This checks the phase integral, normalization,
sign and thermal scaling with a shared microscopic prefactor.

~~~sh
PYTHONPATH=python_frontend:. python3 -m pytest -q -p no:cacheprovider \
  python_frontend/tests/production/test_muon_rates.py
~~~
