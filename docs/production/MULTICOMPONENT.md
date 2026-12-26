# Coupled electron and muon beta relaxation

This example follows two positive-frequency polar modes of one static SFHo
star. It also replays a separate **cold npe** experiment with a constrained
two-coordinate constitutive law. The two experiments answer different
questions. The first tests the dynamics of a populated muon component.
The second tests whether the matrix pipeline preserves the original
single-channel model exactly in its accessible subspace.

## From the energy Hessian to the shooting coefficients

Use local charge neutrality, $Y=(Y_e,Y_\mu)^T$, $Y_p=Y_e+Y_\mu$,
$x=\ln(n/1\,{\rm fm}^{-3})$ and fixed entropy per baryon. The energy per
baryon $e$ includes rest energy, $\epsilon=ne$ and $P=ne_x$. At chemical
equilibrium $g=e_Y=0$. Define

$$
H=e_{YY}|_{x,s},\quad d=\frac{dY_\beta}{dx}=-H^{-1}e_{Yx},\quad
\mu_b=(\epsilon+P)/n,\quad \chi_e=\frac{dP_\beta}{d\epsilon_\beta}.
$$

Here $\chi=c_s^2/c^2$. The subscript $e$ on $\chi_e$ means equilibrium.
Use the [constant-entropy Hessian](MUON_STAR.md), including the positive
thermal outer-product term. The [kinetic model](MUON_RATES.md) uses
proper time $\tau$, $dY/d\tau=-Lg$, $L=L^T\succeq0$.
For two beta currents with no interconversion, $L$ is diagonal.
The shared proton fraction gives $H_{e\mu}\ne0$. Consequently the
generator of chemical relaxation $LH$ generally mixes both coordinates.

With $e^{-i\omega t}$ and lapse $e^\Phi$, write $z=-i\omega e^{-\Phi}$
in proper inverse seconds, $\omega=2\pi f$. For Lagrangian perturbations
of a single normal fluid the linear equations are

$$
\Delta g=H(\Delta Y-d\Delta x),\qquad
(zI+LH)\Delta Y=LHd\,\Delta x .
$$

Since $\Delta\epsilon=n\mu_b\Delta x$ and $P_Y=-n d^TH$,
the frozen derivative is $\chi_f=\chi_e+d^THd/\mu_b$. Substituting the
composition solution gives

$$
\chi(z)=\frac{\Delta P}{\Delta\epsilon}
       =\chi_e+\frac{z}{\mu_b}d^TH(zI+LH)^{-1}d
       =\chi_e+z u^T(zI+A)^{-1}u ,
\qquad H=CC^T,\quad A=C^TLC,\quad u=C^Td/\sqrt{\mu_b}.
$$

The stellar equations need $1/\chi$. A rank-one inverse update gives

$$
\frac{1}{\chi_e}-\frac{1}{\chi(z)}
 =\frac{z}{\chi_e^2}u^T(A+zM)^{-1}u,\qquad
 M=I+\frac{uu^T}{\chi_e}.
$$

For $A v_j=b_j M v_j$ with $v_i^TMv_j=\delta_{ij}$ define
$D_j=(u^Tv_j/\chi_e)^2$. The [matrix solver](../../python_frontend/compose_modes/matrix_response.py)
uses a Cholesky factor of $M$ to solve a real symmetric eigenproblem.
All $b_j$ and $D_j$ are nonnegative. The inverse derivative has the forms

$$
a(z)=\frac{1}{\chi_e}-\sum_jD_j\frac{z}{z+b_j}
    =\frac{1}{\chi_f}+\sum_jD_j\frac{b_j}{z+b_j},\qquad
\sum_jD_j=\frac{1}{\chi_e}-\frac{1}{\chi_f}.
$$

The last equality is checked at construction. For real $f>0$,
$\operatorname{Im} a\ge0$. A null pole with finite weight preserves a
frozen contribution as $z\to0$. At exactly zero frequency use this
limit from nonzero frequency. The mode solver follows branches only
in the positive-real-frequency half-plane. The table stores proper
$b_j$ and the integrator applies the lapse once. The two weights and
two ordered pole rates are interpolated linearly in enthalpy. At a
degeneracy the total response is unique but the individual weights
can be basis dependent. The smallest sampled pole separation in the
two-current core was $0.11006\ {\rm s}^{-1}$ or greater. Models with
crossings require additional interpolation tests.

## Exact reduction and a counterexample

Write $H=\left(\begin{smallmatrix}a&b\\ b&c\end{smallmatrix}\right)$
positive definite and $L=\operatorname{diag}(\ell,0)$ with $\ell>0$.
For $d=(q,0)^T$ the conserved fraction has $\Delta Y_\mu=0$. The first
equation yields $\Delta Y_e=\nu q\Delta x/(z+\nu)$ with $\nu=\ell a$.
Thus even a nonzero cross curvature $b$ gives the old law

$$
\chi_f=\chi_e+a q^2/\mu_b,\qquad
\frac{1}{\chi_e}-\frac{1}{\chi(z)}
=\left(\frac{1}{\chi_e}-\frac{1}{\chi_f}\right)
 \frac{z}{z+\nu\chi_e/\chi_f}.
$$

If $d_\mu\ne0$, the first equation gives
$\Delta Y_e/\Delta x\to d_e+(b/a)d_\mu$ in the slow limit. The
Schur complement leaves

$$
\lim_{z\to0}\chi(z)=\chi_e+(c-b^2/a)d_\mu^2/\mu_b.
$$

A rate switch alone therefore need not reproduce the original star.
At the centre of the populated model the residual inverse gap is
0.00402623 for electron reactions alone and 0.000699716 for muon
reactions alone.

The [symbolic check](../../validation/reference/check_matrix_algebra.py)
tests seven identities including both limits. The
[cold replay](../../validation/reference/check_scalar_limit.py) makes
two further comparisons against the [previous results](finite_reactions_20261226.json)
at commit `0c02e6a1dd2ac291f18a725d549ef9e4c076fe66`.

1. Keep the cold background, composition, stiffness, effective-mass
   interpolation, temperature law and density gate. At 1,327 proper-rate
   knots the accessible coordinate uses the physical electron kernel
   with $Y_p=Y_e$. A conserved spectator adds arbitrary positive
   stiffness. The largest relative difference at 1,326 positive rates
   was $1.56\times10^{-15}$ or less. Four frequencies including two
   complex values gave maximum absolute inverse-derivative difference
   $3.58\times10^{-15}$ or less. The zero-rate endpoint is included.
2. To preserve the previous order of interpolation and inversion in the
   mode calculation, lift the scalar interpolants **at each integration
   stage**. In normalized units set $\mu_b=1$, $a=b=1$, $c=2$,
   $q=\chi_e\sqrt{D/(1-\chi_eD)}$, $D=1/\chi_e-1/\chi_f$ and $\ell=\nu$.
   This reproduces the scalar stiffness and rate through the general
   eigensolver. A test disables the old scalar response to catch a
   fallback. The normalized coordinates have no meaning as a physical
   muon fraction. Precomputing nodal inverse poles and interpolating
   those instead would change the discrete problem.

[All nine complex frequencies](scalar_limit_20261226.json) agree to
$1.49\times10^{-14}$ Hz in absolute difference. The cases are
$\ell=2$ g2, g1, f, p1, p2 and $\ell=3$ g2, g1 for $\nu=100$ s$^{-1}$,
then $\ell=2$ g2, g1 for modified Urca at $k_BT_\infty=0.5$ MeV.
The exact statement is algebraic. Finite-precision mode agreement
does not require byte-identical complex frequencies.

## Populated muon star

Use a nonrotating SFHo equilibrium at $s/k_B=0.08$ per baryon,
$n_c=0.55$ fm$^{-3}$, $M=1.50605944\,M_\odot$, $R=11.8026755$ km.
At the centre $k_BT=2.09527$ MeV, $Y_e=0.05422844$ and
$Y_\mu=0.03099390$. For unpaired, neutrino-transparent matter with
neutron-spectator modified Urca, the [measured inputs](npemu_20261226.json)
give

$$
H=\begin{pmatrix}1737.8144&573.6951\\573.6951&1976.9403\end{pmatrix}
\,{\rm MeV},\quad
L=\operatorname{diag}(0.00407712,0.00338324)\,{\rm MeV}^{-1}{\rm s}^{-1},
$$

$$
LH=\begin{pmatrix}7.08528&2.33903\\1.94095&6.68845\end{pmatrix}\,{\rm s}^{-1}.
$$

The chemical eigenvalues are 4.746942 and 9.026797 s$^{-1}$.
The corresponding inverse-response poles are 4.745549 and 9.005021
s$^{-1}$. Substituting the former into the inverse derivative would
violate the response equation. At 513 core knots and six trial frequencies
the maximum $|\chi_{\rm direct}a_{\rm poles}-1|$ was below
$2.23\times10^{-16}$. This calculation solves simultaneously for both
fractions in the original coordinates. It shares the thermodynamic
and kinetic inputs with the pole calculation.

| Ancestor | Cowling $f$ (Hz) | Mesh indicator, real (Hz) | Mesh indicator, relative imaginary | Pressure cross-check, absolute (Hz) |
|---|---:|---:|---:|---:|
| g2 | $38.76300614-0.15421366i$ | 0.0000894 | 0.0000153 | $4.61\times10^{-8}$ |
| g1 | $61.60853805-0.07226089i$ | 0.0001216 | 0.0000255 | $1.66\times10^{-7}$ |

The reference has 513 response points, 129 core equilibrium points
and 8,193 native TOV samples. The 65- versus 129-point equilibrium
pilot, using the sparse material rows directly, moved the real g1
frequency by about 0.0115 Hz. The refined calculation solves the
equilibrium composition at its own response knots. Change one mesh at
a time to 257 and 1,025 response points, 65 equilibrium points and
32,769 native samples. Each indicator adds the largest path refinement
shift to the five-mesh spread. Acceptance requires real drift at most
0.001 Hz and relative imaginary drift at most 0.002. The maximum relative
work defect on both paths over the five meshes was below $9.47\times10^{-6}$.
The [independent pressure formulation and radiating GR check](MUON_GR.md)
use the same material response. The [GR results](muon_gr_20261226.json)
include a separate 513-point calculation. Only the local polar g2 and
g1 branches have these combined tests.

### Sensitivity to the composition buffer

The effective $d$ in the response vanishes below 0.22 fm$^{-3}$ and
rises with the quintic weight in [the stellar model](MUON_STAR.md).
This prescription assumes a buoyancy profile inside the buffer.
Holding the equilibrium and reaction rates fixed while changing
the upper edge gives the following [three calculations](npemu_taper_20261226.json).

| Upper edge (fm$^{-3}$) | Cowling g2 (Hz) | Cowling g1 (Hz) |
|---:|---:|---:|
| 0.24 | $39.608247-0.149978i$ | $63.032999-0.066539i$ |
| 0.25 | $38.763006-0.154214i$ | $61.608538-0.072261i$ |
| 0.26 | $37.967597-0.158456i$ | $60.326573-0.077894i$ |

The central case exactly replays the reference profile hash and mode
records. The largest g1 real shift is 1.42446 Hz. This sensitivity to
model choice dominates the sampled numerical drift. The variations do
not define a physical uncertainty interval. A continuous composition
model spanning the outer core, muon onset and the crust remains necessary
for precision predictions. No inference about the isolated effect of
muons follows from comparing this isentrope with a different cold star.

## Replay

From a source checkout with the pinned inputs and native toolchain,
use a fresh output directory on admitted scratch space. The symbolic
check used SymPy 1.14.0 with assertions enabled.

~~~sh
export PYTHONPATH="$PWD/python_frontend:$PWD:$PWD/scripts:$PWD/python_frontend/tests/full_gr"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1
out=$(mktemp -d)
export NS_COWLING_CACHE_ROOT="$out/cache"
python3 -m compose_modes.cli sfho-npemu --density-fm3 .55 --window-hz 32 85 \
  --output "$out/one.json"
python3 validation/reference/check_matrix_algebra.py
python3 validation/reference/check_scalar_limit.py "$out/recovery.json"
mkdir "$out/receipts"
python3 validation/reference/check_npemu.py --generate \
  --directory "$out/receipts" --output "$out/study.json"
cmp "$out/one.json" "$out/receipts/m-513-129-8193.json"
python3 validation/reference/check_muon_gr.py "$out/gr.json"
python3 -m pytest -q -p no:cacheprovider --basetemp="$out/pytest" \
  python_frontend/tests/production/test_{matrix_response,matrix_pressure,muon_star,muon_rates,muon_gr}.py
~~~

The buffer diagnostic used the same 513-point grid, including the
original reference edge. Run with the same environment and a fresh path.

~~~sh
python3 - "$out/taper.json" <<'PY'
"""Same SFHo star and reactions, changing only the upper taper edge."""
import sys

import numpy as np

from compose_cowling._run_io import write_json
from compose_eos.artifact import digest
from compose_modes import continue_matrix, inverse_poles
from compose_modes.cowling_cli import _runtime
from compose_modes.muon_star import prepare_npemu
from compose_modes.muon_rates import npemu_mobility

runtime = _runtime()
bg,rows,star = prepare_npemu(.55,response_points=513)
L,source = npemu_mobility(rows)
n,h,mu,H,d = (np.array([r[key] for r in rows])
              for key in ("n","h","mu_b","H","beta_slope"))
ce = bg.eos.sound_speed2_grid(h)
tests = []
for end in (.24,.25,.26):
    t = np.clip((n-.22)/(end-.22),0.,1.)
    smoothed = d*t[:,None]**3*(10-15*t+6*t*t)[:,None]
    a,b = inverse_poles(ce,mu,H,smoothed,L)
    profile = [[bg.surface_h,0.,0.,0.,0.]]+np.column_stack((h,a,b)).tolist()
    r = continue_matrix(bg,[32.,85.],profile=profile)
    print(end,r["status"],r["reason"],r["modes"],flush=True)
    if r["status"]!="LOCAL_REACTION_PATH_CHECKED":
        raise ArithmeticError(r["reason"])
    tests.append(dict(taper_end_fm3=end,profile_sha256=digest(profile),modes=r["modes"]))
if _runtime()!=runtime:
    raise RuntimeError("inputs changed")
write_json(sys.argv[1],dict(star=star,kinetics=source,samples=tests,seed=None,
                           sources_sha256=runtime["sources_sha256"]))
PY
~~~
