# SFHo susceptibility at fixed entropy

The [stellar adapter](../../python_frontend/compose_modes/muon_star.py)
uses the [RKTE multilepton model](../../python_frontend/compose_eos/rkte_multilepton.py).
The two independent coordinates are $Y=(Y_e,Y_\mu)$, each a net lepton
number per baryon. Local charge neutrality fixes $Y_p=Y_e+Y_\mu$.
Adopt $n$ in fm$^{-3}$, $x=\ln(n/1\,{\rm fm}^{-3})$, thermal energy
$T=k_B T_{\rm local}$ in MeV, and entropy $s$ in $k_B$ per baryon.
Here $s=0.08$ everywhere. The model has no trapped neutrinos or independent
superfluid velocities. It assumes a static star in chemical equilibrium,
with no evolution of the entropy profile or background cooling.

## Physical susceptibility

The baryonic contribution to the free energy per baryon $f$ is a
degree-nine fit in proton fraction and quadratic in $T^2$ on the locked
SFHo slices. The lepton terms use a massless electron gas and a massive
muon gas, both including antiparticles. The force coordinates are
$F_\ell=f_{Y_\ell}=\mu_p+\mu_\ell-\mu_n$, the negative of the affinity
driving each beta current. At equilibrium $F=0$.

At fixed $n,T$, let $l_i=(\partial n_i/\partial\mu_i)_T$ be the net
charge susceptibility of lepton species $i$. Because the two rows share
the same proton fraction, the isothermal matrix is

$$
H_T=f_{b,Y_pY_p}
\begin{pmatrix}1&1\\1&1\end{pmatrix}
+\operatorname{diag}(n/l_e,n/l_\mu).
$$

Here $f_b$ excludes leptons, $l_e=(\mu_e^2/\pi^2+T^2/3)/(\hbar c)^3$,
and the derivative for muons is the integral of the Fermi occupation
variance divided by $T$. The matrix units are MeV. A diagonal relation
between reaction flux and affinity still couples $Y_e$ and $Y_\mu$
through the common baryonic term.

Define $e=f+Ts$, $s=-f_T$, $u=f_{YT}$, and $s_T=(\partial s/\partial T)_{x,Y}$.
The entropy constraint is $0=s_x\,dx+s_T\,dT-u^T dY$. Eliminating $dT$
from the differential of $F$ gives

$$
H_s=e_{YY}|_{x,s}=H_T+uu^T/s_T,\qquad
b=e_{Yx}|_s=f_{b,Y_px}\mathbf{1}
+\operatorname{diag}(n/l_e,n/l_\mu)Y-u s_x/s_T .
$$

The outer-product correction has a positive sign for positive heat
capacity. Along the fixed-entropy equilibrium curve,

$$
d=\frac{dY_\beta}{dx}=-H_s^{-1}b,\qquad
\left(\frac{\partial P}{\partial n}\right)_{s,Y}
-\frac{dP_\beta}{dn}=d^T H_s d .
$$

Indeed $P=n e_x|_{s,Y}$, so the second term differs from the first
by $b^T d$. The mass-energy derivative on both paths is
$\mu_b=e+P/n$ since $e_Y=0$. Dividing the pressure difference by
$\mu_b$ gives the increase in $c_s^2/c^2$. The implementation
differentiates the baryon polynomial and density spline analytically.
The $T$ and $x$ partials of entropy and the thermal derivative of $F$
use centred differences with steps 0.001 MeV and $10^{-5}$ in log
density. Each returned state must have positive heat capacity and
positive definite $H_s$. The two force residuals are limited to
$10^{-6}$ MeV and the entropy residual to $10^{-8}$.

## Background and finite domain

Two previously computed equilibrium curves supply independent density
grids with [65](../../campaigns/RKTE_INTERNAL13_20261201/data/npemu_65_core.json)
or [129](../../campaigns/RKTE_INTERNAL13_20261201/data/npemu_129_core.json)
points. Both cover 0.16 to 0.94 fm$^{-3}$. Checksums of the selected curve
and of the two underlying SFHo inputs are verified before parsing. The
energy per baryon is cubic Hermite in $x$ with nodal slope $P/n$.
The transition at 0.16–0.22 fm$^{-3}$ uses the inherited equilibrium
blend, including the derivative of the blending weight in the pressure.
Below this transition the RKTE crust proxy contains its thermal correction
$b_{\rm th}(x)s^2$. The low-density pressure continuation has a cold
$4/3$ polytrope plus the thermal term with $b_{\rm th}\propto n^{2/3}$.

The TOV enthalpy is $h=\ln(\mu_b/\mu_{\rm vac})$. Invert it on the
original log-density intervals, with an analytic quadratic inversion in
$n^{1/3}$ below the first tabulated density. Compute the equilibrium
derivative directly as $(e_x+e_{xx})/(e+e_x)$. At Hermite knots $e_{xx}$
can jump. The adapter exposes their locations, adds samples on both
sides and preserves the equilibrium derivative used in shooting.

The two-channel calculation starts at 0.22 fm$^{-3}$. The response
model uses an explicit buffer to remove composition buoyancy from the
inherited envelope. With $t$ clipped to $[0,1]$,

$$
t=(n-0.22)/0.03,\qquad
d_{\rm eff}=t^3(10-15t+6t^2)d .
$$

The returned `beta_slope` is the true homogeneous $d$ and `yprime`
is this effective slope. The quadratic buoyancy correction therefore
contains the **square** of the weight. Below the buffer use zero inverse
gap. Changing the buffer changes the physical model. Muon onset in the
crust and the crustal composition response remain open. A true single
channel limit must reduce both the equilibrium and its material
derivatives. Turning off the muon reaction in a star at this entropy
leaves a frozen muon coordinate and retains its stratification.

Without `response_points` the code uses the locked core samples augmented
at both buffer endpoints and the stellar centre. To vary material resolution
separately, request 33–2049 log-density samples. The code includes both
buffer endpoints and solves for $T$ and the common lepton chemical
potential at each density using the equilibrium entropy and force.
Spline interpolation supplies the initial guess. The TOV enthalpy and
$\mu_b$ always come from the same selected equilibrium barotrope. Some
differences from the continuous fit between nodes persist.

## Reproduction and independent checks

At central density 0.55 fm$^{-3}$, 129 background knots, 8193 native
samples and surface $h=3\times10^{-8}$ the Adams integration gives
$GM/c^2=2.2238850773$ km and $R=11.80267550$ km. The independent
radial DOP853 calculation in $P^{1/4}$ to vacuum differs by
$4.99\times10^{-9}$ relative in geometric mass and $1.45\times10^{-6}$
km in radius. Compare geometric masses to avoid mixing solar-mass
conventions. In five core shells, directly re-solving for temperature
at displaced compositions and differencing both forces recovers
$H_s$ to within $2.95\times10^{-6}$ MeV in maximum absolute entry
error. Differencing the fully equilibrated compositions recovers $d$
to within $2.05\times10^{-10}$ in maximum absolute component error.

~~~sh
export PYTHONPATH="$PWD/python_frontend:$PWD"
python3 -m pytest -q -p no:cacheprovider python_frontend/tests/production/test_muon_star.py
~~~

The following check uses the homogeneous pressure law on both paths,
including at the lower boundary before tapering. It compares the
constant-composition and equilibrated pressure derivatives with the
quadratic form independently of the oscillation solver. Maximum observed
relative difference in the four sampled shells was $3.40\times10^{-10}$.
Numerical agreement of derivatives is separate from the validity of the
underlying SFHo fit or [reaction prescription](MUON_RATES.md).

~~~python
import math
import numpy as np
from scipy.optimize import brentq
from compose_modes.muon_star import _inputs, prepare_npemu
from compose_eos.rkte_multilepton import BaryonFit

beta, raw, _, _ = _inputs(129)
fit = BaryonFit(beta, raw)
bg, rows, _ = prepare_npemu(.55)
for r in (rows[0],rows[12],rows[36],rows[-1]):
    n, T = r["n"], r["T"]
    y = [r["Ye"], r["Ymu"]]
    def difference(dx):
        a = n*math.exp(dx)
        t = brentq(lambda t:fit.matter(a,t,*y)["s"]-.08,T-.25,T+.25,xtol=1e-12)
        return fit.matter(a,t,*y)["p"]-fit.isentrope(a,.08)["p"]
    def derivative(dx):
        return (difference(dx)-difference(-dx))/(2*n*dx)
    d = np.array(r["beta_slope"])
    theory = d@r["H"]@d
    fine = (4*derivative(5e-4)-derivative(1e-3))/3
    print(n, theory, fine, abs(fine/theory-1))
~~~
