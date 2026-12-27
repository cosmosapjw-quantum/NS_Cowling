# Independent thermodynamic test of the joined composition profile

The [joined model](../../python_frontend/compose_modes/joined.py)
preserves the [RKTE13 equilibrium barotrope](MUON_STAR.md) at entropy
$0.08\,k_B$ per baryon. It prescribes a new minimum $Y_*(x)$ in the
two lepton fractions and a susceptibility $H_*(x)$, with
$x=\ln(n/1\,{\rm fm}^{-3})$. A local extension of the energy per baryon is

$$
e(x,Y)=e_\beta(x)+Q(x,Y),\qquad
Q(x,Y)=\tfrac12(Y-Y_*)^TH_*(Y-Y_*).
$$

Here $Y_p=Y_e+Y_\mu$ and $P=n e_x$. This is a model for departures from a
prescribed equilibrium. In particular the pressure on the equilibrium
curve is unchanged since $Q=Q_x=0$ there. The equilibrium curve alone
cannot determine either of these composition inputs. For context on
composition gradients in a normal fluid see
[Passamonti, Andersson & Ho, section 3](https://doi.org/10.1093/mnras/stv2149).
The [SFHo source model](https://compose.obspm.fr/eos/33) includes nuclei.
The pinned thermodynamic slices supply no separate dynamic equations for
nuclear abundances in the crust.

## Differentiating at fixed fractions

Set $Y=Y_*(x_0)$ and hold it fixed while varying $x$ about $x_0$.
At $x_0$ the pressure-derivative excess $K$ in MeV is

$$
K=\left(\frac{\partial P}{\partial n}\right)_{s,Y}
 -\frac{dP_\beta}{dn}
 = Q_{xx}
 = -Y_*'{}^T \partial_x Q_Y
 = Y_*'{}^T H_* Y_*'.
$$

The full difference is $Q_x+Q_{xx}$ before evaluating at the minimum.
The [test](../../validation/reference/check_join_derivatives.py)
cancels the common equilibrium energy before differencing, then computes
the second derivative of $Q$ and independently the product of two first
derivatives. It evaluates $K$ from the production output by inverting
the total inverse-sound-speed gap $D=D_1+D_2$,

$$
K_{\rm profile}=\mu_b\frac{\chi_e^2 D}{1-\chi_eD},\qquad
\chi_e=\frac{dP_\beta}{d\epsilon_\beta},\qquad
\mu_b=\frac{\epsilon_\beta+P_\beta}{n}.
$$

No rates enter this test. A low-density coordinate of zero stiffness
has zero contribution to $K$. In the bridge between 0.10 and 0.115
fm$^{-3}$, use the same log-density quintic partition for the minimum
and curvature. Recompute the minimum at every displaced density to
retain its full derivative.

The outer calculation reads the single-charge curvature and electron
fraction from the [inherited energy](../../python_frontend/compose_eos/rkte_lagrangian_star.py).
For the inner input the test solves the [fit](../../python_frontend/compose_eos/rkte_multilepton.py)
by nested scalar roots for chemical and thermal equilibrium, then
restores the prescribed entropy after each fixed-density displacement
in composition. Fourth-order differences of the two forces yield
$H_{ee}$ and $H_{\mu e}$ for an electron step $5\times10^{-5}$.
Use reciprocity for the other mixed entry and a *relative* muon step
of 0.002 for $H_{\mu\mu}$ to preserve positivity in the dilute tail.
The test therefore samples the same fitted matter with an independent
differentiation scheme. It cannot detect a bias common to the fit or
a violation of reciprocity by independent microscopic data.

## Numerical comparison

The [receipt](join_derivatives_20261227.json) uses the actual material
nodes nearest 14 target densities. It avoids testing interpolation
between nodes. The star has central density 0.55 fm$^{-3}$ and 513
requested response points before inclusion of anchors. Fourth-order
log-density stencils use steps $2\times10^{-4}$ and $10^{-4}$. At 11
points outside the bridge the test also differences the parent pressure
laws at fixed and re-equilibrated composition. The other three points
have no parent pressure law for their interpolated composition. A null
entry records this distinction.

| Density (fm$^{-3}$) | $K_{\rm profile}$ (MeV) | From energy (MeV) | Direct parent pressure (MeV) |
|---:|---:|---:|---:|
| 0.0859331 | 0.0113593951 | 0.0113593951 | 0.0113593951 |
| 0.1069074 | 0.8816286853 | 0.8816286853 | — |
| 0.1192426 | 1.4989270756 | 1.4989270809 | 1.4989270789 |
| 0.1412603 | 2.2357911705 | 2.2357911835 | 2.2357911770 |
| 0.1930856 | 1.1695959013 | 1.1695959012 | 1.1695959013 |

The largest relative discrepancy was $5.83\times10^{-9}$ or less
against a $2\times10^{-6}$ threshold. That tests an excess derivative,
so it does not validate absolute pressures. In the equilibrium join
at 0.16–0.22 fm$^{-3}$ the difference between the prescribed background
and homogeneous equilibrium pressures is measurable. For example
$P_\beta/P_{\rm hom}-1$ is $+0.02252$ at 0.161767 and $-0.02597$ at
0.193086 fm$^{-3}$. The comparison at 0.222788 gives $5.94\times10^{-8}$.
A consistent quadratic completion can coexist with these differences
because it fixes only the transverse curvature and the moving minimum.
The calculation gives no unique microscopic transition pressure.

## Reproduction and negative control

Use the project root, pinned sources, native toolchain and a new output
path on admitted scratch space.

~~~sh
export PYTHONPATH="$PWD/python_frontend:$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python3 validation/reference/check_join_derivatives.py "$out/derivatives.json"
~~~

Holding the partition fixed during differentiation drops the term
$w'(Y_{\rm core}-Y_{\rm outer})$. This shifts $K$ by
$-1.71\%$, $-3.76\%$ and $-1.70\%$ at the three bridge points. Reproduce
this deliberate error and the separate pressure comparison as follows.

~~~python
from validation.reference.check_join_derivatives import (
    ENTROPY, END, Tangent, derivative, _inputs)
from compose_modes.joined import prepare_joined
import numpy as np

beta, raw, _, _ = _inputs(129)
test = Tangent(beta, raw)
bg, profile, meta = prepare_joined(.55, response_points=513, join_end=END)
grid = np.array(meta['density_grid_fm3'])
for target in (.103, .107, .112, .162, .193, .223):
    n = float(grid[np.argmin(abs(grid-target))])
    if n < END:
        u = np.log(n/.10)/np.log(END/.10)
        w = u**3*(10-15*u+6*u*u)
        def fixed(dx):
            p = n*np.exp(dx)
            ye = test.base.props(p)[3]
            row = test.fit.isentrope(p, ENTROPY)
            return np.array([(1-w)*ye+w*row["Ye"], w*row["Ymu"]])
        d = derivative(fixed, 1e-4)
        bad = d@test.state(n)[1]@d
        print(n, "fixed partition", bad/test.check(n,1e-4)[0]-1)
    else:
        h = bg.eos.enthalpy_at_density(n)
        p = bg.eos.state_at_enthalpy(h)["p"]
        full = test.fit.isentrope(n, ENTROPY)["p"]
        print(n, "pressure", p/full-1)
~~~
