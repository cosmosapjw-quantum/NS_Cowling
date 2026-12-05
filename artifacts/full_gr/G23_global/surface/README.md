# Moving oblate stellar surface and first-order junction tests

The actual G22 packet of a uniform, cold rest-density \(n=1\) polytrope
defines a stationary material surface \(x=X(\theta)\), with \(x=\bar r/r_e\)
and time \(t'=ct/r_e\). The line element is divided by \(r_e^2\).
The reconstructed first-integral log enthalpy is
\(H=\log(1+2K\rho_0)\) in native geometrized mass units;
the first root \(H=0\) determines \(X\). The equatorial isotropic radius is
the length unit, not the areal radius. The original manifest/packet hashes
are checked by the G23 exterior loader.
All calculations here use real Fourier test profiles with \(m=0,1,2\),
\(W=\omega r_e/c=.73\). The profiles are manufactured perturbations
on the imported stellar metric. They test junction operators and their
signs and do not define a stellar eigenpair.

## Timelike material worldtube geometry

Let \(y^A=(t',\theta,\phi)\). The perturbed embedding is
\(X_\lambda^a(y)=(t',X(\theta)+\lambda f(y),\theta,\phi)\).
Use \(f=A\sin^2\theta\cos(m\phi-Wt'+\varphi)\)
and the metric \(g_\lambda=g+\lambda h\), where the ten
independent components of \(h\) have smooth, nontrivial radial,
angular and Fourier dependence. The derivative of the embedding has
radial row
\[
 (e^x_{t'},e^x_\theta,e^x_\phi)
    =(0,X',0)+\lambda(f_{,t'},f_{,\theta},f_{,\phi}).
\]
The outward unit spacelike conormal is
\[
 N_a=\frac{(-\lambda f_{,t'},1,-X'-\lambda f_{,\theta},-\lambda f_{,\phi})_a}
 {\sqrt{g_\lambda^{ab}\partial_a F_\lambda\partial_b F_\lambda}},
 \qquad F_\lambda=x-X(\theta)-\lambda f.
\]
The same normal direction must be used on both sides. At the perturbed
embedding the direct nonlinear induced and extrinsic metric are
\[
 q^\lambda_{AB}=g^\lambda_{ab}e^a_Ae^b_B,\qquad
 K^\lambda_{AB}=-N^\lambda_a
 \left(\partial_A\partial_B X_\lambda^a+
       \Gamma^\lambda{}^a_{bc}e^b_Ae^c_B\right).
\]
The sign convention is \(K_{AB}=e^a_Ae^b_B\nabla_aN_b\).
The direct solver verifies the timelike signature of each \(q^\lambda\).
Terms involving \(X'\) and \(X''\) remain even at zero perturbation;
their omission changes both traces for a rapidly rotating star.

An independent material-chart calculation holds the embedding fixed,
with \(\mathcal H_{ab}=h_{ab}+(\mathcal L_\xi g)_{ab}\),
\(\xi=f\partial_x\). The fixed conormal's normalization gives
\(\delta N_a=N_a\mathcal H_{NN}/2\) where
\(\mathcal H_{NN}=N^aN^b\mathcal H_{ab}\).
If
\[
 C^a{}_{bc}[\mathcal H]
 =\tfrac12g^{ad}(\nabla_b\mathcal H_{cd}
                +\nabla_c\mathcal H_{bd}-\nabla_d\mathcal H_{bc}),
\]
then
\[
 q'_{AB}=e^a_Ae^b_B\mathcal H_{ab},\qquad
 K'_{AB}=\tfrac12\mathcal H_{NN} K_{AB}
                   -N_a C^a{}_{bc} e^b_Ae^c_B .
\]
The direct comparison evaluates the exact nonlinear geometric rows at
\(\lambda=\pm d\), forms a central secant and compares with this explicit
linearization. First derivatives of the background metric in both
paths use chain rule on the same compactified tensor-product spline.
The first-variation difference in connection is evaluated using
\(\delta g^{ab}=-g^{ac}\mathcal H_{cd}g^{db}\) and fourth-order
coordinate differences of \(\mathcal H\). Analytic derivatives of the
Fourier displacement enter the direct embedding. \(X'\) and \(X''\)
are fourth-order differences of repeated actual enthalpy roots.
This tests consistency of the independent trace constructions at fixed
numerical equilibrium. It does not measure their error relative to
an exact relativistic stellar solution.

For a second chart, use \(\xi^+=\xi^-+v\) and
\(h^+=h^--\mathcal L_vg\), with a second radial Fourier vector
\(v=.07\sin^2\theta\cos(m\phi-Wt'-.41)\partial_x\).
The identified material perturbation is the same on both sides,
so the no-shell linearized junction is \([q']=0,[K']=0\).
The direct nonlinear embedding with the independently varied metrics
tests this gauge-related identification. A pure gauge pair
\((h,\xi)=(-\mathcal L_vg,v)\) is also evaluated; its material
variations vanish. An Eulerian-only matching control holds the surface
fixed on both sides and exposes the nonzero jump.

For a separate side-trace consistency check, parallel surfaces at
\(X\pm\delta\) and \(X\pm\delta/2\) are sampled strictly on each side.
The one-sided linear extrapolants for \(q,K,q',K'\) use
\(2T(X\pm\delta/2)-T(X\pm\delta)\) and a common outward normal.
The perturbation in the exterior chart includes the compensating
coordinate change. These are distinct side samples of one shared
metric interpolant. Independent interior/exterior field solves and the
matching of their unknown amplitudes remain open.

## Free surface and physical vacuum

For the cold \(n=1\) EOS \(p=K\rho_0^2\), \(\epsilon=\rho_0+p\)
and \(H=\log(1+2K\rho_0)\). In the scaled geometry use
\(K_*=K/r_e^2,\ p_*=(e^H-1)^2/(4K_*)\).
At a regular inward radial offset \(d>0\),
\[
 H(X-d,\theta)=-dH_{,x}(X,\theta)+O(d^2),\qquad
 p_*(X-d,\theta)=d^2\frac{H_{,x}^2}{4K_*}+O(d^3).
\]
The normal slope uses the covariant normalization and is independent of
the coordinate slope \(H_{,x}\). Because \(dp/dH=\epsilon+p\to0\),
the bounded regular perturbation of \(p\) at this surface has a
degenerate first derivative. A material enthalpy level set requires
\(\Delta H=\delta H+\xi^x H_{,x}=0\).
Equivalently, the regular interior limit of the rescaled free-surface
row \(\Delta p/(\epsilon+p)\) is \(\Delta H\). This interpretation is
for the physical-vacuum \(n=1\) EOS; a finite-density surface with
nonzero \(\epsilon+p\) has a different boundary-row scaling. If a regular displacement-only
formulation already enforces the algebraic Lagrangian density relation
\(\Delta\rho_0/\rho_0=-P^{ab}\mathcal H_{ab}/2\), then \(\Delta H\to0\) follows
from bounded metric and displacement derivatives; an additional independent
row may be redundant. An Eulerian enthalpy formulation should use the
regular limit.
For the manufactured radial displacement the exact advected enthalpy
\(H_\lambda(x,\theta)=H(x-\lambda f,\theta)\) has a root shift
\(\lambda f\), \(\delta H=-f H_{,x}\), and zero ordinary first variation
of Eulerian pressure at the unperturbed surface. The test solves this
root independently, retains the one-sided pressure scaling, and
measures the tangent identity \(H_{,\theta}+X'H_{,x}=0\).

## Numerical evidence

Five packets (BU0_401, BU4_201/401, BU8_201/401), three angles
(.42,.83,1.24), three azimuthal sectors, and three coordinate/secant
steps give 135 rows. The relative errors are Frobenius differences
divided by the norm of the explicit trace. The actual source surface
radius changes by at most \(4.40\times10^{-5}\) for BU4 and
\(8.35\times10^{-5}\) for BU8 between 201 and 401 meshes.
For BU8_401 at \(\theta=1.24\), \(X=.849372,\ X'=.455404\),
\(X''=.508194\) (radians are dimensionless).

| Step \(d\) | Direct \(q'\) relative | Direct \(K'\) relative | Direct gauge-related \(K'\) relative |
|---:|---:|---:|---:|
| .002 | 1.22e-8 | 1.99e-4 | 3.11e-4 |
| .001 | 3.05e-9 | 6.52e-5 | 1.02e-4 |
| .0005 | 7.64e-10 | 5.56e-6 | 9.18e-6 |

The maximum exact material-chart gauge jump in \(q',K'\) is
\(2.93\times10^{-16},6.01\times10^{-13}\); for finite direct secants,
the finest gauge-related \(K'\) jump is \(3.63\times10^{-6}\).
The pure gauge material result is exactly zero in these arrays;
its finest direct secant norm is below \(7.47\times10^{-7}\).

With \(\delta=4d\), the largest one-sided extrapolated relative
jumps in \(q,K,q',K'\) are as follows.

| Step \(d\) | \(q\) | \(K\) | \(q'\) | \(K'\) |
|---:|---:|---:|---:|---:|
| .002 | 3.59e-7 | 7.45e-5 | 2.62e-5 | 1.14e-3 |
| .001 | 4.99e-8 | 1.71e-5 | 6.51e-6 | 8.54e-4 |
| .0005 | 7.42e-9 | 2.94e-6 | 1.61e-6 | 1.95e-4 |

The nonuniform rate of convergence of the \(K'\) samples reflects
second derivatives of interpolated metric functions near the surface.
This is an empirical numerical consistency check on the input chart.

For BU8, dropping the normal-variation term changes the linearized
extrinsic curvature by 3.3–12.4% of its norm across the tested rows.
Approximating the background oblate surface as a locally constant
radius changes \(q'\) by 30.8–54.9% and \(K'\) by 17.9–63.8%.
Eulerian-only matching gives relative \(q'\) jumps 1.35–1.78 and
\(K'\) jumps 2.96–7.99. These comparisons show the quantitative
importance of the moving, gauge-related oblate junction rows.

At the finest step the maximum absolute root enthalpy is
\(6.15\times10^{-15}\), the tangent-identity residual is
\(2.72\times10^{-11}\), and the proper outward slope ranges from
−.24835 to −.10269 (inverse radius units). The predicted radial
quadratic pressure coefficient agrees within 0.577% at inward
offset .001; the advected root shift divided by its perturbation
amplitude parameter has absolute error below \(1.37\times10^{-10}\).
The actual Eulerian enthalpy perturbation at the surface is nonzero
(.00240–.01701) even though the first-order pressure there vanishes.
For an independent thermodynamic unknown the free-surface row thus
needs its regular physical-vacuum scaling.

## Replay

From repository root with NumPy, SciPy and original G22 packet pairs:
~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_global/surface
python3 "$d/oblate_junction.py" "$G22_PACKET_ROOT" "$RUN/surface.json"
cmp "$RUN/surface.json" "$d/results.json"
~~~

The geometry uses the existing G23 [strong-form and moving-boundary
derivation](../../G23_development/action/DERIVATION.md) and extends
the prior symbolic Schwarzschild worldtube equality to rotating,
oblate, packet-based metric jets and gauge-related charts. Center,
axis, the exact equator and the mass-shedding cusp are outside these
local sample locations. The unknown stellar trace amplitudes in a
global coupled eigensystem still require a regular basis and
independently assembled exterior tensor response.
