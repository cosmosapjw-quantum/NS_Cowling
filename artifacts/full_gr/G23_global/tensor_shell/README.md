# Finite-domain coupled exterior tensor problem

This experiment assembles an actual spatial boundary-value problem from
the ten-component Lorenz tensor operator of
[the preceding local study](../../G23_next/tensor/README.md). It uses
the pinned G22 BU8 exterior, including dragging and nonspherical multipoles,
and independent analytic Kerr, Schwarzschild and flat controls. The
domain is the real meridional sector
\(1.3\le x=\bar r/r_e\le2.8,\ .45\le\theta\le1.2\), revolved in
\(\phi\), with \(m=2\), \(W=\omega r_e/c=1.15-.08i\) and harmonic
\(\exp(im\phi-iWt')\) in \(t'=ct/r_e\). This domain lies outside the
stellar surface and away from the coordinate axis. It has finite radial
and angular artificial boundaries with prescribed data. There is no
ECS, radiation boundary or stellar mode condition.

## Spatial equations and boundary rows

Write \(\psi_{ab}=\bar h_{ab}=h_{ab}-g_{ab}h/2\), with signature
\((-+++)\). In Ricci-flat vacuum the harmonic equation and constraint are
\[
 E^{\rm red}_{ab}=-\frac12(\nabla^c\nabla_c\psi_{ab}
                          +2R_{acbd}\psi^{cd})=0,\qquad
 Z_b=\nabla^a\psi_{ab}=0 .
\]
The full Einstein variation is the sum of the wave row,
\(\nabla_{(a}Z_{b)}-g_{ab}\nabla_c Z^c/2\), and an algebraic Ricci
correction (nonzero on the discretized approximate background).
The inherited local operator computes all these terms. Evaluate its
six spatial derivative blocks \((0,\partial_x,\partial_\theta,
\partial_x^2,\partial_x\partial_\theta,\partial_\theta^2)\) at every
collocation node. Apply second-order centered spatial differences in the
interior and one-sided second-order normal derivatives at faces. Time and
azimuthal derivatives are exact Fourier multipliers. The independent
symmetric tensor order is the upper-triangular pair order
\((00,01,02,03,11,12,13,22,23,33)\).
Row scaling uses the absolute sum of each sparse row before complex LU.
There are 2210, 8250 and 18130 unknowns for the three grids.

The flat reference is a circularly polarized transverse-traceless plane
wave along the Cartesian \(z\) axis. Pull back
\((dX+i\,dY)^2 e^{iWz}\) to spherical coordinates and remove its
\(e^{2i\phi}\) factor. Its spatial one-form amplitude is
\[
 d=\big(0,\sin\theta,x\cos\theta,ix\sin\theta\big),\qquad
 h=dd^T e^{iWx\cos\theta}.
\]
In curved geometry use the same coordinate amplitude for \(h\), and
trace reverse with the actual metric to construct boundary data. Test
two boundary prescriptions.

- Dirichlet: fix all ten components of \(\psi\) on every face.
- Mixed: prescribe the six tangential-tangential components of \(\psi\)
  on the radial and angular faces and impose all four \(Z_b=0\) rows
  instead of the four missing trace rows. The corners fix the full
  original trace. This prescription is a tested proposal, with the
  compatibility obstruction below.

For diagnostics, a separate fourth-order spatial stencil evaluates the
wave and original Einstein residuals at interior nodes at least two
grid spacings from the faces. Local tensors are transformed to the
Eulerian orthonormal frame. The aggregate interior defects are the square
root of the sum of squared residual norms divided by the sum of squared
field norms. \(Z\) has an additional inverse length dimension and the
Einstein rows two inverse length dimensions; the table reports both in
the \(r_e\) scale. The noncorner boundary gauge using the assembled
stencil is a separate absolute RMS. Three interior nodes of the inner
face report the covariant outward normal derivative of the sector,
\(-A^{-1}\nabla_x\psi\), transformed to that same frame. This is a
driven normal trace for the specified boundary data. An outgoing
Dirichlet-to-Neumann operator requires a further radiation condition.

## Results

| Input and BC | Grid | Flat analytic field error | Interior \(Z\) | Original Einstein residual | Independent wave residual |
|---|---:|---:|---:|---:|---:|
| flat Dirichlet | 16×12 | .001017 | .001246 | .004534 | .005383 |
| flat Dirichlet | 32×24 | .000230 | .000305 | .001339 | .001471 |
| flat Dirichlet | 48×36 | .000099 | .000135 | .000637 | .000675 |
| flat mixed | 16×12 | .045831 | .012194 | .083953 | .009367 |
| flat mixed | 32×24 | .007945 | .002089 | .023102 | .002681 |
| flat mixed | 48×36 | .003233 | .000849 | .013089 | .001469 |
| BU8 Dirichlet | 16×12 | — | .05430 | .16203 | .004936 |
| BU8 Dirichlet | 32×24 | — | .06207 | .18148 | .001366 |
| BU8 Dirichlet | 48×36 | — | .06475 | .19019 | .000647 |
| BU8 mixed | 16×12 | — | .12556 | .79034 | .07450 |
| BU8 mixed | 32×24 | — | .13059 | 1.48747 | .14821 |
| BU8 mixed | 48×36 | — | .12859 | 2.15340 | .21865 |

All linear algebra residuals are below \(7\times10^{-16}\). All
prescribed trace values are recovered to machine precision. In the
mixed BU8 calculation the assembled noncorner boundary \(\|Z\|\) RMS
is below \(4\times10^{-14}\), although the interior defect remains large.
Refining the grid shrinks the omitted boundary layers in the interior
diagnostic; the increase in the original Einstein defect can therefore
include the increasingly resolved corner layers.

The flat inner normal derivative agrees with the independent fourth-order
analytic-plane-wave derivative to a maximum relative error 0.001752 for
fine Dirichlet and .030055 for fine mixed conditions. On BU8 the normal
trace at three shared angular nodes changes by .00186 and .11529
respectively between 32×24 and 48×36 (packed-component Euclidean norm).
At 32×24 the mixed trace changes only .000306 between 201 and 401 source
meshes and \(5.18\times10^{-7}\) upon doubling the metric differentiation
step from .012 to .024. The analytic Kerr and Schwarzschild substitutions
change that tested mixed response by .01151 and .05941 respectively.
Those comparisons concern the numerically specified, incompatible
boundary problem.

## A necessary smooth corner trace compatibility

The metric is stationary and axisymmetric with a \(t\phi\) block and
diagonal meridional inverse components \(g^{xx},g^{\theta\theta}\). For
\(b=t,\phi\) at the corner between an \(x=\mathrm{const}\) face and a
\(\theta=\mathrm{const}\) face write
\[
 Z_b=g^{xx}\partial_x\psi_{xb}
       +g^{\theta\theta}\partial_\theta\psi_{\theta b}
       +g^{ac}_{t\phi}\partial_a\psi_{cb}
       -g^{ac}(\Gamma^d_{ac}\psi_{db}+\Gamma^d_{ab}\psi_{cd}).
\]
The first derivative is tangential along the angular face, where both
\(x,b\) components belong to the prescribed tangential trace. The second
is tangential along the radial face, where both \(\theta,b\) components
are also prescribed. Fourier derivatives are determined by the value at
the corner. The last terms depend only on the fixed full corner value.
Consequently a \(C^1\) tensor satisfying both face prescriptions and
\(Z=0\) must obey the two indicated corner constraints on the prescribed
trace and its tangential derivatives. Additional compatibility conditions
may be required.

The corner script evaluates this fixed pair using the inherited fourth-order
metric/field stencils, independently of the global discrete solution.
In the Eulerian frame the \(t,\phi\) projection spans the same two-plane.
At spatial stencil .006 the relative forced corner \(Z\) ranges over:

| Exterior | Minimum | Maximum |
|---|---:|---:|
| flat | \(2.83\times10^{-9}\) | \(8.36\times10^{-9}\) |
| BU8 | \(7.78\times10^{-4}\) | \(6.71\times10^{-3}\) |
| matched Kerr | \(7.71\times10^{-4}\) | \(6.31\times10^{-3}\) |
| matched Schwarzschild | \(1.06\times10^{-4}\) | \(2.15\times10^{-3}\) |

Flat values decrease with the fourth-order stencil. The curved values
persist. Thus the prescribed curved traces are numerically incompatible
with smooth satisfaction of the two Lorenz corner conditions. Exact
pointwise satisfaction of the discrete noncorner gauge rows cannot cure
this. The nonzero necessary condition explains why a smooth convergent
solution of this specific mixed problem cannot be assumed. Physically
compatible mixed boundary data remain to be studied.

## Residual-gauge vector control

To construct correlated boundary data independently, solve the covector
wave equation
\[
 Q_a(v)=\nabla^b\nabla_bv_a+R_a{}^b v_b=0,
 \quad
 h_{ab}=2\nabla_{(a}v_{b)},\quad
 \psi_{ab}=h_{ab}-g_{ab}\nabla_cv^c.
\]
The curvature commutator gives \(Z_a[\psi]=Q_a(v)\). On exact vacuum
the pure coordinate perturbation also satisfies the unreduced
Einstein variation, so it satisfies the reduced tensor equation. On an
approximate vacuum metric the residual Einstein and Ricci defects are
kept. The vector boundary data are the pullback of
\((X+iY)(dX+i dY)e^{iWz}\) (flat exact vector wave). Generate the tensor
boundary trace from the solved vector by the covariant derivative. Solve
the independent ten-field tensor system with that Dirichlet trace.
Only boundary values are transferred; the tensor interior is independently
obtained.

| Background | Grid | Tensor difference vs vector-generated field | Interior \(Z\) | Original Einstein residual |
|---|---:|---:|---:|---:|
| flat | 16×12 | .006259 | .009470 | .026479 |
| flat | 32×24 | .001787 | .002967 | .010679 |
| flat | 48×36 | .000838 | .001468 | .006481 |
| BU8 | 16×12 | .006635 | .009395 | .022322 |
| BU8 | 32×24 | .001871 | .003011 | .009445 |
| BU8 | 48×36 | .000877 | .001545 | .006430 |

The finest flat vector agrees with its analytic value to \(9.00\times
10^{-5}\), and the independently solved flat tensor agrees with the
analytic gauge tensor to \(5.80\times10^{-4}\). For both backgrounds,
the independently recovered field, interior gauge and Einstein residual
decrease with refinement. The finite-difference vector derivative
used to construct the boundary trace has finite error; the BU8 absolute
boundary gauge RMS is still .0854 at the finest grid. These computations
support the limiting gauge-compatible construction and supply an explicit
nontrivial residual pure-gauge field. Even a wave solution satisfying
the Lorenz condition in the continuum needs a gauge quotient or another
physical invariant to qualify a radiative mode.

## Replay

The original packet identities are checked on load against
G22's tracked packet index. Only archived BU8_201 and BU8_401 packet and
manifest pairs are needed. All calculations use a single BLAS thread.
From the repository root, with fresh scratch directory RUN:

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_global/tensor_shell
python3 "$d/shell.py" "$G22_PACKET_ROOT" "$RUN/results.json"
python3 "$d/corners.py" "$G22_PACKET_ROOT" "$RUN/corners.json"
python3 "$d/gauge_response.py" "$G22_PACKET_ROOT" "$RUN/gauge_response.json"
for file in results corners gauge_response; do cmp "$d/$file.json" "$RUN/$file.json"; done
~~~

The new evidence concerns global coupling within a finite exterior sector,
its tested boundary incompatibility, and a residual gauge control.
A regular angular completion, coupled interface matching, a qualified
outgoing tensor boundary condition and global residual gauge
identification remain necessary for a physical stellar pole.
