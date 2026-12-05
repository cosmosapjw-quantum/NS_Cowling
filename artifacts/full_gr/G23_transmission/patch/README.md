# Fluid–vacuum transmission across the BU8 oblate surface

Use the original G22 BU0 and BU8 401-point packets and the convention
\(\exp(im\phi-iWt')\), \(t'=ct/r_e\), \(W=\omega r_e/c\).
The isotropic radius \(x\) is divided by \(r_e\) and the line element by
\(r_e^2\). Write \(y=x-X(\theta)\), where \(X\) is the first zero of
the reconstructed log enthalpy. The interior strip \(y\in[-.18,0]\)
and exterior strip \(y\in[0,.20]\) share \(\theta\in[.62,1.13]\).
BU0 controls the spherical limit. BU8's surface ranges from
\(x=.656\) to \(x=.802\) on this angular sector.

## Material and surface rows

For the cold fluid \(p=K n^2,\ \epsilon=n+p\), write
\(w=\epsilon+p\), \(H=\ln(1+2Kn)\),
\(\chi=dp/d\epsilon=1-e^{-H}\).
The exact barotropic spatial Euler equation is
\[
 a_b+P_b{}^aH_{,a}=0,\qquad P_b{}^a=\delta_b{}^a+u_bu^a .
\]
Variation before multiplication by \(w\) gives the regular first
variation \(L_b=\delta a_b+\delta P_b{}^a H_{,a}
+P_b{}^a(\delta H)_{,a}\).
With the material compression \(D=\Delta n/n\),
\(\delta H=\chi D-\xi^aH_{,a}\). Its gradient includes both
\(\chi_{,a}D\) and \(\chi D_{,a}\). The acceleration uses the same
metric connection variation as the Einstein row and the displacement
formula for \(\delta u^a\). These are product derivatives of the
supplied metric, background fluid and perturbation jets. The code
uses the smooth signed enthalpy extension to take derivatives of the
interior EOS at the interface. The exterior wave rows set \(n,p\) and
their derivatives identically to zero.

For exact equilibrium the conserved spatial variation divided by \(w\)
agrees with \(L_b\) once baryon and energy identities hold. The numerical
comparison executes both forms at five interior offsets up to \(y=-.001\),
on two actual backgrounds. The regular expression remains finite at
\(H=0\), where \(\Delta H=\chi D=0\) for bounded compression and the
rescaled conservative diagnostic has its singular division.
[Physical vacuum and junction rank](../junction/README.md)

## Mapped bulk and interface

Each fluid node has 10 metric and 3 displacement components. Each
exterior node has ten metric components. The existing Lorenz-reduced
strong rows are evaluated on all six spatial derivative jets, with
\(\partial_\theta|_x=\partial_\theta|_y-X'\partial_y\).
The second angular derivative is
\(\partial_{\theta\theta}|_y-2X'\partial_{y\theta}
+(X')^2\partial_{yy}-X''\partial_y\).
Central second-order stencils discretize the two strips. The finite
surface rows at each interior angular point are

- shared-chart continuity of all 10 metric amplitudes,
- continuity of all 10 \(\partial_y h\) amplitudes with one-sided
  radial stencils,
- three interior Euler limit rows \(L_i\), using one-sided derivatives.

The two metric conditions imply continuity of tangential derivatives
for smooth traces. When the material displacement is shared as a
surface embedding, they suffice to match the induced metric and
extrinsic curvature. This study subsequently evaluates the projected
Darmois jumps on recovered fields using the independent ADM formula.
The shared-chart conditions impose stronger gauge restrictions than
the 12 invariant geometric conditions. The open finite faces retain
Dirichlet values of the manufactured field. Consequently the tested
boundary conditions define this driven finite problem.

The source is the continuous strong operator applied to explicit
analytic jets of a 13-component trigonometric perturbation.
For one interior point per run, an independent direct stencil of
the sampled perturbation checks the assembled matrix row. The
linear solve uses sparse LU. Two additional right-hand sides test
coupling through the same factorization. One drives the exterior
\(h_{tt}\) boundary with an angular sine-squared profile. The other
drives the interior radial Euler row on the middle layer. Coordinate
component RMS outputs measure their propagation into the other
region. The drive of a single layer has a grid-dependent support and
is a coupling diagnostic, so its amplitude cannot be interpreted
as a converged continuum source transfer coefficient.

## Findings and limits

At \(m=2,\ W=.73+.5i\), the 5, 9 and 13 point grid on each side
has 575, 1863 and 3887 total degrees of freedom. The manufactured
field errors and the exact-sample residual fall with refinement
on both stars. At the final BU8 grid the two metric errors are
about \(2.93\times10^{-5}\) and \(1.84\times10^{-5}\), and the
fluid error is \(7.57\times10^{-4}\).
The raw JSON preserves the matrix residuals, physical and coordinate
trace jumps, two-way response, and regular Euler comparison.
Metric and fluid errors are separately normalized by the coordinate
component norms of the respective analytic field.

The assembly verifies a two-region, nonaxisymmetric, finite-domain
transmission calculation. The coupled whole-star problem still
requires center/axis regularity, a physical outgoing tensor map,
compatible gauge data, and a separate genuine eigenmode calculation.

## Replay

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_transmission/patch
python3 "$d/transmit.py" "$G22_PACKET_ROOT" "$RUN/transmission.json"
cmp "$RUN/transmission.json" "$d/results.json"
~~~
