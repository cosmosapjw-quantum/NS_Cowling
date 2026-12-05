# Local Einstein–Euler quadratic blocks on rotating stars

The G22 BU0, BU4 and BU8 backgrounds are stationary axisymmetric,
uniformly rotating cold \(n=1\) polytropes. The original packet hashes are
checked by the predecessor G23 exterior loader. Use signature \((-+++)\),
coordinate \(x=\bar r/r_e\), \(t'=ct/r_e\) and harmonic
\(\exp(im\phi-iWt')\), \(W=\omega r_e/c\).
The dimensionless line element is divided by \(r_e^2\). Geometrized
energy density/pressure are multiplied by \(r_e^2\);
\(p=(K/r_e^2)n^2,\epsilon=n+p\), where \(n\) here denotes scaled rest-mass
density. The physical number density differs by a constant baryon mass.
All sample stencils lie strictly inside the surface; no derivative crosses
the vacuum transition.

## Operator construction

For ten symmetric metric variables \(h_{ab}\) and three spatial
displacement components \(\xi^i\) (representative \(\xi^0=0\)),
define \(H=h+\mathcal L_\xi g\) and \(P=g^{-1}+u u^T\).
The Lagrangian fractional rest-density variation is
\(d=-P^{ab}H_{ab}/2\), and
\[
 \delta\epsilon=(\epsilon+p)d-\xi^a\epsilon_{,a},\quad
 \delta p=2p d-\xi^ap_{,a},\quad
 \delta u^a=\tfrac12 u^a u^bu^c H_{bc}-(\mathcal L_\xi u)^a .
\]
Variation of \(G_{ab}-8\pi T_{ab}\) uses the coordinate connection and
its first derivatives, with \(\delta g^{-1}=-g^{-1}hg^{-1}\).
The Euler rows are the spatial components of the variation of
\(\nabla_a T^a{}_b\), including both connection terms. On an exact
background the unused energy component follows from baryon conservation
and the isentropic first law. On the numerical background its residual
is measured independently. The remaining rows equal the projected
spatial Euler equations on the constraint surface.

For the Lorenz correction set \(Z_b=g^{ac}(\nabla_a h_{cb}-
\frac12\nabla_b h_{ac})\). The reduced Einstein rows are
\(E_{ab}^{\rm red}=E_{ab}-\nabla_{(a}Z_{b)}
+\frac12 g_{ab}\nabla_c Z^c\).
Both unreduced and reduced blocks, plus four separate gauge rows, are
retained. Coordinate derivatives in \(t',\phi\) act analytically as
\(-iW,im\); fourth-order difference stencils approximate derivatives in
\(x,\theta\). The fluid conservation and gauge correction use nested
first derivatives. The column shape
\(s(x,\theta)=(1+0.3x+0.2x^2)\sin^2\theta\) times a field-specific factor
is held fixed. These columns constitute local operator applications,
rather than a complete global spectral trial basis.

For each sample evaluate at \(W=0,\pm1\) and interpolate the coefficients
\(A_0,A_1,A_2\) in the polynomial \(A(W)=A_0+WA_1+W^2 A_2\).
Reconstruction at the independent complex \(W=0.73+0.12i\) tests the
polynomial structure. The file provides all real and imaginary entries,
with row order ten upper-triangular Einstein components followed by
\(F_1,F_2,F_3\), column order ten upper-triangular metric components
followed by \(\xi^1,\xi^2,\xi^3\). The Lorenz matrix has four rows in
coordinate order. These coordinate-amplitude singular values are
specific to the local basis and scale.

## Independent checks

The nonlinear Einstein tensor is evaluated with perturbed metric jets
\(g\pm\lambda h\) and differentiated with \(\lambda=10^{-5}\).
For matter, use the finite material map \(y=X-\lambda\xi(X)\).
If \(J_0^a=\sqrt{-g_0}n_0u_0^a\), \(B=\partial y/\partial X\), the
transformed densitized current is \(J=\det(B)B^{-1}J_0(y)\).
Recover \(n_\lambda=\sqrt{-g_\lambda(J,J)}/\sqrt{-\det g_\lambda}\)
and \(u_\lambda=J/\sqrt{-g_\lambda(J,J)}\), then evaluate the nonlinear
stress. Symmetric secants in real and imaginary parts of the Fourier
jets compare with the independently coded Eulerian variation.
The metric first-variation secant uses the same coordinate metric jets
and checks linearization, not background derivative accuracy.

The pure coordinate perturbation \(h=\mathcal L_vg,\xi=-v\) has \(H=0\).
Let \(E_0=G[g]-8\pi T[g]\) be the finite numerical background defect.
Diffeomorphism covariance gives \(E'[h,\xi]=\mathcal L_v E_0\) even
when \(E_0\ne0\). Both terms are evaluated with finite derivatives,
testing how residual gauge cancellation depends on the equilibrium
accuracy. A similarly constructed matter conservation residual tests the
current and spatial derivatives.

Twenty patches (five background packets, two coordinate locations,
two spatial steps) give the following maxima.

| Quantity | Maximum |
|---|---:|
| Complex-frequency QEP reconstruction, relative | 3.30e-15 |
| Gravity secant error, norm scaled by max(1,norm) | 9.84e-9 |
| Material map secant error, same scaling | 2.00e-6 |
| Energy contraction \(u^bF_b\), scaled | 3.83e-7 |
| Lagrangian fractional density for pure coordinate change | 7.00e-17 |
| Pure-gauge Einstein defect, scaled | 5.80e-2 |
| Defect after subtracting \(\mathcal L_v E_0\), scaled | 4.53e-4 |

The last two rows isolate equilibrium error and stencil error. For
the BU8_401 patch \((.32,.65)\), halving the stencil from .025 to .0125
changes the raw gauge defect from .00876 to .00878, but reduces the
subtracted defect from \(2.50\times10^{-4}\) to \(1.95\times10^{-5}\).
The raw gauge defect therefore cannot serve as a pure metric-basis
convergence test on this equilibrium grid. Increasing the BU4 source
mesh from 201 to 401 lowers the corresponding fine raw defect from
.05791 to .01610. The spatial stencil still differentiates the
interpolator rather than an exact smooth Einstein solution.

All twenty unreduced local frequency-squared blocks have numerical rank
9 of 13 (threshold \(10^{-10}\) absolute on the stated scaling). All
Lorenz-reduced blocks have rank 13, smallest singular value across the
sample at least .00669. The four Lorenz constraints are at most linear
in frequency (quadratic block norm below \(2.0\times10^{-16}\)).
This is a local coordinate/basis diagnostic. A global assembled
gauge-fixed pencil still requires center/axis regularity, physical
moving-surface junctions, outgoing tensor matching, and gauge/physical
mode discrimination. No rapid full-GR pole count is inferred.

## Reproduce

From the repository root:
~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 artifacts/full_gr/G23_next/interior/linearized.py "$G22_PACKET_ROOT" /tmp/g23-interior.json
~~~
The packet pairs are in the original G22 local backup and their identities
in the tracked packet index. The parent G23 action derivation specifies
the moving boundary and field variables.
