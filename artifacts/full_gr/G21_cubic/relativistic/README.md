# Dynamical axial vacuum matching at cubic spin order

We evaluate the frequency dependence of the exterior Einstein perturbation
at a spherical matching surface and propagate it through the leading G21
GR hybrid eigenproblem. Coordinates are areal radius \(x=r/R\) and
\(x^0=ct\), in the spherical Regge–Wheeler gauge. The inertial-frame phase is
\(\exp(im\phi-i\omega_{\rm in}t)\). Write
\[
z=(\omega_{\rm in}R/c)^2,\quad f=1-2C/x,\quad
\eta=\Omega^2R^3/(GM),\quad
\kappa=-\omega_{\rm co}/\Omega=\kappa_0+b\eta+O(\eta^2).
\]
Here \(C=GM/(Rc^2)\), evaluated on the spherical model. This defines a
partial coefficient with all interior rows, background multipoles, radius
and other exterior couplings held fixed. In the full problem rotating
interior and exterior terms of orders \(\omega\Omega,\Omega^2\), polar
constraints/dynamics and surface terms enter at the same order. The full
coefficient and its sign cannot be inferred from this contribution alone.

## Exterior derivative

The homogeneous odd-parity Schwarzschild equation for its master field is
\[
(f Z')'+[z/f-L/x^2+6C/x^3]Z=0,\qquad L=\ell(\ell+1).
\]
The static exterior selected by decay is
\[
 Z_0(x)=x^{-\ell}\,
 \frac{{}_2F_1(\ell-1,\ell+3;2\ell+2;2C/x)}
      {{}_2F_1(\ell-1,\ell+3;2\ell+2;2C)} .
\]
The radial derivative of the Wronskian \(f(Z_0\partial_z Z'-
Z'_0\partial_z Z)\) at \(z=0\) equals \(-Z_0^2/f\).
Its limit at infinity vanishes on the conservative low-frequency branch
for \(\ell\ge2\): the \(z\) correction grows relative to \(Z_0\) as
\(x^2\), whereas the Wronskian decays as \(x^{1-2\ell}\).
Equivalently the identity follows on the decaying imaginary-frequency axis
and by taking the real threshold limit. It gives the normalized surface
derivative \(\partial_z u=\int_1^\infty Z_0^2/f\,dx\) for \(u=f Z'/Z\) at \(x=1\).
The metric quantity in the interior matching row is
\(h_t\propto f(x Z)'\), with the constant frequency normalization canceling
from its logarithmic derivative. At the surface,
\[
 D(z) = (xh_t'/h_t)_1=\frac{L-4C-z/f+2u}{f+u},\qquad
 D_z(0)=\frac{(2-D(0))\partial_z u-1/f}{f+u}.
\]
The code verifies \(D(0)\) against the independently implemented static
hypergeometric LFA boundary row for every retained harmonic. In flat space
the exact derivative is \((\ell-3)/[(\ell-1)(2\ell-1)]\). For finite
compactness we also integrate the full outgoing master equation inward
from a complex-scaled exterior ray. This second calculation differentiates
the finite-frequency admittance; its agreement tests the branch, sign,
radius scaling and metric reconstruction. Two ray angles, three frequencies
\(\omega_{\rm in} R/c=.04,.02,.01\), and \(\ell=2,4,6\) give maximum
Richardson-extrapolated absolute deviations of \(3.45\times10^{-8}\)
from the integral derivative. The imaginary part on the ray is retained
in the JSON. Damping enters at a higher order for these harmonics.

Use \(dz/d\eta=C(m-\kappa_0)^2\) in each homogeneous Robin row. The
algebraic kernel handles the changed row before the vorticity residual is
minimized. At fixed \(\kappa\) all free radial coefficients are fitted, then
the exact first derivative of the minimized squared overdetermined residual
in \(\kappa\) is brought to zero. Signed changes to the boundary coefficient
with steps \(\pm0.04,\pm0.02,\pm0.01\) isolate its derivative (negative
steps are a differentiation device). Leading branch profiles were tracked
with the signed fluid cosine. At the finest discretization the sum of the
separately perturbed harmonic responses agrees with the simultaneous change
to within \(1.6\times10^{-11}\) in \(b\). Angular/radial refinements and
per-harmonic results are in the raw calculation.

| \(C\) | Branch | \(b_{\rm ext}\), \(\ell_{\max}=10\) | \(\ell_{\max}=12\) | \(\ell_{\max}=14\) |
|---:|---|---:|---:|---:|
| .150 | sectoral | −0.0001294835 | −0.0001294923 | −0.0001294827 |
| .150 | secondary | +0.00000284644 | +0.00000284642 | +0.00000284657 |
| .165 | sectoral | −0.0001261390 | −0.0001261651 | −0.0001261390 |
| .165 | secondary | +0.00000352434 | +0.00000352461 | +0.00000352479 |

The secondary mode responds predominantly through its \(\ell=4\) boundary
value, while the sectoral branch responds predominantly through \(\ell=2\).
Even at the largest locked \(\eta=.008\), the sectoral exterior effect changes
\(\kappa\) by only about \(10^{-6}\); the shift has the dimensions of angular
frequency after multiplication by \(-\Omega\). In particular it vanishes in
the limit in which the leading-order LFA discrepancy is measured. The
[project's axial derivation](../../../../theory/fullgr/axial.md) gives the
master-to-metric reconstruction and conventions. The underlying stellar
near-zone equations and outgoing formalism are in
[Lockitch, Friedman and Andersson](https://arxiv.org/abs/gr-qc/0210102).

## A full-GR dynamical datum for the same EOS family

Yu and Melatos simulate the \(n=1\) polytropic BU6 star in nonlinear full
GR, at one equilibrium spin and multiple oscillation amplitudes. We solved
the G21 leading sectoral eigenproblem on its corresponding *nonrotating*
BU0 background at the same central rest density
(\(K=100,\rho_c=0.00128\) in \(G=c=M_\odot=1\) units). This gives
\(C_0=0.1460687\), \(R_0=14.15437\,{\rm km}\), \(\kappa_0=0.5929152\).
The published BU6 spin \(\Omega=0.02452\) gives \(\eta=0.37820\);
the rotating star's own reported compactness \(0.1392\) differs from
the reference \(C_0\). Using the rounded 792 Hz spin and 1012, 1013 and
1014 Hz intercepts from the authors' amplitude fits over different time
intervals gives \((\kappa_{\rm BU6}-\kappa_0)/\eta=0.342,0.339,0.335\).
These three estimates refer to the same spin. The paper reports a 35 Hz
full-record Fourier spacing and time-dependent differential rotation.
They supply a finite-spin comparison for this polytrope. Distinct
zero-spin slopes \(b\) are compatible even with an exact single finite
datum \(s=(\kappa(\eta_*)-\kappa_0)/\eta_*\): the curves
\(\kappa_0+b\eta+(s-b)\eta^2/\eta_*\) pass through both points.
No bound on the quartic-in-spin remainder is available from those
measurements. [Yu and Melatos, Table 1, §§3.1 and 4.1](https://arxiv.org/abs/2610.29259)

## Replay

From the repository root, run

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=python_frontend python3 artifacts/full_gr/G21_cubic/relativistic/exterior_response.py
```

The script computes all slopes and comparisons without external binaries
or network access. The frozen values from the BU6 paper and the exact PDF
digest are recorded beside the resulting comparison. The sampled outgoing
solver is used solely to validate the derivative and does not solve for
radiative growth of the stellar inertial modes.
