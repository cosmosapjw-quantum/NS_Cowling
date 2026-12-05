# Monopole equilibrium baryon-flux contribution to G21 cubic shifts

We measure a distinct coefficient of the equilibrium baryon-volume term in the material-shell continuity row for the same G21 \(n=1\), \(p=K\rho_0^2,\epsilon=\rho_0+p\) models at spherical compactness \(C=.150,.165\), fixed central log-specific enthalpy and uniform rotation. In geometrized units \(\alpha=\Omega R_0/c,\ \eta=\alpha^2/C,\ \kappa=-\omega_{\rm co}/\Omega\). The radial label \(x\) is the nonrotating dimensionless areal radius attached to the corresponding log-enthalpy shell \(h_0(x)\) of the rotating star. This identification agrees with [the dipolar dragging experiment](../../G21_cubic/equilibria/README.md).

## Baryon measure on material shells

Let \(J^a=\rho_0 u^a\). The densitized temporal component is \(D=\rho_0\sqrt{-g}u^t=\rho_0\sqrt{\gamma}\Gamma\), with \(\gamma\) the spatial metric determinant and \(\Gamma=N u^t\). A spatial coordinate displacement in the specified material representative obeys \(\delta D=-\partial_i(D\xi^i)\) by pullback of the conserved current three-form. At leading inertial-mode order the spherical density constraint is \(\partial_i(D_0\xi^i)=0\). The variation of the equilibrium \(D\) contributes at the next even power of rotation, as does the dynamical density current.

Define the scalar monopole on an isobar by
\[
 A(x,\eta)=\frac{1}{4\pi R_0^3 x^2}\frac{dM_b(<h_0(x))}{dx},
 \qquad A_0=\rho_0e^{\Lambda_0}.
\]
The angular-integrated derivative is invariant under angular reparametrization of this isobar. The ratio admits a finite limiting profile at the zero-density surface. For the leading displacement amplitudes \(\xi^x\propto W_\ell Y_{\ell m}/x\) and polar tangential components proportional to \(V_\ell\nabla^A Y_{\ell m}/x^2\), the monopole part of the divergence has radial coefficient
\[
 (x A W_\ell)'-\ell(\ell+1) A V_\ell.
\]
Here primes mean \(d/dx\). In the spherical background LAF's Eq. (19) weight \((\epsilon+p)e^{\Phi+\Lambda}\) is proportional to \(A_0\) by the first integral \(h_0+\Phi=\mathrm{const}\) with \((\epsilon+p)/\rho_0=e^{h_0}\). The isolated perturbation adds \(x\,a'W_\ell\) to the row divided by \(A\), where \(a=\partial_\eta\log(A/A_0)|_0\). We evaluate the partial derivative with the leading spherical displacement basis and all other equations fixed. Other angular harmonics of the weight and rotation-induced changes of the displacement basis enter the complete problem. [Lockitch, Friedman and Andersson (2002), Eq. (19)](https://arxiv.org/pdf/gr-qc/0210102)

### Hartle derivative

Let \(u=m(r)/R_0,\ w=(\Omega-\omega_{\rm drag})/\Omega\), and \(m_0,p_0,\xi_0\) denote the G20 dimensionless Eulerian Hartle monopole coefficients per \(\alpha^2\). Here \(p_0\) multiplies the enthalpy perturbation and \(\xi_0=p_0/\Phi'_0\) is the outward shift of the isobar, since \(h'_0=-\Phi'_0\). The quadrupolar shift is \(\xi_2P_2\), which has zero direct angular integral. In the monopole displacement chart \(r/R_0=x+\alpha^2\xi_0\), the measure includes the displacement of the static volume \(\Lambda'_0\xi_0+2\xi_0/x\), the radial Jacobian \(\xi_0'\), the radial metric perturbation \(m_0/(x-2u)\) and the angularly integrated Lorentz factor \(x^2e^{-2\Phi_0}w^2/3\). Rest density is fixed on the specified enthalpy shell. Thus
\[
 a_{\rm H}(x)=C\left[\Lambda'_0\xi_0+\frac{m_0}{x-2u}+\frac{2\xi_0}{x}
             +\xi'_0+\frac{x^2e^{-2\Phi_0}w^2}{3}\right].
\]
The derivative \(\xi'_0\) is computed using \(p_0'\) from the Hartle equations and the derivative of the TOV factor
\(\Phi_0'=(u+4\pi x^3 R_0^2p)/(x(x-2u))\), with \(u'=4\pi x^2R_0^2\epsilon\).
See [Hartle and Thorne (1968), pp. 808–809](https://adsabs.harvard.edu/pdf/1968ApJ...153..807H).

The Eulerian expression is \(a_{\rm E}=C[m_0/(x-2u)+x^2e^{-2\Phi}w^2/3+(d\log\rho_0/dh)p_0]\). Integration by parts relates it to \(a_{\rm H}\); the boundary term is \(x^2\rho_0e^{\Lambda_0}\xi_0\) and vanishes at both center and zero-density surface. Both weighted integrals yield \(M_{b,\eta}/M_{b0}\). The [preceding independent ADM mass/angular momentum first-law check](../../G23_development/spin/README.md) supplies a third comparison.

### Finite rotation equilibrium measurement

Regenerate the 60 RNSID packets in the earlier G21 experiment. In RNS isotropic coordinates \(d\Sigma=e^{2a+\beta}\bar r^2\sin\theta\,d\bar r\,d\theta\,d\phi\) with \(\beta=(\gamma-\rho)/2\). At each \(x,\mu=\cos\theta\) find the radius of the enthalpy shell by the uniform-rotation first integral \(h=C_e-\nu-\log(1-v^2)/2\), \(v=(\Omega-\omega)\bar r\sqrt{1-\mu^2}e^{-\rho}\). Its radial derivative gives \(d\bar r/dx=h_0'(x)/h_{,\bar r}\). Using equatorial reflection and the triangular coordinate Jacobian gives
\[
 \frac{A_{\rm RNS}}{A_0}=
 \frac{\int_0^1e^{2a+\beta}(1-v^2)^{-1/2}
           (\bar r/R_0)^2(\partial_x\bar r/R_0)\,d\mu}
      {x^2e^{\Lambda_0(x)}}.
\]
RNS radii and \(R_0\) share the packet length unit. We fit a free-intercept quadratic regression in \(\eta\) of \(\log(A_{\rm RNS}/A_0)\), using an even Chebyshev profile in \(x^2\). We vary 401/201 meshes, polynomial degree 8/10, spin ceilings .017/.035, lower cut .00075, and 24/30 angular nodes. The radial sample covers .025 to .995; the full mass quadrature uses 60 separate Gauss nodes on \(0<x<1\).

| \(C\) | Hartle \(M_{b,\eta}/M_{b0}\) | RNS global slope (401, ceiling .035) | RNS profile relative L2 difference |
|---:|---:|---:|---:|
| .150 | .29277132 | .29299235 | .00113560 |
| .165 | .27383176 | .27402955 | .00119615 |

The Hartle shell and Eulerian integrals agree to \(4\times10^{-15}\) in the relative slope. The prior independent first-law coefficient also agrees. Integrating RNS shell measures reproduces the reported \(M_b\) within \(7.0\times10^{-5}\) relative on the 401 mesh and \(2.82\times10^{-4}\) on the 201 mesh. Shortening the fit window gives profile differences .000773 and .000838; 201 mesh with the larger window differs by .00361 and .00374. These differences quantify numerical sensitivities within the stated fits.

## Partial frequency response

We differentiate the existing G21 hybrid pencil changing only the continuity equation. Internally the coefficient is \((\epsilon+p)'/(\epsilon+p)+\Phi'+\Lambda'\); the correction adds \(\eta a'(x)\) to that term. The physical EOS, remaining Einstein and vorticity rows are kept fixed. The partial coefficient in
\[
 \kappa=\kappa_0+b\eta+O(\eta^2),\qquad
 \omega_{\rm co}=-\kappa_0\Omega-b\Omega^3R_0^3/(GM_0)+O(\Omega^5)
\]
is obtained by symmetric finite displacements and independently by the constrained linearized equation for \(\delta\kappa\).

| \(C\) | Branch | Hartle profile \(b\), tangent | RNS 401 profile \(b\), tangent |
|---:|---|---:|---:|
| .150 | sectoral | +.00226111 | +.00225870 |
| .150 | secondary | −.00346207 | −.00345978 |
| .165 | sectoral | +.00260516 | +.00260220 |
| .165 | secondary | −.00310956 | −.00310756 |

Finest dimensions are \(\ell_{\max}=14,n=16\) and symmetric step .0007. The two steps .002 and .0007, coarser basis (10,12), Hartle and three RNS fits and residuals are retained. Finest tangent/finite difference errors are below \(2.1\times10^{-6}\); the finest RNS401 and Hartle coefficients differ by at most \(3.0\times10^{-6}\). Off-collocation row residuals are less than \(10^{-5}\) at the fine basis. Coefficient overlaps exceed .9999998. An explicit control adds a constant to the log weight; this uniformly scales the baryon measure and leaves the normalized divergence and frequency unchanged.

The calculation determines a partial derivative in the stated operator partition and material-shell gauge. Its numerical success does not settle the global cubic correction: higher multipoles of the weight, dynamical density and metric perturbations, changes to Euler and Einstein rows, angular/radial mixing and the moving surface remain part of the coupled higher-order expansion. The total cubic coefficient and G21 acceptance are open.

## Replay

From repository root, supply the original G22 native archive and fresh run directory.

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_global/g21_link
e=artifacts/full_gr/G21_cubic/equilibria
mkdir -p "$RUN"
python3 "$e/build_fields.py" "$G22_ARCHIVE" "$RUN/generated" --index "$RUN/index.json"
cmp "$RUN/index.json" "$e/index.json"
python3 "$d/monopole_flux.py" "$RUN/generated/packets" "$RUN/monopole.json"
cmp "$RUN/monopole.json" "$d/results.json"
~~~

Archive SHA-256 d69a60e8982f0eb04badb6c10c18672a2418a9c02f26546719391ac794cae657. All per-model packet, manifest and raw-input identities are fixed by the prior committed index. No new input data or executables are required.
