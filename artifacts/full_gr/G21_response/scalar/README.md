# Density-induced polar gravity in the cubic solvability integral

At order \(\Omega^2\) the leading hybrid displacement drives a chemical-potential perturbation \(F=\delta(\alpha h)\) in the scalar sector. We compute the change in its static density compliance when the density perturbation sources the conformal factor and lapse. The rotating momentum, extrinsic-curvature, transverse spatial metric and moving-worldtube sources require their own perturbations. We use isotropic coordinates and maximal slicing for this partition, with spherical, asymptotically flat background. Density alone sources the two scalar metric equations here. The leading inertial eigenpair can include its full near-zone current response. [Conformal Hamiltonian and lapse equations](https://doi.org/10.1051/0004-6361/201015945) · [Leading hybrid equations and canonical norm](https://arxiv.org/abs/gr-qc/0210102v1)

Write \(G=c=R_0=1\) in the calculation, with physical frequency units restored by \(c/R_0\). In \(p=K n^2,\ e=n+p\), \(n\) is rest-mass density, \(h=1+2Kn\) is specific enthalpy and \(h'=2K\). Set \(Z=\alpha\psi,\ D=\psi^6 n\), so \(D\,d^3x_\mathrm{flat}\) is baryon rest mass on the static slice. At \(K_{ij}=0\) the two scalar equations are
\[
 \Delta\psi=-2\pi\psi^5e,\qquad
 \Delta Z=2\pi Z\psi^4(e+6p).
\]
Prescribing \(F\) gives \(\delta n=F/(\alpha h')+h\,\delta\psi/(\psi h')-h\,\delta Z/(Z h')\). We substitute this expression into the differentials of both equations and solve simultaneously for \(\delta\psi,\delta Z\). Their exterior \(s^{-\ell-1}\) behavior gives exact Robin conditions at the surface in isotropic radius \(s\). Regularity fixes the behavior \(s^\ell\) at the center. The background density and pressure vanish at the unperturbed surface. Each scalar and its radial derivative match across it even when the interior Eulerian \(\delta n\) has a finite surface limit. Baryon density then responds through \(\delta D=\psi^6\delta n+6\psi^5n\delta\psi\). The local fixed-metric map is \(\mathcal C_0 F=\psi^6 F/(\alpha h')\), the solved map is denoted \(\mathcal C_\mathrm{s}\).

The reciprocity of this map follows from the time-symmetric constrained ADM energy. At prescribed \(D\), the differentiated constraint is
\[
 [-\Delta+2\pi\psi^4(e+6p)]\delta\psi=2\pi(h/\psi)\delta D .
\]
The homogeneous adjoint solution with unit limit at infinity is \(Z\). Green's identity and the asymptotic mass of \(\psi\) give \(\delta M=\int\alpha h\,\delta D\,d^3x_\mathrm{flat}\). Thus the linear map from \(\delta D\) to \(F\) is its Hessian and its inverse on the solved harmonics is symmetric. We test reciprocity separately for each harmonic with a second independent radial forcing.

## Forcing and mode normalization

The leading azimuthal Euler equation in the corotating chart gives \(mF=\sigma(\delta q_\phi+\xi^a\partial_a q_\phi)\), \(\sigma=-\kappa_0\Omega,\ q_\mu=h u_\mu\), when isolating the chemical-potential source. In the full problem the time component of momentum also carries velocity and metric cross terms. Here we use the leading **effective** scalar force from this equation as the prescribed pressure multiplier of the density-only system. In spherical areal radius \(r\), \(q_\phi/\Omega=(h/\alpha)r^2 w\sin^2\theta\), \(w=(\Omega-\omega_\mathrm{drag})/\Omega\). Write \(\xi^\phi=i f\). The azimuthal covariant momentum per unit \(\sigma\) is \((h/\alpha)r^2\sin^2\theta\,f_\mathrm{can}\). Its axial part uses \(U_\ell+h_\ell\) in the GR pencil and \(U_\ell\) in Cowling. The polar part is the same in both. The displacement in the Lie derivative of background \(q_\phi\) is the fluid displacement. An independent meridional Euler component checks \(\partial_\theta F\) after decomposing \(F\) into spherical harmonics.

Let \(M_\xi\) be the positive kinetic quadratic form on this mode, normalized with the same angular convention as \(F\). In full leading GR the bare inertia has the axial correction \(\ell(\ell+1)U_\ell h_\ell\) and the polar radial correction \(-4r(\Phi'+\Lambda')W_\ell^2/[\ell(\ell+1)]\) under the spherical weight \((e+p)e^{\Lambda-\Phi}dr\). In a mixed displacement–pressure action the compliance term is \(-\langle F,\mathcal C F\rangle\). On the solenoidal leading branch the diagonal rotational pencil has derivative \(-\kappa_0\Omega^2 M_\xi\) with respect to \(\kappa\). The change of compliance enters once at order \(\Omega^4\). It gives
\[
 \Delta b_\mathrm{s}=-\frac{C}{\kappa_0 M_\xi}
 \left\langle \frac{F}{\Omega^2},(\mathcal C_\mathrm{s}-\mathcal C_0)
                         \frac{F}{\Omega^2}\right\rangle,\quad
 \eta=\Omega^2 R_0^3/(GM_0).
\]
The same expression with \(\mathcal C_0\) gives the local pressure contribution. The sign uses \(\exp(im\phi-i\omega_\mathrm{in}t)\) and \(\kappa=-\omega_\mathrm{co}/\Omega\).

| \(C\) | Leading reference | \(b\) from local pressure, sectoral / secondary | Extra density-induced metric response, sectoral / secondary |
|---:|---|---:|---:|
| .150 | Cowling | −.086267 / −.036488 | −.022103 / −.004766 |
| .150 | GR | −.101241 / −.040076 | −.027849 / −.004610 |
| .165 | Cowling | −.079054 / −.033485 | −.019141 / −.004382 |
| .165 | GR | −.094731 / −.037231 | −.025013 / −.004226 |

These are driven scalar responses with the indicated mode, gauge and fixed sources. At finite compactness a full polar spacetime solution couples momentum, spatial curvature and stresses. The displayed terms alone give no error estimate for the total GR eigenfrequency.

We integrate the areal-to-isotropic coordinate map from the exact Schwarzschild surface and use regular Jacobi trial functions in \(s^2\). Increasing \((\ell_\mathrm{max},n_\mathrm{mode},n_\mathrm{scalar},n_\mathrm{quad})=(12,14,10,48)\) to \((16,17,16,72)\) changes the finite-\(C\) metric responses by at most \(1.3\times10^{-6}\). The independent angular Euler residual in the fine GR runs is below \(8.1\times10^{-5}\), measured relative to the weighted norm of the force derivative. Weighted reciprocity defects are below \(10^{-14}\). At \(C=.0002998,.0001000\), a two-point linear extrapolation of the extra response to \(C=0\) gives −.05406799 (sectoral) and −.00840079 (secondary). Direct self-gravitating Euler–Poisson and fixed-metric mode solves on deformed Newtonian stars recover both differences within \(2\times10^{-6}\). This tests the pressure multiplier, susceptibility, sign and frequency conversion independently. [Newtonian calculations](../newtonian/README.md)

Run at the repository root with NumPy and SciPy.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=python_frontend
python3 artifacts/full_gr/G21_response/scalar/compliance.py /tmp/g21-scalar.json
cmp /tmp/g21-scalar.json artifacts/full_gr/G21_response/scalar/results.json
~~~
