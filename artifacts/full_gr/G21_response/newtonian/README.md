# Self-gravitating Newtonian control for the two G21 branches

For a cold, uniformly rotating Newtonian \(n=1\) polytrope, the dynamic gravitational potential lowers the cubic coefficient on both \(m=2\) axial-led branches. The smaller change for the secondary mode comes predominantly from its \(\ell=5\) mass perturbation. This calculation supplies two weak-field limits for a future finite-compactness Einstein–Euler calculation.

| \(m=2\) branch | \(\kappa_0\) | Frozen oscillatory potential \(b\) | Euler–Poisson \(b\) | Yoshida–Lee Table 1 \(b\) |
|---|---:|---:|---:|---:|
| Sectoral | .6666666664 | .45250245 | .39843477 | .39827 |
| Secondary | .5173374345 | .38799953 | .37959882 | .37950 |

The sign convention is \(\exp(im\phi-i\omega_{\rm in}t)\), \(\kappa=-\omega_{\rm co}/\Omega=\kappa_0+b\eta+O(\eta^2)\), \(\eta=\Omega^2R_0^3/(GM_0)\). The signed cubic frequency coefficient is \(-bR_0^3/(GM_0)\). The inputs use \(G=R_0=\rho_c=1\), \(M_0=4/\pi,\ K=2/\pi\). The equilibrium holds central enthalpy fixed and uses the [analytical rotating Lane–Emden solution through second order](../../G21_cubic/finite_spin/newtonian_limit.py). The dimensionless Newtonian leading roots are independent of the scale of a fixed-index polytrope, so moving to a fixed-mass sequence through the same spherical star preserves these cubic coefficients. Yoshida and Lee's Table 1 gives \((.66667,.39827)\) and \((.51734,.37950)\) for the two branches. Their cubic coefficients differ from the numerical Euler–Poisson results by 0.041% and 0.026% respectively. The tabulated cubic values enter only after the solve. [Yoshida & Lee, Eq. (32) and Table 1](https://doi.org/10.1086/308312)

## Poisson elimination

For an isentropic Newtonian barotrope write \(\delta\rho=-\nabla\cdot(\rho\boldsymbol{\xi})\) and \(\nabla^2\delta\Phi=4\pi G\delta\rho\), with the potential decaying at infinity. The density vanishes on the moving physical surface, hence the Eulerian density has no surface sheet. Along with the usual pressure energy \(\int (c_s^2/\rho)|\delta\rho|^2dV\), the restoring form contains the negative term \(\int\delta\rho^*\delta\Phi\,dV\). Let \(F_{ai}=\int\psi_a^*\delta\rho_i\,dV\) on the oblate star for material trial \(i\). Put \(L_{ab}=\int_{\mathbb R^3}\nabla\psi_a^*\cdot\nabla\psi_b\,dV\). Integrating the Poisson equation gives \(L\Phi=-4\pi GF\xi\). Eliminating \(\Phi\) contributes \(-4\pi G F^\dagger L^{-1}F\) to the restoring matrix. The sign of \(F\) cancels in this quadratic form.

We use the same azimuthal and reflection normalization in \(F,L\) and the fluid energy. The scalar trial fields are odd under equatorial reflection. Each interior basis function is \(x^\ell P_j^{(0,\ell+1/2)}(2x^2-1)\widehat Y_\ell^2(\mu)\), \(x=r/B,\ \int_0^1|\widehat Y_\ell^2|^2d\mu=1\), \(\ell=3,5,\ldots\). The sphere \(r=B\) encloses the oblate source. Beyond \(B\) we extend each trace by its exact decaying vacuum solution \((B/r)^{\ell+1}\). The exterior thus contributes \(B(\ell+1)\) times the outer product of basis traces to \(L_\ell\). The regular trial handles the center. Gravity acts on the Newtonian weak fluid equations and mass normalization of the [existing Galerkin solver](../../G21_cubic/finite_spin/inertial_ritz.py). All equilibrium and oscillatory self-gravity terms in this control are Newtonian.

To identify the secondary branch, we independently solve the spherical harmonic fluid pencil at central relativistic enthalpy \(10^{-4}\), then transport its displacement components along constant fractional radial coordinates for template overlap. The sectoral template is the known axial solid harmonic. Both are used to select by displacement overlap from all candidates at \(0.1<\kappa<1.1\). Across the three small spins in the quoted fit, both squared overlaps exceed .999998. Raw frequencies, runner-up overlaps, projected residuals, parameter scans and multipolar energies are in [results.json](results.json).

## Independent spherical sectoral integral

For the sectoral mode the leading scaled pressure-plus-potential response is \(U=r^3Y_3^2\), so the Eulerian enthalpy harmonic is \(\delta h=U-\delta\Phi\). With \(d\rho/dh=\pi/4\), the spherical Poisson equation reduces to \((\nabla^2+\pi^2)\delta\Phi=\pi^2 U\) in the star. For \(\ell=3\), the regular radial solution is \(\delta\Phi=r^\ell-Aj_\ell(\pi r)\) and the exterior is proportional to \(r^{-\ell-1}\). Their values and derivatives agree at \(r=1\) for \(A=(2\ell+1)/[\pi j_{\ell-1}(\pi)]\). The Robin residual is \(4.45\times10^{-16}\) in magnitude. In the Lindblom–Mendell–Owen solvability integral the compressibility term is thus multiplied by \(\int_0^1 r^5 A j_3(\pi r)\,dr/\int_0^1 r^8dr=1.3590423067\). Keeping the same equilibrium distortion term gives \(b=.6030914561-1.3590423067\times.1505894669=.3984339996\), within \(7.7\times10^{-7}\) of the 2D result. [Lindblom, Mendell & Owen, Eq. (4.11)](https://doi.org/10.1103/PhysRevD.60.064006)

## Numerical controls and multipoles

The quoted runs use degree-six flux-enriched fluid trials, a \(44\times44\) Gauss mesh, \(\ell_{\max}=11\), 12 radial potentials per harmonic and \(B=R_{\rm eq}\). The free intercept, slope and curvature use \(\eta=.0005,.001,.002\). Adding .004 and .008 shifts the sectoral and secondary Euler–Poisson slopes by \(7.3\times10^{-6}\) and \(1.5\times10^{-6}\). Degree-four plain trials and the finer fluid trial give small-spin slopes separated by less than \(8\times10^{-7}\) across the two branches. Moving the matching sphere to \(1.1R_{\rm eq}\) leaves a thin vacuum layer inside the potential basis domain. At this radius, changing from \((\ell_{\max},n_\Phi,q)=(7,8,48)\) to \((13,22,64)\) brings the two slopes within \(2.0\times10^{-6}\) of the \(B=R_{\rm eq}\) values. These are numerical sensitivity checks.

For gravity coupling \(\lambda\in[0,1]\) the unit-kinetic-norm pencil is \(K_p-\lambda K_g-\kappa D-\kappa^2 I\), where \(K_g=\sum_\ell K_{g,\ell}\) is positive semidefinite. At a simple normalized mode \(z\) its \(\ell\)-resolved derivative is \(-z^\dagger K_{g,\ell}z/[z^\dagger D z+2\kappa]\). Six-point Gauss integration in \(\lambda\) recovers the direct endpoint frequency shifts to \(2.0\times10^{-12}\) absolute over both modes and \(\eta=.0005,.002\). At .0005 the secondary mode's integrated contributions divided by \(\eta\) are \(-.00223943,-.00617021,-.00000060\) for \(\ell=3,5,7\), respectively. The sectoral shift comes almost entirely from \(\ell=3\) (\(-.05411547\)). These finite-spin differences approach the gravity-induced changes in \(b\) as \(\eta\) tends to zero. At finite compactness the metric dynamics and even the leading eigenfunctions change. The weak-field results determine neither absolute GR coefficient at \(C=.15,.165\).

## Replay

From the repository root, run the following with NumPy and SciPy.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=python_frontend PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G21_response/newtonian
python3 "$d/euler_poisson.py" --output /tmp/g21-euler-poisson.json
python3 "$d/euler_poisson.py" --verify --output /tmp/g21-euler-poisson.json
cmp /tmp/g21-euler-poisson.json "$d/results.json"
~~~
