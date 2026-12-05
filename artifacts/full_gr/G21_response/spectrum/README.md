# The G21 hybrid spectrum on the conserved-current space

For the \(n=1\) isentropic polytrope at \(C=.165\), a symmetric weak Einstein–Euler eigenproblem gives \(\kappa=.4226486635\) for the \(m=2\) secondary hybrid. The source preprint gives .4206. The weak calculation constructs the circulation two-form and solves a symmetric metric constraint. The primary sequence reuses the G21 TOV and frame-dragging backgrounds. A second integration solves both directly in radius. The earlier [strong-form calculation](../../repair_after_g26/g21/RESULT.md) projects two derivatives of the vorticity equation on spherical harmonics and samples the resulting radial residuals. The two discretizations agree to \(8.5\times10^{-8}\) on this branch. [LFA v1, Eqs. (5), (18)–(22), (27)–(34), Fig. 7 and Table IV](https://arxiv.org/abs/gr-qc/0210102v1)

## Variational problem

Use units \(G=c=R_0=1\) for the operator and dimensionless \(x=r/R_0\). The physical compactness is \(GM_0/(R_0c^2)\). The spherical metric has signature \((-+++)\), radial metric \(e^{2\Lambda}\), lapse \(e^\Phi\). Set \(w=(\Omega-\omega_{\rm drag})/\Omega\), \(\mathcal H=(\epsilon+p)R_0^2\) in geometric units and \(A=\mathcal H e^{\Lambda-\Phi}\). Use positive uniform rotation, \(e^{im\phi-i\omega_{\rm in}t}\) and \(\kappa=-\omega_{\rm co}/\Omega\). This is a leading-real-frequency near-zone eigenproblem for a barotrope.

For each polar harmonic choose \(W_\ell=x^\ell(1-x^2)P(x^2)\), and determine \(V_\ell\) **in the trial function** from the baryon identity
\[
 \ell(\ell+1)V_\ell=x W'_\ell+
 \big[1+x(\Lambda'-\Phi'/c_s^2)\big] W_\ell .
\]
Here \(c_s^2=dp/d\epsilon\), and the first integral gives \(n_b'/n_b=-\Phi'/c_s^2\). The surface limit of the product is regular. For axial harmonics choose \(U_\ell=x^{\ell+1}P(x^2)\). These bases implement center parity and surface \(W_\ell(1)=0\). Let \(Y_\ell(\theta)\) be the real polar part of a scalar harmonic, normalized to \(\int_{-1}^1Y_\ell^2d\mu=1\), \(\mu=\cos\theta\). Fix the phase convention by
\[
 R=x\xi^x=\sum W_\ell Y_\ell,\quad
 T=x^2\xi^\theta=\sum\big(V_\ell Y_{\ell,\theta}+mU_\ell Y_\ell/\sin\theta\big),\quad
 F=x^2\xi^\phi/i=\sum\big(mV_\ell Y_\ell/\sin^2\theta+U_\ell Y_{\ell,\theta}/\sin\theta\big).
\]
All three amplitudes have a common arbitrary displacement normalization. The \(\phi\)-integration supplies a common positive factor.

In material form the Euler equation is conservation of canonical vorticity, \(u\lrcorner\,d(h u)=0\), with specific enthalpy \(h\) and constant Bernoulli factor \(h/u^t\). Divide by this constant and by the rotation frequency. At leading order the normalized circulation potential is \(P=(u^t)^2 g_{\phi\phi}w=x^2 e^{-2\Phi}w\sin^2\theta\). A pressure gradient pairs to zero with every displacement of vanishing baryon divergence by integration by parts and the regular endpoints. The surviving gyroscopic pairing comes from the two components of \(\xi\lrcorner\,d(Pd\phi)\). In the real amplitudes its symmetric form is
\[
 \begin{split}
 J_i&=e^{2\Phi}\big[(P_{,x}/x)R_i+(P_{,\theta}/x^2)T_i\big],\\
 K_{ij}&=\int_0^1 dx \int_{-1}^1 d\mu\, A\big(J_i F_j+F_i J_j\big).
 \end{split}
\]
The bare fluid inertia integrates \(A(e^{2\Lambda}R_iR_j+T_iT_j+\sin^2\theta F_iF_j)\). This representation uses angular quadrature directly.

For \(\lambda_\ell=\ell(\ell+1)\), elimination of the polar \(H_{1\ell}\) constraint adds the radial bilinear \(-\int 4A x(\Phi'+\Lambda')W_iW_j/\lambda_\ell\, dx\). The stationary axial metric amplitude \(h_\ell\) solves
\[
 -(j h_\ell')'+j V_\ell^{(h)}h_\ell=-16\pi A U_\ell,\qquad j=e^{-\Lambda-\Phi},\qquad
 V_\ell^{(h)}=\frac{(\lambda_\ell-2)e^{2\Lambda}+2}{x^2}
                     +\frac{2(\Phi'+\Lambda')}{x}.
\]
The identity \(j(\Phi'+\Lambda')/x=4\pi A\) follows from the TOV equations. The regular interior metric matches \(x^{-\ell}{}_2F_1(\ell-1,\ell+2;2\ell+2;2C/x)\) at \(x=1\). If \(d_\ell\) is this exterior log derivative, the weak stiffness includes \(-d_\ell h_i(1) h_j(1)\) since \(j(1)=1\). In an energy-orthonormal metric basis \(q_a\) the additional inertia is the negative semidefinite matrix \(-16\pi\lambda_\ell S^\mathsf TS\), \(S_{ai}=\int A q_a U_i dx\). All fluid and metric blocks are then included in \(K v=\kappa M v\). The smallest eigenvalue of \(M\), measured in the bare-fluid orthonormal basis at cutoff 18, is .87194 at \(C=.165\).

As a separate control, set the polytropic length scale by \(K=1\), solve the TOV equations for the mass and log enthalpy in radius using DOP853, and stop at the zero of the enthalpy. TOV gives \(g=\Phi'=(m/r^2+4\pi r p)/(1-2m/r)\) and \(a=\Phi'+\Lambda'=4\pi r(\epsilon+p)/(1-2m/r)\). Simultaneously integrate \(w''=(a-4/r)w'+4aw/r\), starting with the regular center expansions. Matching to \(w_{\rm ext}=1-2I/r^3\) fixes the normalization \(w(R)+Rw'(R)/3=1\). Root-finding in central enthalpy gives .238021946072 and .280285072451 at the two compactnesses. The resulting four cutoff-18 frequencies differ from those with the enthalpy-coordinate background by less than \(2\times10^{-15}\). This checks the leading eigenvalue with a separately implemented equilibrium and mode discretization.

## Frequency discrimination

The secondary is seeded at \(C=.001\) with the tabulated Newtonian .5173. The sectoral branch is identified from its exact Newtonian toroidal shape \(U_2\propto x^3\). A separate nearby eigenvalue at \(C=.001\) is closer to \(2/3\) by frequency alone. For subsequent compactness steps we select by bare-fluid profile overlap. Adjacent overlaps for the two tracked branches exceed .9987. Refinement includes extending the maximum harmonic from 10 to 22, increasing the radial basis count from 8 to 15, and changing the radial/angular quadrature orders from 68/42 to 92/60 at cutoff 18.

| \(C\) | branch | preprint \(\kappa\) | weak \(\kappa\), cutoff 22 | enriched defect at cutoff-18 root | same vector at source value |
|---:|---|---:|---:|---:|---:|
| .150 | secondary | .4313 | .433187825 | \(5.16\,10^{-5}\) | \(1.89\,10^{-3}\) |
| .165 | secondary | .4206 | .422648663 | \(2.04\,10^{-5}\) | \(2.05\,10^{-3}\) |
| .150 | sectoral | .5907 | .590168407 | \(8.60\,10^{-7}\) | \(5.32\,10^{-4}\) |
| .165 | sectoral | .5796 | .579106779 | \(8.09\,10^{-6}\) | \(4.93\,10^{-4}\) |

For the weak defect, embed the cutoff-18 displacement in the cutoff-22 test/trial space by the bare-fluid inner product. The reconstruction norm errors are below \(4\,10^{-13}\). For \(r=(K-\kappa M)v\), the table gives \(\sqrt{r^\mathsf T M^{-1}r/(v^\mathsf T M v)}\). The same vector is tested at both frequencies. There are zero real eigenvalues of the two *finite cutoff-22 matrices* within the 0.1% secondary reference bands. Physical completeness of that matrix sequence has not been proved.

An independent use of the source projects the seven displayed Fig. 7 fluid curves \(U_{2,4,6},W_{3,5},V_{3,5}\) onto the constrained space in the bare kinetic norm, setting unplotted harmonics to zero. At \(C=.15\), the two vector-path abscissa conventions give Rayleigh quotients .433269–.433280, with .00928–.00953 of the normalized input norm projected out. The metric-inertia overlaps with the numerical mode are .99964–.99968 and the residuals at these quotients are .00671–.00686. As a control, truncating the known numerical eigenfunction to the same seven components moves its quotient by \(3.26\,10^{-6}\) and induces residual .00228. Imposing the physical current constraint changes the observable extracted from the curves. The source's unconstrained angular-vorticity inference and the projection above answer distinct questions. The projection has appreciable residual and is not an independent published frequency. [Figure input, axis and path conventions](../profile/invert_vorticity.py)

## Finite-compactness circulation and kinetic derivatives

In the common material chart of the [centrifugal calculation](../centrifugal), take \(\eta=\Omega^2R_0^3/(GM_0)\), fixed central log enthalpy, and \(\kappa=\kappa_0+b\eta+O(\eta^2)\). Keep the spherical current measure, its divergence-free subspace and the stationary metric response fixed. Replace \(P\) in the gyroscopic pairing by its dipole + octupole tangent and insert the fluid velocity-susceptibility tangent into the kinetic pairing. The latter includes the \(x,\Theta\) cross term and the azimuthal four-velocity contribution. For a simple mode the resulting partial derivative is
\[
 b_{\rm circ+kin}=\frac{v^\mathsf T(\partial_\eta K-\kappa_0\partial_\eta M)v}{v^\mathsf T M v}.
\]

| \(C\) | branch | circulation | fluid inertia | their joint derivative |
|---:|---|---:|---:|---:|
| .150 | secondary | +.306821 | −.048807 | +.258014 |
| .150 | sectoral | +.356365 | −.034597 | +.321768 |
| .165 | secondary | +.298307 | −.057224 | +.241082 |
| .165 | sectoral | +.343273 | −.047627 | +.295646 |

The independently assembled strong-form tangent at cutoff 18 agrees within \(7.4\,10^{-7}\) in the joint derivative. Both codes use the same equilibrium profile data. The weak eigensolver also directly re-diagonalizes the simultaneous pencil at \(\eta=\pm .0005\). Negative \(\eta\) here is an algebraic centered-difference test of the linearized matrix. This coefficient omits dynamical compressibility and changes in the constraints and metric response. It cannot be read as the full relativistic cubic coefficient.

## Reproduction

From the repository root, use the scientific Python environment of the [previous G21 run](../../G21_cubic/profile/README.md) and the same SHA-256-locked arXiv v1 source archive. The working SciPy here supports the seeded barycentric interpolator's `rng` parameter. The last command consumes the stored circulation slopes and evaluates the Hartle metric coefficients.

```bash
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=artifacts/full_gr/G21_response/spectrum
python3 "$d/variational.py" /tmp/weak-spectrum.json
python3 "$d/figure_projection.py" "$LFA_SOURCE_TGZ" /tmp/weak-figure.json
python3 "$d/weak_response.py" /tmp/weak-cubic.json
```
