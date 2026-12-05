# Canonical circulation and fluid velocity on rotating isobars

For a rigidly rotating, isentropic perfect fluid let \(H=\log h\), with \(h\) the specific enthalpy. Geometrized coordinates use the spherical nonrotating areal radius \(R_0\) as length unit. The physical expansion parameter and frequency convention are
\[
 \eta=\Omega^2 R_0^3/(GM_0),\quad C=GM_0/(c^2R_0),\quad
 (\omega_{\rm in}-m\Omega)/\Omega=-\kappa,\quad
 \kappa=\kappa_0+b\eta+O(\eta^2).
\]
The sequence holds central enthalpy fixed. Shells are labelled by \(x=r_{\rm TOV}(H)/R_0\) and
\(\sin\Theta=\sqrt{g_{\phi\phi}}/R_{\rm eq}(H)\); \(R_{\rm eq}\) is the equatorial circumferential radius of that isobar. All results refer to the conservative, real, \(m=2\) hybrid branches in this chart.

## Two complementary terms in the canonical equation

The spatial pullback of the vorticity equation is \(d(\delta p+\iota_X dp)=0\) for canonical momentum \(p_\alpha=h u_\alpha\) and displacement \(X^t=0\). An exact differential drops out by Cartan's formula. The equilibrium first integral \(\mathcal B=h/u^t\) is spatially constant for uniform rotation. In comoving angular coordinates the background one-form is \(-\mathcal B\,dt+p_\phi d\phi\). Divide the spatial equation by the *background* \(\mathcal B\) for each member of the sequence. With \(N=e^{-2\Phi_0}\), the circulation per unit spin is
\[
 P=\frac{p_\phi}{\mathcal B\,\Omega R_0^2}
 =(u^t)^2 \frac{R_{\rm eq}^2}{R_0^2}\sin^2\Theta\, (1-\omega_{\rm drag}/\Omega).
\]
In dimensionless coordinates the fixed-metric, fixed-enthalpy velocity term in \(\delta p_i/\mathcal B\) is \(K_{ij}\delta v^j\), where \(K_{ij}=(u^t)^2(g_{ij}+u_i u_j)/R_0^2\) with the corresponding radius/time factors understood in physical components. This follows from
\(\delta u^\alpha=u^t(\delta^\alpha_j+u^\alpha u_j)\delta v^j\), \(\delta v^j=i\kappa\Omega X^j\), hence \(u_\alpha\delta u^\alpha=0\). In particular, the azimuthal velocity susceptibility contains a Lorentz-factor correction. Eulerian \(\delta H\) and Eulerian metric perturbations enter \(\delta p_i\) separately. The hybrid base pencil includes its original leading metric constraints throughout these calculations.

For the angular harmonics \(Y=Y_{\ell m}\) with the Fourier phase factored out, take
\(xX^x=WY,\ x^2X^\Theta=VY_\Theta+mUY/\sin\Theta,\ x^2X^\phi/i=mVY/\sin^2\Theta+UY_\Theta/\sin\Theta\).
Write \(X^\phi=i f\). With \(F=\iota_Xd(Pd\phi)\),
\[
 (F_x,F_\Theta,F_\phi)=(-ifP_x,-ifP_\Theta,X^x P_x+X^\Theta P_\Theta).
\]
Project \((dF)_{\Theta\phi}/(N\sin\Theta)\) and
\(\sin\Theta (dF)_{x\Theta}/i\) onto \(Y_{\ell m}\). Use the same two projections on \(d(iKX)\) for the coefficient of \(\kappa\). The spherical circulation and fluid-inertia matrices agree with the corresponding rows of the analytic G21 pencil to \(4.7\times10^{-13}\) in absolute normalized matrix entries. The latter comparison removes the leading axial \(h\) and polar \(H_1\) terms from the reference inertia matrix.

RNS packets supply the slope of \(P\) in
\(x^2N(1-\mu^2)\sum_j a_j(x)P'_j(\mu)\), \(\mu=\cos\Theta\).
The \(j=1,3\) harmonics contribute at this order. The \(j=5\) coefficient changes from at most \(3.95\times10^{-5}\) on the primary window to \(1.67\times10^{-6}\) on the narrower 401-grid window. The two factors \((u^t)^2 R_{\rm eq}^2/(N R_0^2 x^2)\) and \(1-\omega_{\rm drag}/\Omega\) are also extracted separately. Their product includes the dipolar dragging response previously isolated in G21. For the primary spin window the RNS geometric-factor slope agrees with the Hartle expression \(2C[-h_{0c}+\xi_0/x-(\xi_2/x+k_2)/2]\) to \(0.14\%\) in relative \(L^2\) at both compactnesses. Here \(h_{0c}\) is the matched integration constant in the Hartle lapse.

## Pullback of fluid inertia

In Hartle coordinates write \(r/R_0=x+\eta s,\ \theta=\Theta+\eta t\) with
\(s=C(\xi_0+\xi_2P_2)\), \(d=C(\xi_2/x+k_2)\) and \(t=-3d\sin\Theta\cos\Theta/2\). The off-diagonal meridional term contributes even in an originally diagonal Hartle chart. Putting \(B=e^{2\Lambda_0}\), \(p=-2Ch_{0c}\) and \(u=M(r)/R_0\), the \(\eta\)-derivatives are
\[
\begin{split}
 K'_{xx}/(NB)&=p+2[\Lambda_{0,x}s+C(m_0+m_2P_2)/(x-2u)+s_{,x}],\\
 K'_{x\Theta}/N&=Bs_{,\Theta}+x^2 t_{,x},\\
 K'_{\Theta\Theta}/(Nx^2)&=p+2[s/x+C k_2P_2+t_{,\Theta}],\\
 K'_{\phi\phi}/(Nx^2\sin^2\Theta)&=p+2C[\xi_0/x-(\xi_2/x+k_2)/2]
       +CNx^2(1-\mu^2)(1-\omega_{\rm drag}/\Omega)^2_{\eta=0}.
\end{split}
\]
The last square uses the spherical frame-dragging limit. A second calculation differentiates the chart Jacobian from the RNS metric, using \(dH=H_{0,x}dx\) and \(d\log\sqrt{g_{\phi\phi}}=d\log R_{\rm eq}+\cot\Theta\,d\Theta\). It pulls back the meridional metric and projects seven component profiles on \(0.08\le x\le0.985\). On the 401 grid with \(\eta<0.035\), their largest relative \(L^2\) disagreement is \(0.954\%\). The \(\Theta\Theta\) monopole is the most sensitive. Its 401-grid narrow-window and 201-grid broad-window errors reach \(6.13\%\) and \(12.30\%\), respectively. The eigenproblem uses analytic Hartle inertia and primary-window RNS circulation.

## Frequency responses

| \(C\) | Branch | Circulation | Fluid inertia | Pair | Change from baryon continuity | Joint |
|---|---|---:|---:|---:|---:|---:|
| 0.150 | Sectoral | 0.356365 | −0.034597 | 0.321768 | 0.051158 | 0.372926 |
| 0.150 | Secondary | 0.306821 | −0.048807 | 0.258014 | 0.023525 | 0.281538 |
| 0.165 | Sectoral | 0.343272 | −0.047627 | 0.295645 | 0.050712 | 0.346357 |
| 0.165 | Secondary | 0.298307 | −0.057224 | 0.241082 | 0.023131 | 0.264213 |

The primary collocation run uses \(\ell_{\max}=18\), 18 radial coefficients and an independently offset validation grid. A sibling implementation differentiates a symmetric constrained variational eigenproblem. Its pair slopes agree with the collocation values within \(7.4\times10^{-7}\) at these cutoffs (see ../spectrum/cubic_control.json).

The joint solve incorporates the previously measured Hartle monopole and quadrupole of the isobar baryon-flux weight \(D\). It changes \({\rm div}(DX)=0\) via its linearized \(\nabla(\partial_\eta\log D)\cdot X\), solves for every polar \(V\) in the displaced constraint, then solves both vorticity rows with the shifted \(P,K\). At \(\eta=\pm0.0005\) the direct centered joint shift differs from the tangent by at most \(6.6\times10^{-6}\) at the highest cutoff. Repeating the centered calculation with the flux constraint frozen recovers the isolated flux increment to \(6.0\times10^{-6}\). These centered deformations test the retained tangent operators. At finite \(\eta\) they omit second and higher derivatives of those operators.

The joint value depends on the declared spatial chart, sequence, and operator subset. The Eulerian pressure/compressibility response, perturbed Einstein and exterior response, inter-order gauge terms and their mixed couplings are outstanding for the full relativistic \(b\). G21's small-spin reference \(\kappa_0\) is an independent acceptance item.

## Reproduction

From the repository root with the G21 RNS packets regenerated as documented in G21_cubic/equilibria, set PYTHONPATH=python_frontend and OPENBLAS_NUM_THREADS=1. Run circulation.py PACKETS response.json, kinetic.py kinetic.json, pullback_check.py PACKETS pullback.json, then joint.py joint.json in this artifact directory, or pass repository-relative script paths and explicit output paths. The kinetic and joint solvers read the committed neighboring inputs.

The leading harmonic conventions follow Lockitch, Friedman and Andersson, Phys. Rev. D 68, 124010 (2003), https://doi.org/10.1103/PhysRevD.68.124010. The canonical-vorticity and uniformly rotating Bernoulli identities are reviewed in E. Gourgoulhon, *An introduction to the theory of rotating relativistic stars*, https://arxiv.org/abs/1003.5015.
