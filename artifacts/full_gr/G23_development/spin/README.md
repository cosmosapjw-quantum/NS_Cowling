# Finite-compactness sequence response of the G21 hybrid frequencies

The leading GR pencil and the Hartle equilibrium determine the **difference** of the cubic spin coefficients on two sequences through the same spherical star. This difference provides a numerical comparison for any future finite-spin solver. The dynamical coefficient common to both paths still requires higher-order pulsation equations or matched finite-rotation eigenpairs.

## Derivation

Assume a regular slow-spin branch of a cold uniformly rotating, barotropic, asymptotically flat star away from a mass turning point. The two sequences hold the central relativistic enthalpy \(h\) and baryon rest mass \(M_b\) fixed respectively. Let \(C=GM/(Rc^2)\), \(\alpha=\Omega R/c\), and \(\eta=\alpha^2/C\), with \(M,R\) from the common spherical star. For the normalized eigenfrequency \(\kappa=-\omega_{\rm co}/\Omega=\kappa_0+b\eta+O(\eta^2)\), the signed cubic frequency term is \(-b\Omega^3 R^3/(GM)\). All masses in the computation are geometric lengths in km. In the normalization \(\Omega^2/(\pi G\bar\rho)=4\eta/3\), multiply the reported \(b\) by \(3/4\).

Taylor expand \(M_b(h,\eta)=M_{b0}(h)+\eta\,M_{b,\eta}(h)+O(\eta^2)\) and demand \(dM_b/d\eta=0\). Thus
\[
 h'_\eta\big|_{M_b}=-M_{b,\eta}/M_{b0}'(h),\qquad
 b_{M_b}-b_h=\kappa_0'(h)\,h'_\eta\big|_{M_b}.
\]
These relations involve only equilibrium variations and the leading eigenproblem. A change in the choice of spherical \(R,M\) along the perturbed path modifies \(\eta\) at \(O(\eta^2)\).

In G20's areal, Eulerian monopole gauge, write \(x=r/R,\ u=m(r)/R,\ w=(\Omega-\omega_{\rm drag})/\Omega\), and \(m_0,p_0\) for the dimensionless monopole coefficients returned by its Hartle solver, normalized per \(\alpha^2\). The baryon-volume integral on a time slice is \(\int \rho_0 W\sqrt{\gamma}\,d^3x\). The angular average of the \(P_2\) coefficients vanishes. Expanding the Lorentz factor, radial proper volume and rest density gives
\[
 \frac{M_{b,\eta}}{C}=4\pi R^3\int_0^1 x^2 e^\Lambda
 \left\{\rho_0\left[\frac{m_0}{x-2u}
       +\frac{x^2 e^{-2\Phi} w^2}{3}\right]
       +\frac{d\rho_0}{dh}p_0\right\} dx .
\]
The moving-boundary term vanishes because \(\rho_0(R)=0\) for the G21 polytrope. Its specific enthalpy is \(e^h=1+2K\rho_0\).
For a cold star the GR equilibrium first law in geometric units is \(dM=\Omega\,dJ+\mu_\infty\,dM_b\), where \(\mu_\infty=\sqrt{1-2C}\) at the reference star for baryon rest energy normalized to one. Integrating at fixed \(h\) from zero spin gives the independent check \(\mu_\infty\delta M_b=\delta M-\Omega J/2+O(\Omega^4)\). Here \(\delta M,J\) come from the exterior metric. Along the zero-spin sequence \(M_0'=\mu_\infty M_{b0}'\). [Equilibrium first law](https://arxiv.org/abs/gr-qc/0108070)

## Matched equilibria and numerical controls

The code constructs both TOV backgrounds from the locked \(p=K\rho_0^2,\ \epsilon=\rho_0+p\). At compactness .165 the radius is 11.550000 km. Leading-mode pencil solves use the two local windows on neighboring equilibria at \(h\pm0.002\) and \(h\pm0.001\), with both \((\ell_{\max},n)=(10,12),(14,16)\). They enforce the original off-grid residual and signed fluid-profile overlap across each centered stencil. Branch names refer to the canonical sectoral and secondary numerical branches.

| \(C\) | \(dh/d\eta\) at fixed \(M_b\) | \(b_{M_b}-b_h\), sectoral | \(b_{M_b}-b_h\), secondary |
|---:|---:|---:|---:|
| .150 | −.169066 | +.045694 | +.044292 |
| .165 | −.230571 | +.058414 | +.054686 |

The 40- and 64-point proper-volume integrals and the distinct ADM/angular-momentum check differ by less than \(3\times10^{-14}\) km for the coefficient of \(\alpha^2\). The fine central difference for the static first law has relative error below \(1.6\times10^{-6}\), decreasing fourfold on halving the step. The maximum change of a reported \(b\) difference between the two function-space resolutions at the fine step is \(6.5\times10^{-6}\). For \(C=.165,\eta=.008\), the sectoral sequence choice changes the normalized frequency by \(4.67\times10^{-4}\) to this order.

As an external equilibrium control, both frozen RNS grid binaries solved the actual G21 polytropes at four axis ratios (16 runs including the spherical cases). RNS uses \(K=1\), with masses and radii rescaled by \(\sqrt{K_{\rm G21}}\). The secants between adjacent rotating solutions differ from the computed \(M_{b,\alpha^2}\) by **5.43–5.89%** at \(101\times51\) and **1.39–1.45%** at \(401\times201\). Subtraction against the separate spherical RNS solution is less accurate: its smallest-spin relative errors are 24–30% on the finer grid. Both comparisons are retained in the JSON. This test constrains the equilibrium derivative; it supplies no finite-spin pulsation frequency.

## Primary-source applicability

Gao–Shibata report a finite-spin full-GR r-mode fit for a **smoothed APR4, fixed \(M_b=2M_\odot\)** sequence with spherical \(M=1.743M_\odot,\ R=11.11\) km and \(\chi=J/M^2\). The stated fit covers \(0.05\leq\chi\leq0.65\). Its EOS, compactness and sequence differ from the G21 fixture. Jasiulek–Chirenti obtain their rotational contribution in Cowling; Stergioulas–Font also evolve their modes in the relativistic Cowling approximation. The G21 locked finite-compactness spin error remains open. [Gao–Shibata, Fig. 2](https://arxiv.org/abs/2611.03986) · [Jasiulek–Chirenti, §3.1](https://academic.oup.com/mnras/article/476/1/354/4828371) · [Stergioulas–Font](https://arxiv.org/abs/gr-qc/0007086)

## Reproduction

From the repository root, set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=python_frontend`. Run `python3 artifacts/full_gr/G23_development/spin/sequence_response.py`, followed by `python3 artifacts/full_gr/G23_development/spin/check_rns_equilibria.py /path/to/G22_local_external_sources_build_runs.tar.gz`. The second command checks the two executable byte identities in the retained G22 backup, runs them in a temporary directory, and releases it on exit. The JSON files retain the equilibrium globals, pencil and grid diagnostics, and the original RNS standard-output SHA-256 for each run.
