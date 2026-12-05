# Real exterior of the rotating BU8 star

The input is the SHA-256-identified G22 quasi-isotropic stellar metric, interpolated on the parity-even radial source grid. The computations below test the vacuum wave principal part and the real-axis tidal curvature that enter the Lorenz tensor problem. They produce a finite-shell driven response and local tensor coefficients. The stellar interior, ten-component tensor evolution, residual gauge and asymptotic outgoing map still require separate assembly.

## Exterior equation

Write \(x=\bar r/r_e\), \(u=\cos\theta\), \(t'=ct/r_e\), \(W=\omega r_e/c\), and \(w'=r_e w/c\). In original packet units \(G=c=M_{\rm unit}=1\). With the packet’s \(N=e^{(\gamma+\rho)/2}\), \(A=e^\alpha\), \(B=e^{(\gamma-\rho)/2}\), the line element divided by \(r_e^2\) is

\[
-N^2dt'^2 + A^2(dx^2+x^2d\theta^2) + B^2x^2\sin^2\theta(d\phi-w'dt')^2.
\]

In the convention \(e^{im\phi-iWt'}\), variation of the massless scalar action gives the reduced symmetric form with bulk integrand

\[
 NB x^2 f_x g_x + NB(1-u^2) f_u g_u
 + \left[\frac{A^2N m^2}{B(1-u^2)}
 -\frac{A^2B}{N}x^2(W-mw')^2\right]fg .
\]

Here \(f,g\) are field and test amplitudes (the analytic form uses transpose). Prescribe individual orthonormal associated-Legendre harmonics at \(x_i=1.2\) outside the whole surface. The outer condition at \(x_o\) is the local model \(f_x=[i(W-mw')A/N-1/x_o]f\). Its imaginary term follows from the radial null principal symbol with angular derivatives set to zero. The outer condition defines the *finite-shell* experiment. The dimensionless inner Dirichlet-to-Neumann matrix \(D\) returns the projected conormal \(-NBx_i^2 f_x\). At real frequency, the anti-Hermitian part of \(-D\) equals the outward flux carried by the outer solution. The solver uses continuous quadratic radial elements with four quadrature points per element and the fixed equatorial-reflection sector \(\ell=|m|,|m|+2,\ldots\). It applies to the original scalar PDE. The Lorenz tensor wave operator has this principal part on each metric component plus derivative, curvature and gauge couplings.

A second computation samples \(R_{abcd}\) and \(R_{ab}\) directly by fourth-order centered differentiation of the metric. It uses the Eulerian observer \(e_0=(\partial_{t'}+w'\partial_\phi)/N\) and orthonormal spatial directions \((\bar r,\theta,\phi)\). The saved components are \(E_{ij}=R_{i0j0}\) and \(H_{ij}=\epsilon_i{}^{kl}R_{klj0}/2\), approaching the electric and magnetic Weyl components in vacuum. These sample the algebraic term \(2 R_{acbd}\bar h^{cd}\) of the vacuum Lorenz equation. Components carry units \(r_e^{-2}\), Kretschmann \(K\) units \(r_e^{-4}\). The reported Ricci-to-Riemann Frobenius norm ratio is a positive component diagnostic in this stated frame.

## Results

At \(W=1.15\), \(x_o=6\), the \(m=2\) incoming boundary shape is \(\ell=2\). The complex response and mixing below use the 401 radial point G22 background, 96 radial finite elements and five angular functions. Each synthetic exterior uses the same quasi-isotropic radius, shell and time normalization, and the same stellar mass. Kerr additionally uses the measured stellar angular momentum. The spherical BU0 control uses its own mass and radius.

| Background | \(D_{22}\) | \(\lvert D_{42}/D_{22}\rvert\) |
|---|---:|---:|
| BU8 rapidly rotating star | \(2.38933150-0.52915814i\) | \(5.49603\times10^{-4}\) |
| Kerr with BU8 \(M,J\) | \(2.39110727-0.52908130i\) | \(1.79500\times10^{-4}\) |
| Schwarzschild with BU8 \(M\) | \(2.36136047-0.53977116i\) | \(5.26\times10^{-16}\) |
| BU0 spherical star | \(2.28598417-0.58743228i\) | \(5.48\times10^{-16}\) |

For the BU8 diagonal response, changing from 201 to 401 source points changed the result by \(6.01\times10^{-5}\) relatively (normalized to the 401-point result); 96 to 144 radial elements changed it by \(2.28\times10^{-7}\), and five to six angular functions by \(6.02\times10^{-14}\). The matched Kerr substitution shifted the response by \(7.26\times10^{-4}\) and reversing \(m\) changed it by 2.78%. An independent Schwarzschild DOP853 radial IVP reproduced all tested analytic-metric Galerkin diagonals within \(2.75\times10^{-7}\) relatively. The maximum discrete flux-identity defect was \(1.06\times10^{-13}\); a strong inner conormal obtained by differentiating the finite-element field approached the weak row from 2.93% discrepancy at 24 elements to 0.104% at 144. Moving the outer boundary to 4 or 8 shifted \(D_{22}\) by 3.45% and 1.58%. These rows measure the sensitivity of this driven shell to its Robin boundary.

At \((x,u)=(1.35,0.2)\) BU8 gave \(K=0.10497455\) and exceeded the matched Kerr value by 11.91%. The 201-to-401 background difference was 0.054%. At \((1.65,0.5)\) and \((2.1,0.7)\) the corresponding Kerr differences were +1.32% and −2.51%. These comparisons identify points by the same quasi-isotropic coordinates and equatorial radius scale. At the three locations, with derivative step 0.03, the BU8 Ricci-to-Riemann ratio was below \(3.83\times10^{-6}\). The analytic Schwarzschild/Kerr controls at step 0.015 agreed with \(K=48 M^2\operatorname{Re}[(r_{\rm BL}+ia\cos\theta)^{-6}]\) to \(2.76\times10^{-7}\) relatively. All nine combinations of location and derivative step per model are in the JSON.

Complex continuation of the tabulated metric requires an exterior field model or a priori analytic error bound. For example, a perturbation \(\delta T_{48}(z)\) bounded by \(\delta\) on the real interval \([-1,1]\) grows to \(5.58\times10^7\delta\) at \(z=1/2+e^{20i\pi/180}/2\). This analytic counterexample is a sensitivity demonstration. It does not estimate the actual stellar continuation. The implementation rejects complex interpolation coordinates. The real shell contributes no count of stellar poles.

## Reproduce

From the repository root set `PACKETS` to the original `G22_300e1d91/packets` directory. Four exact packet/manifest SHA pairs appear in `results.json` and in the committed G22 packet index. Both scripts verify the selected identities on load.

```bash
export OPENBLAS_NUM_THREADS=1 PYTHONPATH=python_frontend
study=artifacts/full_gr/G23_development/exterior
python3 "$study/rotating_shell.py" "$PACKETS" "$study/results.json"
python3 "$study/vacuum_curvature.py" "$PACKETS" "$study/curvature.json"
```

The quasi-isotropic line element and interpretation of stellar exterior multipoles follow [Stergioulas, Living Reviews in Relativity (2003)](https://doi.org/10.12942/lrr-2003-3). The Kerr curvature control is independently evaluable from [Lake, *Invariants of the Kerr Vacuum*](https://arxiv.org/abs/gr-qc/0302087).
