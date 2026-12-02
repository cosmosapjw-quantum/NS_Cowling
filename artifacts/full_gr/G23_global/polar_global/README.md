# BU0 polar Lorenz gauge from a regular center cut to an outgoing-decaying complex ray

This experiment extends the previous annular Lorenz reconstruction to the vacuum surface and an exterior with exterior complex scaling (ECS). It uses the same \(m=\ell=2\) spherical BU0 \(n=1\) cold rest-density polytrope and the two already-counted outgoing polar modes. It holds the previous complex frequency fixed and reconstructs the actual Lindblom–Detweiler (LD) interior amplitudes by independent DOP853 two-sided integration and null-vector extraction. It then solves an inhomogeneous three-domain gauge boundary problem and tests the transformed metric and fluid. No new rotating pole is counted.

## Geometry and gauge equations

Use \((-+++)\), dimensionless coordinates \((ct/R,x,\theta,\phi)\) with \(x=r/R\), angular frequency \(w=R\omega/c\), and perturbations \(\exp(-iwct/R+2i\phi)\). The angular harmonic is \(Y=\sin^2\theta\), with the common phase removed. For an even-parity vector \(v=(aY,bY,s\nabla_\Omega^A Y)\), define physical angular amplitude \(P=xs\). With \(h\) the LD metric in Regge–Wheeler gauge and fluid displacement \(\zeta\), changing gauge gives
\[
h'=h-\mathcal L_v g,\qquad \zeta'=\zeta+v,\qquad
 C_b(h')=C_b(h)-(\nabla^a\nabla_a v_b+R_{ba}v^a),
\]
where \(C_b(h)=\nabla^a h_{ab}-\nabla_b h^a{}_a/2\). The last identity follows from commuting covariant derivatives. The Lagrangian metric \(h'+\mathcal L_{\zeta'}g=h+\mathcal L_\zeta g\) is invariant, preserving the material pressure variation. In each region, the gauge coefficients are evaluated by applying the covariant differential operator to nine independent local columns for \(y=(a,b,P)\), \(y'\), \(y''\), converting \(P\) to \(s=P/x\) including its derivatives. Three independent angular components yield an affine first-order equation for \((y,y')\).

At a smooth spherical center the metric is locally Minkowski up to a constant redshift and \(O(x^2)\). The regular time harmonic has \(a\sim x^\ell\). On the radial and physical-angular components, the leading spatial vector Laplacian has angular matrix
\[
\begin{pmatrix}\ell(\ell+1)+2&-2\ell(\ell+1)\\-2&\ell(\ell+1)\end{pmatrix}.
\]
Its eigenvectors \((\ell,1)\) and \((-(\ell+1),1)\) have eigenvalues \(\ell(\ell-1)\) and \((\ell+1)(\ell+2)\), respectively. The radial regular powers are \(x^{\ell-1}\) and \(x^{\ell+1}\), obtained by solving \(p(p+1)=\lambda\). At the finite center cut the three indicial regular Robin rows impose \(x a'=\ell a\) and \(x q_i'=p_i q_i\) on the two spatial eigencoefficients. The true curved-center series contains coupled subleading terms; convergence under moving the cut measures the sensitivity of this approximate condition.

## Physical outgoing metric source and ECS

The vacuum background is exactly analytic Schwarzschild. Define \(f=1-2C/x\), \(C=M/R\), and \(x_*=x+2C\log(x/(2C)-1)\). On the radial path consisting of the real exterior and ray \(x=x_{\rm ECS}+e^{i\vartheta}s\), let the Zerilli master be \(Z=e^{iwx_*}A\), \(B=f A_x\). It obeys
\[
 A_x=B/f,\qquad B_x=(V_ZA-2iwB)/f.
\]
A 20th-order inverse-radius asymptotic initialization at the distant ray endpoint and inward integration on the ray followed by the real segment gives the outgoing surface line. The phase is restored relative to the surface. The inherited surface map is generalized analytically from radius 1 to complex \(x\): in the conventions of G07, \(Z=x^{\ell+1}(fH_1-K)/(n+3C/x)\), \(n=(\ell-1)(\ell+2)/2\), and \(Z_{x_*}=fZ_x\), differentiating \(H_1,K\) by their vacuum equations. Inverting this two-dimensional map reconstructs the exterior metric and its derivative. All frequencies are from [previous BU0 matching](../../G23_next/polar/results.json). The independently integrated Zerilli line differs by less than \(6.1\times10^{-13}\) relatively from the LD surface master state.

The gauge uses three computational domains (center cut to fluid surface, real exterior to ECS turn, then complex radial ray), joined by continuity of \(y\) and \(dy/dx\). The complex equations are solved as 36 real first-order equations on a common interval by an adaptive BVP with analytic Jacobian. Derivatives transform by \(dx/dt\) on each domain. At the distant ray endpoint, impose \(a=b=P=0\) as a finite approximation to outgoing decay. All outgoing fields decay on the ray where \(\operatorname{Im}(we^{i\vartheta})>0\); incoming homogeneous radiation would grow. Finite boundary error is assessed by changing both ray length and angle. The forced gauge asymptotic system can contain polynomial prefactors, so the exponential factor alone does not certify its exact asymptotic boundary. No global resolvent or homogeneous gauge nullspace theorem is asserted.

Coefficient splines remove the indicial \(x^{-2}\) and \(x^{-1}\) factors and cluster knots near the center and surface. Physical metric spline values are divided by their regular center powers. The interior LD integration terminates at \(x=0.9999723864\); its final tiny gap to 1 is supplied by the regular surface expansion and vacuum matching. An initial uniform near-surface knot distribution gave a \(p_1\) Lorenz residual as large as \(2.08\times10^{-4}\) at \(x=.999\). Adding logarithmically clustered knots near the surface reduced all sampled Lorenz residuals to those below. This localized interpolation issue is distinguished from the physical mode determinant.

## Results

The modes have frequencies \(1578.2557780799-0.5425727655i\) Hz and \(3707.1777002016-0.1103003813i\) Hz. The fixed-frequency LD spatial matching singular ratios are \(5.29\times10^{-15},1.22\times10^{-16}\). The three gauge configurations are

| Center cut | Real ECS start | Length | Angle (rad) | Base knot count |
|---:|---:|---:|---:|---:|
| .004 | 2.5 | 45 | 1.1 | 201 |
| .002 | 2.5 | 65 | 1.1 | 401 |
| .002 | 2.0 | 65 | 1.3 | 401 |

All have BVP normalized RMS residual below \(4.00\times10^{-8}\). Maximum boundary mismatch is below \(5\times10^{-22}\). In the first-to-second configuration the relative Euclidean change of \((a,b,P,a_x,b_x,P_x)\) across ten common real-radius samples is \(5.92\times10^{-9}\) for \(f\) and \(1.36\times10^{-8}\) for \(p_1\). The second-to-third variation is \(5.69\times10^{-11}\), \(3.62\times10^{-10}\). The largest individual pointwise changes from the first refinement are \(9.06\times10^{-8}\) and \(2.74\times10^{-7}\). These are finite sampled profile sensitivities with the chosen normalization; combined changes in cutoff, knot count and ray length are not isolated error bounds.

Independent stencil evaluation of the original Einstein–fluid tensor residual and Lorenz constraint uses \(x=.02,.173,.638,.99,.999\) at two angular points; real vacuum checks use \(x=1.001,1.03,1.37,1.81\). Local high-order propagation of the gauge ODE from BVP values avoids differentiating a piecewise BVP interpolant repeatedly. Exact time/azimuth Fourier derivatives and fourth-order radial/angular difference stencils are used. In the star the Einstein residual is normalized by the larger of orthonormal \(\delta G\) and \(8\pi\delta T\) norms, while in vacuum it is normalized by the metric perturbation's orthonormal norm (dimensionless \(R\) units). The Lorenz divergence is normalized by the orthonormal metric amplitude.

| Maximum over all three configurations | \(f\) | \(p_1\) |
|---|---:|---:|
| Interior Lorenz | \(7.60\times10^{-9}\) | \(5.33\times10^{-8}\) |
| Interior Einstein relative, excluding \(x=.02\) | \(6.55\times10^{-8}\) | \(2.83\times10^{-8}\) |
| Interior Einstein relative at \(x=.02\), largest step .0008 | \(1.63\times10^{-6}\) | \(5.73\times10^{-7}\) |
| Interior Einstein relative at \(x=.02\), all steps | \(7.25\times10^{-5}\) | \(1.07\times10^{-5}\) |
| Vacuum Lorenz | \(3.00\times10^{-8}\) | \(1.31\times10^{-8}\) |
| Vacuum Einstein over field norm | \(2.84\times10^{-8}\) | \(1.51\times10^{-8}\) |

The center diagnostic worsens with smaller stencils because the leading small metric/stress amplitudes increase subtractive cancellation. This limitation is recorded, along with every stencil. Relative Lagrangian pressure recovery remains below \(10^{-7}\) throughout the sampled interior.

## Surface evidence

At the actual vacuum surface pressure and density vanish. The physical normal displacement is \(\zeta^x=\sqrt{1-2C}\,W(R)\,Y\) with \(W(R)=1\); the LD surface pressure coefficient \(X(R)=0\). Fix the pulled-back surface embedding by using \(H=h+\mathcal L_\zeta g=h'+\mathcal L_{\zeta'}g\). Compute the variation of the first fundamental form \(H_{AB}\) and with common outward normal \(N_x=\sqrt{g_{xx}}\),
\[
 \delta K_{AB}=-N_x\left(\delta\Gamma^x_{AB}
 +\frac{H_{xx}}{2g_{xx}}\Gamma^x_{AB}\right).
\]
The induced and extrinsic jumps are below \(4\times10^{-14}\) and their gauge invariance below \(3\times10^{-16}\) in relative matrix norm. These endpoint traces inherit the regular surface and metric derivative matching by construction. To test actual integrated interior fields independently, the metric and its first derivative are sampled from the unmodified LD dense solution approaching the surface, against the same analytically extended vacuum solution. Decreasing the gap from \(10^{-2}\) to \(10^{-4}\) changes the metric mismatch from .001892 to \(1.94\times10^{-7}\) (\(f\)), .06797 to \(6.89\times10^{-6}\) (\(p_1\)). First-derivative differences decrease from .1125 to .001172 and from 5.089 to .05579. Their observed orders are approximately two and one respectively, as expected for matching fields with a jump in second derivatives. The arbitrary exploratory finite-gap derivative threshold .02 missed for \(p_1\); the retained verification uses the theoretically relevant convergence orders and records the larger finite-gap discrepancy. The near-surface pressure magnitude divided by gap squared approaches .01926 and .12508 in the stated normalization, independently confirming the regular physical-vacuum pressure behavior.

The result is a center-cut-to-ECS spherical polar gauge fixture with explicit surface and real exterior evidence. The exact zero-center limit, asymptotic homogeneous gauge completeness, and assembly of the rotating two-dimensional coupled eigenproblem remain separate obligations.

## Replay

From repository root, with normal project Python environment and a fresh output path:

~~~sh
export PYTHONPATH=.:python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_global/polar_global
python3 "$d/global_lorenz.py" /tmp/g23-global-polar.json
python3 "$d/global_lorenz.py" --verify /tmp/g23-global-polar.json
cmp "$d/results.json" /tmp/g23-global-polar.json
~~~

Only pinned project code, BU0 model contract and the previous polar results are read. No external files or native binaries are needed.
