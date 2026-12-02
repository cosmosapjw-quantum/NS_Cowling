# BU0 full polar Lorenz-gauge reconstruction on an interior annulus

The two spherical BU0 modes previously represented by a Regge–Wheeler (RW) radial matching problem are reconstructed as full tensors in the \(m=2\), \(\ell=2\) sector. This calculation solves a polar Lorenz-gauge generator on the radial interval \(0.12\le x=r/R\le0.90\). It evaluates the ten coupled Einstein–fluid component equations after applying the gauge correction with the corresponding change of fluid displacement. A global gauge boundary problem across the center, surface and vacuum is a subsequent obligation. The physical eigenfrequencies below use the previously selected outgoing spherical windows.

## Gauge transformation and radial equation

Use signature \((-+++)\), dimensionless coordinates \((ct/R,x,\theta,\phi)\), and scale the line element by \(R^2\). The dimensionless angular frequency is \(w=R\omega/c\). The perturbations have Fourier time factor \(\exp(-iwct/R)\) and angular factor \(Y=\sin^2\theta\,e^{2i\phi}\) (the conventional normalization cancels). The inherited Lindblom–Detweiler amplitudes enter the physical metric and fluid as
\[
 h_{00}=-e^{2\Phi}x^\ell H_0Y,\quad h_{0x}=iwx^{\ell+1}H_1Y,\quad
 h_{xx}=-e^{2\Lambda}x^\ell H_0Y,\quad h_{AB}=-x^{\ell+2}K Y\,\gamma_{AB},
\]
\[
 \zeta^x=x^{\ell-1}e^{-\Lambda}WY,\qquad
 \zeta^A=-x^{\ell-2}V\gamma^{AB}\partial_B Y .
\]
Here \(\gamma_{AB}\) is the unit-sphere metric; \(H_0,V\) are recovered algebraically from the scaled \(H_1,K,W,X/H_c\) ODE solution. \(\zeta\) initially has zero time component in the RW chart. The Lagrangian pressure coefficient is \(\Delta p=-H_c e^{-\Phi}x^\ell X_s Y\) in dimensionless stress units, where \(X_s=X/H_c\).

For a covariant gauge divergence \(C_b(h)=\nabla^a(h_{ab}-g_{ab}h/2)\) and a vector \(v^a\), the active change with the chosen sign is
\[
 \widetilde h=h-\mathcal L_vg,\qquad
 \widetilde\zeta=\zeta+v,\qquad
 C_b(\widetilde h)=C_b(h)-(\nabla^a\nabla_a v_b+R_{ba}v^a).
\]
This follows by commuting the covariant derivatives in
\(\nabla^a(\nabla_a v_b+\nabla_b v_a-g_{ab}\nabla_c v^c)\).
The Lagrangian metric \(\Delta g=h+\mathcal L_\zeta g\) is invariant. In particular, for the barotropic single-fluid model
\[
 \frac{\Delta n}{n}=-\tfrac12(g^{ab}+u^a u^b)\Delta g_{ab},
 \qquad \Delta p=(\epsilon+p)c_s^2\frac{\Delta n}{n},
\]
where \(c_s^2=dp/d\epsilon\) is dimensionless and \(\epsilon,p\) are scaled by \(R^2\) in geometrized units. The tensor \(\delta G-8\pi\delta T\) is gauge invariant on an exact Einstein-fluid background. The local computation uses these equations including the connection variation and metric perturbation of the normalized fluid velocity. It therefore tests the gauge change in a non-vacuum region.

Write the polar vector as \((a(x)Y,b(x)Y,s(x)\partial_\theta Y,s(x)\partial_\phi Y/\sin^2\theta)e^{-iwct/R}\). At fixed nonzero \(\partial_\theta Y\) solve the three independent components \(C_0,C_x,C_\theta\) of the gauge equation. Direct Christoffel contractions of the Lie derivative and its first derivatives construct the nine columns multiplying \(v,v',v''\). The coefficient of \(v''\) is diagonal, with entries \(g^{xx}g_{00}Y,g^{xx}g_{xx}Y,g^{xx}g_{\theta\theta}\partial_\theta Y\), a consequence of the covector wave principal symbol. The script checks this expression and the proportional \(\phi\) row (including the RW source) before solving the inhomogeneous first-order form
\[
 \begin{pmatrix}v\\v'\end{pmatrix}'=
 \begin{pmatrix}0&I\\P_0(x)&P_1(x)\end{pmatrix}
 \begin{pmatrix}v\\v'\end{pmatrix}+\begin{pmatrix}0\\F(x)\end{pmatrix}.
\]
All three radial components vanish at both ends of the annulus. The endpoints serve only to choose one gauge on this finite patch. The background source is BU0 from the [G22 model contract](../../../../specs/full_gr/axisymmetric_equilibrium_matrix.json) and the EOS is the rest-mass polytrope.

## Actual reconstruction and verification

The mode calculation uses DOP853 in coordinate radius with the independent G14 Lindblom–Detweiler matrix transcription; this differs from the GL6 radial integration used in the previous BU0 receipt. It shares the G07 center and vacuum-surface endpoint expansions and existing outgoing exterior collocation line. A complex root of the five-row two-sided matching determinant is polished near each previous G23 anchor. The SVD reconstruction is normalized by \(W(R)=1\). On the annulus, cubic splines sample the radial metric source and the gauge operator at \(N=101,201,401\). A complex adaptive two-sided gauge BVP is solved as twelve real first-order equations.

| Mode | Independent Re \(f\), Hz | Im \(f\), Hz | Difference in Re \(f\) from previous run, Hz | Relative matching singular value |
|---|---:|---:|---:|---:|
| \(f\) | 1578.25577808 | −0.54257277 | −6.02e−8 | 5.27e−15 |
| \(p_1\) | 3707.17770020 | −0.11030038 | +2.99e−7 | 6.05e−16 |

These tests concern field reconstruction in known mode windows. Shared endpoint models and exterior methods remain in the computational dependency chain.

The gauge BVP has maximum RMS normalized collocation residual below \(2.0\times10^{-9}\) on all runs. The analytic leading-coefficient test is exact to the recorded floating-point precision and the redundant angular row agrees to \(2.14\times10^{-14}\) in absolute operator coefficient. The transformed field is then evaluated at \(x=.173,.361,.638,.843\) and \(\theta=.77,1.23\). Neither angle coincides with the operator assembly angle of \(1.07\). The radial stencil uses DOP853 local propagation of the gauge ODE from the global BVP value at its center, to avoid differentiating a piecewise cubic BVP interpolant three times. The independently evaluated metric and stress jets use a fourth-order radial and angular finite-difference stencil, exact Fourier time/azimuth derivatives, and the original G04 generic tensor linearization and Lagrangian matter map.

The observable residuals are dimensionless. Define the Lorenz residual as the Euclidean norm of the orthonormal-frame divergence divided by the Frobenius norm of orthonormal-frame \(h\). The Einstein residual is the maximum component of orthonormal-frame \(\delta G-8\pi\delta T\), divided by the larger of the maximum components of \(\delta G\) and \(8\pi\delta T\). Pressure recovery is the relative difference of \(\Delta p\) reconstructed by the Lagrangian matter map and the LD pressure amplitude. With stencil step \(4\times10^{-4}\), the maxima across eight samples per mode are as follows.

| Mode | \(N\) | RW Lorenz | Lorenz after gauge change | Einstein–fluid after gauge change |
|---|---:|---:|---:|---:|
| \(f\) | 101 | 2.568 | 3.14e−6 | 8.30e−9 |
| \(f\) | 201 | 2.568 | 3.64e−7 | 9.07e−9 |
| \(f\) | 401 | 2.568 | 4.74e−9 | 7.34e−9 |
| \(p_1\) | 101 | 2.930 | 3.18e−6 | 5.48e−9 |
| \(p_1\) | 201 | 2.930 | 3.55e−7 | 4.95e−9 |
| \(p_1\) | 401 | 2.930 | 5.75e−9 | 5.17e−9 |

The finest \(f,p_1\) Lagrangian pressure recovery errors are below \(10^{-10}\). Refining the differentiation step from \(8\times10^{-4}\) to \(4\times10^{-4}\) reduces the tensor defect; the \(2\times10^{-4}\) stencil gives larger residuals due to the delicate second derivative subtraction. The complete measurements preserve these variations. The gauge-fixed spherical fields supply a material-coupled, nonaxisymmetric benchmark for the future two-dimensional Lorenz operator. The regular center, free surface, and physical outgoing condition for the global Lorenz-gauge generator and a rotating tensor-fluid discretization remain open.

## Replay

From the repository root in a disposable writable output directory:

~~~sh
export PYTHONPATH=.:python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
p=artifacts/full_gr/G23_next/polar
python3 "$p/polar_lorenz.py" /tmp/g23-polar-lorenz.json
python3 "$p/polar_lorenz.py" --verify /tmp/g23-polar-lorenz.json
cmp "$p/results.json" /tmp/g23-polar-lorenz.json
~~~

The source dependencies are the inherited G07/G14 operator and G23 [BU0 spherical reference](../../G23_development/ivp/spherical_polar.json). No external binaries, downloaded inputs, or fitted gauge parameters enter the replay.
