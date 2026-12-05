# Mixed spin and frequency derivative of the exterior curvature response

For the two locked G21 stars we calculated the exterior vacuum boundary row at order \(J\omega_{\mathrm{in}}\). This term enters the order at which the cubic inertial-mode frequency is determined. Its normalization here is a logarithmic derivative of the radiative curvature, so its numerical value needs an interior trace transformation and the hybrid solvability projection before it can contribute to the eigenfrequency coefficient \(b\).

Use \(x=r/R_0,\ C=GM_0/(c^2R_0),\ a=J/(M_0 cR_0),\ w=\omega_{\mathrm{in}}R_0/c\), the Boyer–Lindquist radial coordinate and asymptotic time, with phase \(\exp(im\phi-i\omega_{\mathrm{in}}t)\), \(m=2\). Uniform rotation of the spherical model generates the usual vacuum angular-momentum dipole at first order. The Kerr solution has exactly that linearized exterior in these coordinates. The second derivative with respect to \(a,w\), evaluated at zero, therefore applies to the stellar vacuum dipole at fixed mass and spherical matching radius. It uses only the exterior region \(x\ge1\), and requires no horizon condition. A rotating stellar quadrupole is independent data at order \(\Omega^2\). [Hartle, 1967](https://ui.adsabs.harvard.edu/abs/1967ApJ...150.1005H/abstract)

## Exterior derivative

In the background Kinnersley tetrad write the spin \(s=-2\) field \((x-ia\cos\theta)^4\delta\Psi_4\) as \(R_\ell(x) {}_sS_{\ell m}(aw,\theta)e^{im\phi-iwtc/R_0}\). The overall constant normalization of \(R_\ell\) cancels. Let \(\Delta=x^2-2Cx+a^2,\ K=(x^2+a^2)w-am,\ L=\ell(\ell+1)\). The homogeneous Teukolsky radial equation is
\[
\Delta R''+(s+1)\Delta'R'+V R=0,\qquad
 V=(K^2-2is(x-C)K)/\Delta+4iswx-\lambda.
\]
The angular eigenvalue in this equation is
\(\lambda=L-s(s+1)-2m(1+s^2/L)aw+O((aw)^2)\). The \(s^2/L\) term follows from the diagonal element \(\langle\cos\theta\rangle=-ms/L\) of the spin-weighted spherical harmonics. Keeping the angular term, the tetrad terms linear in \(K,w\), and the product arising from radial propagation is necessary even for the diagonal response. [Radial equation](https://bhptoolkit.org/modules/Teukolsky/) · [Kinnersley curvature normalization, Eq. (2.1)](https://arxiv.org/abs/gr-qc/9801067)

Set \(P=xR'/R,\ t=\log x,\ B=1-(s+1)x\Delta'/\Delta,\ F=x^2/\Delta\). The differential equation becomes \(\dot P=(B-P)P-FV\). At \(a=w=0\) the decaying branch is
\[
 R_0=x^p\,{}_2F_1(-p,-p-s;2\ell+2;2C/x),\qquad p=-\ell-s-1.
\]
Write \(P=P_0+aP_a+wP_w+awP_{aw}+w^2 P_{w^2}+\ldots\). Since \(F_a=B_a=0\) at zero, the first two tangent sources are \(-FV_a,-FV_w\), with the common coefficient \(B-2P_0\). The mixed source is
\[
 -2P_aP_w-FV_{aw},\qquad V_{aw}=-2m x^2/\Delta+2m(1+s^2/L).
\]
The spherical \(w^2\) source is \(-P_w^2-F^2x^2\). Evaluation at \(x=1\) gives the corresponding surface admittances \(D\). In flat spacetime \(P_a=ism/[(\ell+1)x]\) and \(P_w=isx/\ell\). Their product cancels \(V_{aw}\) pointwise, giving \(D_{aw}=0\) in each separated harmonic. The code verifies all five flat coefficients at every retained \(\ell\).

## Spherical curvature trace

Write \(T=(x-ia\cos\theta)^{-4}\). In a normalized spherical basis the spheroidal-to-spherical transformation is \(U=1+aw\,G+\ldots\), where
\[
 G_{j\ell}=2s\langle j|\cos\theta|\ell\rangle/(L_\ell-L_j),\quad j=\ell\pm1 .
\]
We fix the Jacobi phase with positive adjacent elements of \(\cos\theta\); the angular functions are proportional to
\((1-\mu)^{|m+s|/2}(1+\mu)^{|m-s|/2}P_{\ell-\max(|m|,|s|)}^{(|m+s|,|m-s|)}(\mu)\), \(\mu=\cos\theta\).
With \(\mathcal D\) defined by \(x\partial_x\delta\Psi_4=\mathcal D\delta\Psi_4\), it follows that
\[
 \mathcal D=xT'T^{-1}+TU\,{\rm diag}(D_\ell)(TU)^{-1},\qquad
 \mathcal D_{aw}={\rm diag}(D_{aw})+[G,{\rm diag}(D_0)]+4i[\mu,{\rm diag}(D_w)]
 \quad(x=1).
\]
The last two matrices couple adjacent \(\ell\). Their values and both coupling directions for the Weyl trace appear in the JSON for \(\ell=2,\ldots,15\) (neighbors through \(14\leftrightarrow15\)). This relation uses a coordinate radial derivative and the indicated exterior tetrad.

| \(C\) | \(D_{aw,2}\) | \(D_{aw,3}\) | \(D_{aw,4}\) | \(D_{aw,2}\,aw/\eta\), sectoral | \(D_{aw,2}\,aw/\eta\), secondary |
|---:|---:|---:|---:|---:|---:|
| .150 | −.31477281 | −.24361076 | −.19772718 | −.02067021 | −.02297175 |
| .165 | −.36559887 | −.28415049 | −.23109581 | −.02712137 | −.03010762 |

Here \(aw/\eta=[GI/(c^2 R_0^3)](m-\kappa_0)\), \(\eta=\Omega^2R_0^3/(GM_0)\), and \(I=J/\Omega\). We use the Hartle moment of inertia and the two G21 near-zone mode frequencies from the preceding calculations. Both terms in the \(m\to-m\) check odd in \(m\) change sign. The imaginary first-order curvature phase depends on the variable and tetrad; a growth or damping rate requires solving a stellar pole.

## Independent controls and remaining matching

The tangent solver integrates inward with two outer radii (700 and 2000). A second calculation solves the unexpanded linear radial equation at \(a=\pm.004,\pm.002\), with \(w=iq,\ q=.024,.012,.006,.003\). With \(\operatorname{Im}w>0\) the retarded exterior mode decays spatially; we seed its outgoing asymptote \(x^{-2s-1}e^{iwx_*}\) at \(qx=25,35\). Its angular eigenvalue is obtained by diagonalizing the spin-weighted angular operator using Jacobi quadrature. Divide the antisymmetric spin difference by \(2a\), subtract the zero-frequency value, divide by \(iq\), and extrapolate in \(q\) and \(a^2\). Across \(\ell=2,3,4\) and both stars the largest absolute difference is \(1.21\times 10^{-8}\) in the diagonal mixed coefficient. Direct transformation of the finite-spin and finite-frequency logarithmic derivative also checks the four internal couplings \(2\leftrightarrow3\) and \(3\leftrightarrow4\) of the Weyl row.

To use the result in a frequency calculation, the interior even and odd metric fluctuations must supply both \(\delta\Psi_4\) and its radial derivative on the physical worldtube in a consistent tetrad. At order \(\Omega^2\), lower-order traces multiply the \(D_a,D_w\) rows as well. The intrinsic stellar quadrupole, surface displacement and coupled interior equations enter the same boundary/solvability calculation. The earlier spherical \(w^2\) metric response uses a metric variable and already includes its spherical exterior contribution. Simply adding admittances from the two variables would double-count the spherical physics and omit the matching transformation.

From the repository root:

~~~bash
d=artifacts/full_gr/G21_response/metric
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 "$d/curvature.py" "$RUN/curvature.json"
cmp "$RUN/curvature.json" "$d/results.json"
~~~

The replay uses NumPy, SciPy and the two preceding committed G21 model records.

## Mode-normalized source at the matching sphere

We also apply the mixed operator to the measured zero-spin mode trace. In dimensionless coordinates \((ct/R_0,x,\theta,\phi)\) choose \(U_2(1)=1\), and use \(\hat h_\ell=h_{0,\ell}/R_0\) in the LFA axial metric harmonics. At leading order the exterior metric has \(h_{t\theta}=\sum_\ell m\hat h_\ell Y_{\ell m}/\sin\theta\) and \(h_{t\phi}=i\sum_\ell\hat h_\ell\sin\theta\,\partial_\theta Y_{\ell m}\); the leading polar \(H_{1,\ell}\) has zero vacuum trace. We solve the spherical hybrid fluid and metric equations, match the exterior decaying axial solution at the surface and extract \(R_0^2\delta\Psi_4=-\delta R_{n\bar m n\bar m}\) directly from the metric. The fixed Schwarzschild Kinnersley tetrad is sufficient for the first variation about a type D vacuum. Terms from the Ricci tensor vanish in this contraction. [LFA, Eqs. (13), (18) and (28)–(34)](https://arxiv.org/pdf/gr-qc/0210102)

Specifically we differentiate the nonlinear lowered Riemann tensor of \(g+\epsilon h\) and \(g-\epsilon h\) with two step sizes in the metric jets and in \(\epsilon\). Nine latitudes test separation into the spin \(-2\) Jacobi basis. At \(x=1.05\) every unit-metric harmonic reproduces the independently computed static curvature radial profile relative to its surface value; the largest relative error in the radial or angular checks over both stars and \(\ell=2,4,\ldots,14\) is \(9.6\times10^{-10}\). Define
\[
 F_\ell=(aw/\eta)\left[\mathcal D_{aw}\,(R_0^2\delta\Psi_{4,0})\right]_\ell .
\]
\(F_\ell\) is one inhomogeneous source on the right of the linearized worldtube radial-derivative equation. Because the leading exterior metric of these axial-led modes has even \(\ell\) only, nonzero odd-\(\ell\) outputs explicitly measure angular coupling.

| \(C\) | branch | \(F_2\) | \(F_3\) | \(F_4\) | \(F_5\) |
|---:|---|---:|---:|---:|---:|
| .150 | sectoral | −.00055323 | +.00103270 | +.00002949 | −.00005440 |
| .150 | secondary | +.00001499 | −.00001286 | +.00017496 | −.00031041 |
| .165 | sectoral | −.00077492 | +.00124648 | +.00004816 | −.00007646 |
| .165 | secondary | +.00002407 | −.00002892 | +.00023947 | −.00036263 |

These use \(\ell_{\max}=14,n=16\) in the interior and retain the \(\ell=15\) exterior response. Changing from \((10,12)\) to \((14,16)\) changes the full source vector by \(0.53\%,1.13\%\) on the sectoral modes at increasing compactness, and \(0.0033\%,0.0100\%\) on the secondary modes, relative to the fine Euclidean norm. The fixed normalization makes the numbers reproducible. A simultaneous rescaling of the mode and source leaves the final eigenfrequency unchanged. Computing the interior response to this source, the curvature reconstruction through the remaining spin orders, and the moving-surface conditions is still required.

~~~bash
PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 "$d/mode_trace.py" "$RUN/trace.json"
cmp "$RUN/trace.json" "$d/trace.json"
~~~


## Diagonal contribution to the dimensionless frequency slope

One part of the mode-normalized source can be propagated through the existing leading axial metric equations. Keep the spherical metric-to-Weyl Cauchy map fixed, retain the mixed diagonal \(\mathcal D_{aw,\ell\ell}\) for every even axial harmonic, and differentiate with all other rows fixed. To compute the Cauchy map at fixed \(h(1)=1\), choose the decaying exterior solution \(h_d(1)=1\) and the independent local solution \(h_g(1)=0,h'_g(1)=1\). Both obey \(h''=[(L-2)/(1-2C/x)+2]h/x^2\). Only the decaying solution is the unperturbed physical exterior. Write their surface Weyl coefficients as \(P_d,P_g\) and their derivatives as \(P'_d,P'_g\). With \(D^{\Psi}_0=D_0-4\) and \(T_g=P'_g-D^\Psi_0 P_g\), the relation between a small curvature-row change \(\delta D\) and the corresponding axial metric Robin tilt is
\[
 \delta h'=\frac{\delta D\,P_d}{T_g-\delta D\,P_g},\qquad
 \delta D=\eta(aw/\eta)\,\mathcal D_{aw,\ell\ell}.
\]
This follows directly by applying the first-order transfer to \(h_d+\delta h'h_g\). At the fine jet step the baseline decaying Weyl admittance agrees with the independently integrated Teukolsky row to \(1.94\times10^{-7}\) over all even \(\ell\le14\); \(T_g\) stays at least 1.31 in magnitude in the specified normalization. Halving the finite-jet steps changes the transferred slope by at most \(1.37\times10^{-7}\) relative.

The resulting tilted metric rows change the normalized G21 hybrid root. With \(\kappa=\kappa_0+b\eta+\ldots\), the diagonal contribution in this partition is

| \(C\) | \(b_{J\omega,\mathrm{diag}}\), sectoral | \(b_{J\omega,\mathrm{diag}}\), secondary |
|---:|---:|---:|
| .150 | \(+4.290174\times10^{-5}\) | \(+9.163193\times10^{-7}\) |
| .165 | \(+6.047171\times10^{-5}\) | \(+1.266404\times10^{-6}\) |

Symmetric sweeps in the signed differentiation parameter use .01 and .003. Each separate multipolar first variation uses an independent pair of roots. Their sum agrees with the simultaneous finite Möbius tilts to \(1.10\times10^{-12}\). The \((10,12)\) and \((14,16)\) basis results differ by at most \(2.63\times10^{-10}\). The sectoral response is dominated by \(\ell=2\); for the secondary mode \(\ell=4\) dominates on both stars. At \(C=.165\), \(\eta=.008\), this diagonal term alone changes the sectoral \(\kappa\) by \(4.84\times10^{-7}\).

This partial includes the diagonal mixed vacuum propagation in the prescribed curvature variable. Changes in the metric-to-curvature Cauchy map with \(a,w\), the neighboring-harmonic sources above, stellar deformation and the higher-order interior dynamics enter the physical \(b\). A comparison of this partition across different variables must transform those terms jointly.

~~~bash
PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 "$d/axial_projection.py" "$RUN/projection.json"
cmp "$RUN/projection.json" "$d/projection.json"
~~~
