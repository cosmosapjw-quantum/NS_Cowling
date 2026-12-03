# Outgoing scalar exterior response on the rotating BU8 packet

The previous G23 experiment imposed a local Sommerfeld condition at a finite radius. Here a complex-frequency Dirichlet-to-Neumann (DtN) map propagates the outgoing massless scalar wave from a separable analytic exterior to the tabulated rotating G22 exterior. The measured stellar metric is used on the real shell, including its frame dragging and nonspherical coefficients. Beyond its join sphere the experiment uses a Kerr metric with the same \(M,J\), or a Schwarzschild comparison with the same \(M\). The scalar wave equation tests propagation governed by the same principal symbol as the Lorenz tensor wave equation. Tensor polarizations, lower-order curvature coupling and the Lorenz constraints require their own radiation map.

## Formulation

Use quasi-isotropic \(x=\bar r/r_e\), \(\mu=\cos\theta\) and the phase \(e^{im\phi-iWt'}\) with \(t'=ct/r_e\), \(W=\omega r_e/c\). In these coordinates the stationary metric has lapse \(N\), meridional factor \(A\), azimuthal factor \(B\) and dimensionless frame dragging \(\varpi\). The scalar weak form on the real shell is
\[
\int dx\,d\mu\,
  \left[
      NB x^2\,\overline{v_{,x}}u_{,x}
    + NB(1-\mu^2)\,\overline{v_{,\mu}}u_{,\mu}
    + \left(\frac{A^2N m^2}{B(1-\mu^2)}
       -\frac{A^2B x^2}{N}(W-m\varpi)^2\right)\bar v u
  \right].
\]
The inner boundary \(x_i=1.20\) lies outside the entire stellar surface. The angular projection uses orthonormal \(P_\ell^{|m|}\) with the even equatorial parity sequence \(\ell=|m|,|m|+2,\ldots\), and continuous quadratic finite elements in \(x\). The original packet supplies the fields throughout each real shell. The outer DtN condition at \(x_b\) matches the field and the scalar radial conormal \(NB x_b^2 u_{,x}\).

In the analytic Kerr cap use Boyer–Lindquist radius \(r=x+M+(M^2-a^2)/(4x)\), \(a=J/M\), and \(\Delta=r^2-2Mr+a^2\), with \(M,a\) in units of \(r_e\). Then \(NB x^2(dx/dr)^{-1}=\Delta\), so the conormal is \(\Delta u_{,r}\). In the angular basis diagonalize \(L^2-(aW)^2\mu^2\) to obtain the scalar spheroidal characteristic values \(\Lambda\) and the basis transform \(S\). With \(P=r^2+a^2\) the separated radial equation is
\[
(\Delta R')'+
   \left(\frac{(WP-am)^2}{\Delta}-\Lambda-a^2W^2+2amW\right)R=0 .
\]
The mode convention follows the spin-zero Kerr separation. [Glampedakis and Andersson](https://arxiv.org/abs/gr-qc/0102100)

Factor \(R=e^{iWr_*}v/r\) with \(dr_*/dr=P/\Delta\) and integrate the factored radial equation inward from \(r=r_b+L e^{i\vartheta}\), using \(v=1,\ v'=0\) at the finite endpoint. The ray rotates according to the sign of \(\mathrm{Re}\,W\) so \(\mathrm{Im}(W e^{i\vartheta})>0\), which selects the outgoing branch at infinity. The factored solution has a finite outgoing asymptote. The error associated with finite endpoint data is checked by changing \(L,\vartheta\). The resulting boundary operator is the projection of \(S\,\mathrm{diag}(\Delta R'/R)S^{-1}\) into the shell basis. For complex \(W\) the angular operator is complex symmetric, and the right eigenbasis inverse is used in the transform. Its independent flux check uses real \(W\).

For each unit input at the inner boundary, the reduced finite-element matrix solves for the shell field and the remaining weak-form row gives the inner outward conormal \(-NB x_i^2 u_{,x}\). The results contain the full complex response matrices and the first element \(D_{22}\) for the \(m=2\) calculation. The real-frequency flux identity is
\[
\mathrm{Im}_H D=-U_b^\dagger(\mathrm{Im}_H T_b)U_b,
\qquad \mathrm{Im}_H Q=\frac{Q-Q^\dagger}{2i},
\]
where \(U_b\) maps the inner data to the values at the outer join and \(T_b\) is its analytic outgoing impedance. The norm of the defect is divided by the outward flux norm. The smallest eigenvalue of the energy-scaled flux uses the sign of the real frequency.

## Numerical results

For the flat analytic cap the computed radial DtN agrees with the spherical Hankel value to \(2.13\times10^{-12}\) relatively over six \(\ell,W\) cases. Through an analytic Schwarzschild or Kerr shell the assembled response differs from direct inward evaluation across the full cap by at most \(3.96\times10^{-6}\) in the whole map and \(3.76\times10^{-8}\) in \(D_{22}\). The Kerr map at \(x_b=6\) changes by less than \(9.1\times10^{-13}\) for the tested ray length, angle and angular padding perturbations. Real-frequency flux closure has maximum relative error \(1.7\times10^{-13}\). The most negative small flux eigenvalue has magnitude \(6.1\times10^{-19}\), at the cancellation scale of the response from evanescent high harmonics. The exact frequency/azimuth reversal \(D_{-m}(-W^*)=D_m(W)^*\) is recovered within \(2.0\times10^{-18}\) relatively.

The table gives relative \(D_{22}\) variation about the \(x_b=8\) Kerr-joined BU8_401 value, holding the physical element length fixed at \(0.04r_e\) and using five harmonics on the shell.

| \(W\) | \(x_b\) | Sommerfeld | Schwarzschild cap | Kerr cap |
|---|---:|---:|---:|---:|
| \(1.15\) | 4 | \(3.05\times10^{-2}\) | \(1.68\times10^{-4}\) | \(7.26\times10^{-6}\) |
| \(1.15\) | 6 | \(1.32\times10^{-2}\) | \(4.67\times10^{-5}\) | \(1.99\times10^{-6}\) |
| \(1.15\) | 8 | \(7.74\times10^{-3}\) | \(1.94\times10^{-5}\) | reference |
| \(1.15-0.08i\) | 4 | \(6.26\times10^{-2}\) | \(3.45\times10^{-4}\) | \(1.61\times10^{-5}\) |
| \(1.15-0.08i\) | 6 | \(3.66\times10^{-2}\) | \(1.36\times10^{-4}\) | \(6.66\times10^{-6}\) |
| \(1.15-0.08i\) | 8 | \(3.17\times10^{-2}\) | \(7.98\times10^{-5}\) | reference |

The 120-to-180 element refinement at \(x_b=6\) changes \(D_{22}\) by at most \(9.52\times10^{-8}\) and the full five-band map by \(9.93\times10^{-6}\). The latter norm includes more strongly evanescent high harmonics. Increasing the angular bands from five to seven changes the retained map by at most \(3.54\times10^{-10}\). Changing BU8 packet sampling from 201 to 401 changes the diagonal by as much as \(6.53\times10^{-5}\), larger than the measured Kerr join-radius sensitivity. At fixed positive \(W\), reversing \(m\) changes the full map by 0.41–0.44%. Both outgoing caps match more closely in the matrix element between \(\ell=2\) inputs and outputs than the tested Sommerfeld condition. All comparisons use the stated \(W,m\) and analytically substituted far metric. A certified bound on replacing the true BU8 asymptotic metric is open. The saved one-sided jumps in weak-form metric factors at each join give a separate measure of the exterior approximation.

## Replay

From the repository root use the pinned G22 packets directory and a fresh output path.

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_transmission/radiation
python3 "$d/outgoing.py" "$G22_PACKET_ROOT" "$RUN/radiation.json"
cmp "$RUN/radiation.json" "$d/results.json"
~~~

The retained baseline counterpart is the [G23 finite Sommerfeld shell](../../G23_development/exterior/rotating_shell.py). The code uses its verified packet reader and metric and Legendre implementations. The independent data include the flat Hankel functions, real oblate angular characteristic values and the original Sommerfeld regression.
