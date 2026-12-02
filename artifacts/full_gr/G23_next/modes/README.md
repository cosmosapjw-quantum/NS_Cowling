# Non-axisymmetric polar-led Cowling modes on the rapid BU sequence

We extend the earlier \(m=0\) pressure experiment to \(m=+2\) at finite rotation, using the stationary relativistic metric on the pinned G22 uniform \(n=1\) models (\(p=K\rho_0^2,\epsilon=\rho_0+p,K=100\) in geometric solar-mass units, central rest density .00128). The phase is \(\exp(im\phi-i\omega t)\); \(\sigma=\omega-m\Omega\) is the signed comoving angular frequency. The retrograde and prograde continuations at zero rotation have negative and positive \(\sigma\), respectively. Time is measured at infinity. Only the fluid is perturbed. The inertial-frequency sign change tests kinematics relevant to CFS; it gives no growth rate.

## Weak form and algorithm

Inherited [G21 Cowling weak equations](../../G21_cubic/finite_spin/README.md) use meridional coordinate displacements \(\xi^a\) and \(\xi^\phi=if\). In units \(G=c=1\), \(D=\sqrt{-g}\,n u^t\), \(g=h u^t e^{2\alpha}\), \(t=u^tu_\phi\), \(\ell=h u_\phi\), \(C_h=u^t/(hc_s^2)\), \(B=h u^t(g_{\phi\phi}+u_\phi^2)\), and \(d_\xi=D^{-1}\partial_a(D\xi^a)-mf\). For the polar-led parity \(\xi^R,f\) are even and \(\xi^z\) odd across the equator. At the axis the two helical pairs have \((\xi^R,f)\sim (R^{m-1},+R^{m-2})\) and \((R^{m+1},-R^m)\), and \(\xi^z\sim R^m z\). Multiplying those fields by polynomials in \(R^2,z^2\) satisfies regularity. The inherited physical-vacuum surface quadrature enforces vanishing surface term; displacements can move the surface.

After integrating the Euler equation by parts, the pressure-eliminated form is
\[
\langle(d_\zeta+\sigma t f_\zeta)(d_\xi+\sigma t f_\xi)/C_h -
\sigma[(\zeta^a\partial_a\ell) f_\xi + f_\zeta(\xi^a\partial_a\ell)]
-\sigma^2[g\zeta^a\xi^a+Bf_\zeta f_\xi]\rangle_D=0 .
\]
This yields \(K+\lambda G-\lambda^2 I\), with real symmetric \(K,G\), \(\lambda=\sigma r_e\), and positive kinetic weights \(g,B-t^2/C_h\). The nondimensionalization stays regular as spin tends to zero. Compression is a Gram form. The trial space uses Legendre polynomials restricted to each actual oblate star. Kinetic SVD removes directions below \(10^{-11}s_{\max}\). We retain rank in the output: the degree-12 BU8 space has 246 of 273 columns. The signed companion pencil is scanned on the finite range \(.025<|\lambda|<2\), \(|\mathrm{Im}\lambda|<10^{-8}\). Candidate selection uses the fluid profile. At zero spin the affine quadrupole \((\xi^R,\xi^z,f)\propto(R,0,1)\) provides the template. At later spins the preceding normalized kinetic-weighted profile is transported on a common fractional surface-ray and angular grid. This finite comparison depends on the stellar measure at each spin.

The five locked G22 models are solved at degrees 4,6,8,10 and quadrature 44; degree 10 additionally uses quadrature 56. Testing degree 6 or 8 solutions in the enlarged trial space produces a mass-dual residual normalized by \(\lambda^2\|u\|\). The independent quadrature check tests the degree-10 field from 44 nodes on 56 nodes. The BU4 maximum off-quadrature residual is \(7.55\times10^{-6}\). BU8's same-space residual on 56 nodes is \(1.86\times10^{-5}\), while richer degree tests remain larger (.043/.320 for the degree-8 retrograde/prograde candidates). Thus finite trial-space error matters.

## Frequency results and independent reference

The [Gaertig–Kokkotas 2008](https://arxiv.org/abs/0809.0629) time-domain Cowling calculation provides Fig. 11 BU curves. Its absolute frequencies are extracted directly from 17 original black vector-polyline centers by MuPDF. Axis ticks fix conversion to Hz. The PDF has SHA-256 3efaf3d361e0a52493afc83a7e4096aced8a28ebcadf095d460d3d0c98e9eea9. Use the higher comoving magnitude curve for the counter-rotating branch with their \(e^{+i\sigma t+im\phi}\) sign; here it has negative signed frequency. At actual G22 spins, linear interpolation between chart samples supplies the external comparison after branch selection. Chart coordinates have finite graphical resolution and do not give a controlled uncertainty for the historical PDE solution.

| Model | Spin Hz | Computed signed \(\sigma/(2\pi)\), Hz | GK08 signed chart-interpolated Hz | Computed inertial Hz |
|---|---:|---:|---:|---:|
| BU0 | 0 | −1882.950, +1882.950 | −1878.86, +1878.86 | −1882.950, +1882.950 |
| slow1 | 109.887 | −1957.274, +1795.809 | −1947.65, +1784.50 | −1737.499, +2015.583 |
| slow2 | 220.287 | −2018.458, +1695.521 | −2010.72, +1684.29 | −1577.884, +2136.096 |
| BU4 | 673.257 | −2065.602, +1116.286 | −2081.66, +1122.17 | −719.088, +2462.800 |
| BU8 | 850.893 | −1709.061, +733.531 | −1749.57, +744.23 | −7.276, +2435.317 |

BU0 agrees with the previously solved \(m=0,\ell=2\) Cowling quadrupole frequency, testing spherical \(m\) degeneracy to the published table precision (1882.95 Hz). BU8's retrograde inertial frequency is sensitive to subtracting two large terms: a 40.5 Hz discrepancy in the comoving magnitude with the reference dominates its 7.3 Hz distance to zero.

To resolve branch tracking, intermediate.py uses the archived RNSID executable and original material/normalization contract to generate 10 new \(401\times201\) background snapshots between the locked points (coordinate axis ratios .95 down to .605), plus 8 near-BU8 mesh controls at 101/201 radial nodes. These make 15 main-sequence samples including the five pinned models. Every generated packet, manifest, and raw stdout has a retained SHA-256. Data can be regenerated from the G22 archive.

Dense-sequence tracking exposes ambiguity beyond axis ratio .75. For the retrograde branch at BU8, degrees 8,10,12 give inertial frequencies \(-7.253,-7.276,-7.272\) Hz; all three from the .605 point have adjacent weighted overlap squared .9965. At degree 10 the independent 101/201 equilibrium meshes give \(-7.974,-7.533\) Hz. For the prograde branch at BU8 the same degree tracks select \(2459.287,2701.285,2685.396\) Hz. At .70 the degree-12 adjacent overlap squared drops to .159, and another root has .144. These assignments enter the comoving inertial band and pressure character is distributed among nearby oscillations. The five-packet candidate at +2435 Hz was chosen by the coarser (six-degree) template path. Its local agreement with GK08 does not settle the dense-sequence adiabatic identity. All candidates and quantitative assignment diagnostics are retained.

## Time evolution

On the same spatial degree-6 basis the time equation is \(\ddot x+iG\dot x+Kx=0\) in \(\tau=t/r_e\). For \(w=(K^{1/2}x,\dot x)\) the first-order generator is anti-Hermitian. Thus \(\|w\|^2= x^\dagger Kx+\dot x^\dagger\dot x\) is conserved and the implicit midpoint map is unitary. Initialise the affine quadrupole with zero velocity, evolve the projected velocity observable and rank separate signed spectral peaks without supplying eigensolver roots. Three runs per BU0, BU4 and BU8 vary timestep (.08/.04) and duration (1600/2200 in scaled time). The largest relative energy drift is \(3.67\times10^{-12}\). Midpoint phase relation \(\lambda=2\tan(\lambda_{\rm discrete}\Delta\tau/2)/\Delta\tau\) corrects peak frequencies. At BU0 and BU4 the degree-6 dominant signed peaks agree with the companion pencil within .001 Hz. At BU8 the strongest positive peak is approximately 733.7 Hz (the local prograde pressure-rich candidate), while the \(-1708.29\) Hz retrograde candidate is a weaker peak than the additional \(-1969.86\) Hz pressure-rich root. This is independent temporal integration/extraction on the same spatial operator. The separately discretized relativistic metric-fluid PDE remains open.

## Replay

From the root with the normal project Python environment and single BLAS worker:

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
b=/home/cosmosapjw/ns_cowling_wt/backups/full-gr-general-modes-v1-20261201/G22_300e1d91
d=artifacts/full_gr/G23_next/modes
# choose an empty scratch path RUN and extract the already preserved PDF
mkdir -p "$RUN"
tar -xOf "$b/../G23_development_e5a7d2a9/sources.tar.gz" ./0809.0629v1.pdf > "$RUN/0809.pdf"
python3 "$d/pressure.py" "$b/packets" "$RUN/pressure.json"
python3 "$d/intermediate.py" "$b/G22_local_external_sources_build_runs.tar.gz" "$b/packets" "$RUN/generated" "$RUN/intermediate.json"
python3 "$d/track.py" "$b/packets" "$RUN/generated/packets" "$RUN/intermediate.json" "$RUN/track.json"
python3 "$d/ivp.py" "$b/packets" "$RUN/ivp.json"
python3 "$d/figure.py" "$RUN/0809.pdf" "$RUN/pressure.json" "$RUN/track.json" "$RUN/figure.json"
~~~

The authoritative G22 source/build archive SHA is d69a60e8982f0eb04badb6c10c18672a2418a9c02f26546719391ac794cae657. Equilibrium byte receipts are independent of output path. Raw results retain no generated model binaries or field arrays in the repository. This work supports G23 independent operator/IVP development evidence at a fixed-metric level. A coupled two-dimensional tensor-fluid system with outgoing boundary and converged physical mode identity is required for formal full-GR acceptance.
