# Independent BU sequence anchors and the limits of a spherical full-GR offset

## Model identity and literature provenance

The benchmark is a uniform n=1 rest-density polytrope with \(p=K\rho_0^2,\ \epsilon=\rho_0+p\) in \(G=c=M_\odot=1\), \(K=100\), \(\rho_{0c}=0.00128\), constant central log enthalpy \(\ln(1.256)\), and the coordinate axial ratio \(q=r_p/r_e\). These are the model parameters in G22 and both independent numerical-evolution studies:

- Font et al., *Phys. Rev. D* **65**, 084024 (2002), [arXiv:gr-qc/0110047v1](https://arxiv.org/pdf/gr-qc/0110047v1), §§IV A and V B, Table IV and Eq. (21). Exact source PDF SHA-256 is 5c77dd2a89deaa46b60f0ce8afa872a465be876727fef1bcc05102cb7f2ccaf8. This is coupled relativistic spacetime-fluid evolution (fixed metric outer boundary for the rotating tests). Their estimate of F from two excitation procedures agrees to 2%, while the high-spin H1 uncertainty is several percent. The quoted displayed digits do not give an independent per-row error interval.
- Zink, Korobkin, Schnetter & Stergioulas, [arXiv:1003.0779v1](https://arxiv.org/pdf/1003.0779v1), Table I and §§III A–B. SHA-256 542a3730a747539aab61ebabddcb955ba85fe8e2b31d694f393115a05d3c7f44. Nonlinear full-GR generalized harmonic evolution at small perturbation amplitude plus separate Cowling evolutions. BU7 has q=.65, M=1.666, and their model-specific \(\Omega/\Omega_K=.850\). The corresponding 401x201 RNSID model here yields M=1.66562936, \(\Omega/\Omega_K=.84965051\), and spin 829.97537 Hz. Font's ratio normalizes to the *sequence* endpoint angular frequency 5363 rad/s; the 0.974 near q=.65 is therefore compatible with Zink's model-specific definition. Both normalizations are retained in the ledger. A separate source inconsistency occurs at Font q=.825: its reported sequence ratio .789 disagrees with our same-q value .74307, whereas all other nonzero ratios differ by at most .00162. The q=.825 comparison is therefore conditioned on the published axis-ratio label, with the spin identity unresolved.
- Gaertig & Kokkotas, [arXiv:0809.0629v1](https://arxiv.org/pdf/0809.0629v1), axisymmetric Cowling Tables II–III. The exact BU7 F value is 2456 Hz. Zink §III B cites it as 2546 Hz (in the v1 PDF), whereas its own Cowling evolution gives 2491 ± 50 Hz. This citation discrepancy affects the apparent agreement by 90 Hz. The direct primary document is already pinned in G23 development (SHA-256 3efaf3d361e0a52493afc83a7e4096aced8a28ebcadf095d460d3d0c98e9eea9).
- Krüger and Kokkotas, [arXiv:2008.04127v2](https://arxiv.org/pdf/2008.04127v2), already archived in G23 (SHA-256 546051db44210bde5c21fa6fbcd4d53e9de579bf938181c292be5a6744c5ef1e), Tables VI–VII, supplies independent \(m=\pm2\) full-GR linear IVP measurements. Zink BU7 nonaxisymmetric tests quoted in §III B are *Cowling* only; Zink's separate full-GR nonaxisymmetric f results for sequences S and C have different central densities/EOS. The recent Yu–Melatos BU6 r-mode source is already analyzed in G21_cubic/relativistic and provides one finite spin, outside the f-mode sequence compared here.

## BU0 full-GR radial anchor

In the spherical model, with areal radius \(x=r/R_0\), displacement \(\zeta=r^2e^{-\Phi}\xi\), and \(\lambda=(\omega R_0/c)^2\), the adiabatic radial Sturm–Liouville equation is
\[
 (P\zeta')'+(Q+\lambda W)\zeta=0,\quad
 P=\frac{(\epsilon+p)c_s^2 e^{\Lambda+3\Phi}}{x^2},\quad
 W=\frac{(\epsilon+p)e^{3\Lambda+\Phi}}{x^2},
\]
\[
 Q=\frac{(\epsilon+p)e^{\Lambda+3\Phi}}{x^2}R_0^2
 [(\partial_r\Phi)^2+4\partial_r\Phi/r-8\pi p e^{2\Lambda}],
\]
where \(c_s^2=dp/d\epsilon\) dimensionless, and primes on \(\zeta\) refer to \(x\). This follows from the relativistic spherical radial Euler-Einstein reduction and the TOV identity \(p_{,r}=-(\epsilon+p)\Phi_{,r}\). The rest-density EOS is used directly. Regularity requires \(\zeta\sim x^3\) and the physical-vacuum surface yields \(P\zeta'\to0\). The variational form is diagonalized in the \(x^3 P_k(2x^2-1)\) basis with Gauss quadrature (orders 96/140/200); independent roots are then computed from the displacement \(\xi/R_0\) and traction \(\Delta p/(\epsilon_c+p_c)\) first-order system by inward/outward DOP853 shooting in enthalpy, with decreasing endpoint cuts and matching at 45% central enthalpy. The fundamental and first overtone have 0/1 nodes in the variational fields.

| branch | Ritz (Hz) | shooting (Hz) | Font Table IV (Hz) |
|---|---:|---:|---:|
| F | 1442.513049325 | 1442.513049325 | 1450 |
| H1 | 3954.049011403 | 3954.049011405 | 3958 |

There is a common TOV background with \(R_0=14.1543724335\) km, \(M=1.4001597295 M_\odot\) between the two methods. Their last roots agree to \(1.7\times10^{-9}\) Hz absolute. The preceding G23 spherical polar result of 1578.255778 Hz supplies the separate \(^{2}f\) anchor.

## Rotating-sequence test

Native RNSID regenerates 24 equilibrium fields (twelve q values and two 201/401 resolutions). This includes both endpoints of each literature comparison. The original G22 binary identity must match before execution; the new raw output, binary packet and manifest identities are recorded. The three overlapping G22 401 grids BU0/BU4/BU8 have exactly the original packet bytes. With the prior G23 variational axisymmetric fixed-metric solver we compute the frequencies with polynomial degrees 6,10,12, identify displacement character by the same kinetic template rule, and retain the runner-up overlaps and a stronger-space residual. Degree-6 201→401 background changes on the ten Font ratios are at most 0.331 Hz across both modes. For BU7 the relative degree-10-on-degree-12 residuals are \(1.78\times10^{-4},4.15\times10^{-4}\), respectively for F and \(^{2}f\); the template character squared overlaps are .534 and .608. For BU8 residuals grow to .00345 and .05464 as the characters mix. The method provides numerical estimates of these branches with unresolved rapid-end eigenfunction accuracy.

Font Eq. (21) proposes transporting the known full-GR spherical F by the change of Cowling F along the sequence,
\[
 f_{\rm tr}(q)=f_{\rm GR}(1)+f_C(q)-f_C(1).
\]
The ansatz is equivalent to assuming the GR minus Cowling frequency difference is constant with spin. It has a concrete small-spin criterion: if \(f_{\rm GR}=a_0+a_2\Omega^2+\cdots\) and \(f_C=c_0+c_2\Omega^2+\cdots\) for the same m=0 branch, its leading error is \((c_2-a_2)\Omega^2\). Neither coefficient can be inferred from the spherical offset alone.

For Font's nine rotating rows, the maximum held-out F error is 27.4934 Hz (2.037%, q=.85). No fit to those rows enters the prediction. For q=.65 the prediction is within 0.841 Hz of Font's 1195 Hz and 9.841 Hz of Zink's independent 1204±40 Hz. Their error estimates are approximate Fourier/finite-grid widths, not confidence intervals.

| BU7 mode | Cowling here (Hz) | transferred spherical offset (Hz) | Zink Cowling (Hz) | Zink full GR (Hz) |
|---|---:|---:|---:|---:|
| F | 2437.785 | 1194.159 | 2491 ± 50 | 1204 ± 40 |
| \(^{2}f\) | 1707.114 | 1402.420 | 1708 ± 20 | 1694 ± 35 |

The F comparison using original GK Table II yields a Cowling difference of -18.2 Hz. Zink's actual Cowling F differs by -53.2 Hz, slightly beyond its rough ±50 Hz estimate. The held-out \(^{2}f\) transfer error reaches -291.58 Hz, about 8.33 of Zink's published rough 35 Hz width, even though the direct Cowling \(^{2}f\) compares to 0.89 Hz. Thus the empirical F correction has a much narrower domain of applicability than a common metric-response prescription for all pressure modes. The result does not identify the mechanism in the missing dynamical metric, but rules out that particular constant offset on the matched BU7 quadrupolar endpoint at the quoted precision. The full numerical ledger includes the historical fixed 1246 Hz offset and actual shifts, and comparisons with original GK tables.

## Independent signed rotating reference

At m=+2 in the repo convention \(\exp(im\phi-i\omega t)\), transform the KK20 counter/co labels as \(f_{\rm in}=(-f_{\rm counter},+f_{\rm co})\). Use \(f_{\rm coframe}=f_{\rm in}-2f_{\rm spin}\). With the directly computed BU7/8 spin, KK20's BU7 counter branch of +11.3 Hz (the 300 ms evolution described under Table VII) corresponds to \(f_{\rm in}=-11.3\) Hz and \(f_{\rm coframe}=-1671.25\) Hz; BU8's -104 Hz corresponds to +104 Hz and -1597.79 Hz. The sign of the product of the two frequencies changes between the two models. A continuous same-family branch therefore crosses a zero inertial pattern speed for \(q\in(.60,.65)\), under the published signs. Secant interpolation in q gives 0.645100. Substituting BU8's reported grid values (-104.4, -103.0 Hz) and extrapolated -102.1 Hz moves this estimate over [.645018,.645117]. This is only sensitivity to the observed endpoint frequency variation. The true branch curvature, BU7 residual error, and actual neutral location remain unconstrained by this interpolation. No growth rate follows. Both other members of the m=+2 signed pairs and corotating shifts are in the result.

## Replay

From repo root with Python, NumPy and SciPy. The prior G22 build-run archive is the sole new executable/input dependency. The source papers provide numerical reference observations and are archived separately; no PDF transcription or downloading is needed by the scripts.

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_next/reference
python3 "$d/bu_transfer.py" "$G22_ARCHIVE" "$RUN" "$RUN/replayed.json"
cmp "$RUN/replayed.json" "$d/results.json"
python3 "$d/radial_shooting.py" "$RUN/replayed-shoot.json"
cmp "$RUN/replayed-shoot.json" "$d/shooting.json"
~~~

The archived results separate numerical solution of the rotating Cowling problem, independently solved spherical full-GR anchors, literature-observed rotating full-GR frequencies, and derived predictions and signed comparisons. The coupled rapidly rotating GR eigensystem and its complex poles are open.
