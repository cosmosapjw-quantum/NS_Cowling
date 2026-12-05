# Finite-compactness Cowling r-mode comparison with an external time evolution

Chirenti & Jasiulek measured the sectoral \(m=2\) frequency by evolving fluid perturbations in relativistic Cowling on rotating \(n=1\) polytropes. Their comparison model uses \(R_V=14.15\) km, \(Q=GM/(c^2R_V)\), and \(\kappa_2\) multiplying \(\Omega^2/(\pi G\bar\rho)\), where \(\bar\rho=3M/(4\pi R_V^3)\). Their 2018 Figure 1 gives the five frequency curves from 100 to 500 Hz. Figure 2 fits \(\kappa_2=0.466-1.93Q+2.98Q^2\). We use the 2018 fits and images throughout. Their earlier 2016 preprint gives a different empirical polynomial and includes spins up to 700 Hz. The independent evolution and this calculation both use Cowling for the oscillations. Both include the stationary gravitational field. The paper inserts a full-GR intercept separately. [2018 article, §§3.2–3.3](https://doi.org/10.1093/mnras/sty203) · [2017 article](https://doi.org/10.1103/PhysRevD.95.064060)

## Radius and sequence

The papers specify equal volume for the sphere of radius \(R_V\). We could not establish the numerical integration measure from their text. We reconstruct two geometrically defined alternatives on the stationary slice of each RNS equilibrium.

- The proper spatial volume has \(V=4\pi\int_0^1 d\mu\int_0^{r_s(\mu)}e^{2\alpha+\beta}r^2\,dr\) in quasi-isotropic coordinates, with \(g_{\phi\phi}=r^2e^{2\beta}\sin^2\theta\). In the spherical limit \(R_V^3=3\int_0^{R_0}e^\Lambda r_{\rm ar}^2\,dr_{\rm ar}\). This exceeds the cube of the areal radius \(R_0\).
- The second volume is enclosed by the Euclidean isometric embedding of the convex stellar two-surface. Set \(\varpi=r_se^\beta\sin\theta\), \(E=e^{2\alpha}(r_s^2+r_{s,\theta}^2)\), and \(z_{,\theta}=-\sqrt{E-\varpi_{,\theta}^2}\) on the upper hemisphere. The induced surface metric is \(E\,d\theta^2+\varpi^2d\phi^2\). Thus \(R_V^3=\tfrac32\int_0^{\pi/2}\varpi^2|z_{,\theta}|d\theta\). This radius tends to \(R_0\).

The repo spin variable is \(\eta_A=\Omega^2 R_0^3/(GM_0)\) and its prior \(b_H=\partial_{\eta_A}\kappa|_{H_c}\) holds central log enthalpy fixed. Along the nearby curve of constant \(Q\), the chain rule gives
\[
 b_Q^{(A)}=b_H-\frac{d\kappa_0}{d Q_0}\,\partial_{\eta_A}Q\big|_{H_c},\qquad
 \kappa_{2,Q}=\frac34 b_Q^{(A)}\left(\frac{R_0}{R_{V,0}}\right)^3.
\]
Here \(M_0\) is the spherical gravitational mass. The variation of \(M\) and \(R_V\) in the normalization enters \(\Omega^2 R_V^3/(GM)\) only at order \(\Omega^4\). The derivative of \(Q\) comes from RNS via quadratic fits to the fixed-\(H_c\) spin series. The derivative of \(\kappa_0\) is evaluated with centered differences of independent harmonic Cowling problems and TOV quadratures. Across steps \(0.0004,0.0008\) in central enthalpy and the two radial/harmonic bases the peak spread in \(d\kappa_0/dQ_0\) is \(2.5\times10^{-5}\). Switching the RNS grid and fit window changes the inferred \(\kappa_{2,Q}\) by up to \(0.00427\). [Tangent and radius checks](results.json)

We also make new rotating models at fixed \(Q\) by varying central enthalpy at each prescribed axis ratio. The \(n=1\), cold \(\Gamma=2\) polytropic similarity sends \(M,R\mapsto\lambda(M,R)\), \(\Omega\mapsto\Omega/\lambda\), \(K\mapsto\lambda^2K\), and preserves \(Q\) and \(\kappa\). We apply this similarity to set \(R_V=14.15\) km. Maintaining both a dimensional radius and a specified \(Q\) amounts to allowing the dimensional \(K\) to vary along the sequence. It leaves the original fixed-\(K\), fixed-\(H_c\) results well defined in their own convention. Converted model frequencies in Hz use \(f=(\Omega R_V)c/(2\pi\,14.15~\mathrm{km})\). The sign convention is \(\kappa=-\omega_{\rm co}/\Omega\) for \(e^{im\phi-i\omega_{\rm in}t}\) and positive spin.

## Numerical comparison

| Baseline \(C_A\) | Radius | Spherical \(Q_0\), TOV | Tangent \(\kappa_{2,Q}\) | Direct 100–500 Hz \(\kappa_2\) | Fig. 1 100–500 Hz \(\kappa_2\) | Fig. 2 formula | Largest \(|\Delta\kappa/\kappa|\) vs Fig. 1 |
|---:|---|---:|---:|---:|---:|---:|---:|
| .150 | embedded | .150000 | .215485 | .234952 | .249490 | .243537 | .445% |
| .165 | embedded | .165000 | .205094 | .221007 | .234318 | .228668 | .342% |
| .150 | proper | .141817 | .182077 | .197647 | .259292 | .252215 | 3.31% |
| .165 | proper | .154853 | .169540 | .181400 | .244139 | .238580 | 3.64% |

The figure comparisons use each matched sequence's precise finite-mesh \(Q\), differing from the continuum value by at most \(1.3\times10^{-5}\). The 40 new RNS solutions meet their own compactness constraints within \(9.69\times10^{-10}\). At each model we solve the Cowling pencil at polynomial degrees 4 and 6. Mode selection maximizes the kinetic overlap with the sectoral toroidal displacement. Degree-6 squared overlaps exceed .834. The largest basis change in \(\kappa\) is .000430. At eight common axis-ratio tests the \(201\times101\) and \(401\times201\) degree-6 roots differ by up to .000039. These finite checks give no certified continuum bound. The 48/60-node volume quadrature changes the inferred radii by less than \(4.4\times10^{-11}\) on the finest fixed-\(H_c\) fits in the table. [Equilibria, roots, overlaps and spin-window fits](matched.json)

For the external test we extract the native Figure 1 image from the pinned preprint PDF and calibrate five \(Q\) and four \(\kappa\) axis ticks. A pixel corresponds to \(8.06\times10^{-5}\) in \(Q\) and \(2.26\times10^{-4}\) in \(\kappa\). At each required \(Q\) we recover the center of each colored curve from thin line segments on either side. The largest local RMS scatter in the displayed curve is .85 pixel. The five lowest-\(Q\) plotted marker centers move from \(Q=.11022\) at 100 Hz to .11497 at 500 Hz. Fixed-\(Q\) slices of the colored curves account for this horizontal drift. We interpolate the direct calculation in \(f^2\) at the same five frequencies. Using piecewise-linear instead of monotone cubic changes \(\kappa\) by at most .000195. Finite-frequency coefficients of both series fit a free intercept and slope. The difference of .0056–.0071 between the Figure 1 slope and the Figure 2 polynomial quantifies the distinction between these two external comparators. [Raster calibration and 20 comparisons](figure.json)

Allowing the rotation window into the fit raises the embedded-volume coefficient by .0195 at \(C_A=.150\) and .0159 at .165. This brings the direct Cowling slopes closer to the external ones, with a residual of .0086 and .0077 against Figure 2. The embedded-surface prescription yields closer agreement in the five actual frequencies than the interior-volume prescription for these two polytropes. The remaining differences may involve choices of shape/volume, interpolation, finite spin and discretization in both calculations. The numerical comparison cannot identify an undocumented choice in the external code or determine the dynamical full-GR cubic coefficient.

For the separate LFA leading-frequency discrepancy, the APS print contents identify a 23-page 2003 article. A publicly displayed 29-page item labeled with its journal title carries the 2002 arXiv v1 masthead. The publisher table for the secondary branch remains unverified. [APS print contents](https://journals.aps.org/prd/issues/68/12/deliverables/table-of-contents/print) · [Copy with preprint masthead](https://www.academia.edu/167939872/Rotational_modes_of_relativistic_stars_Numerical_results)

## Replay

Start from the repo root with the prior G21 generated equilibrium directory and the pinned CJ18 PDF. Their Fig. 1 and Fig. 2 caption coefficients also appear in arXiv source v2, SHA-256 `9388accf0e2480ab8b2d267922ac9ac80d4c42c585e0392d7c22075e96588ebf`, member `rmodes_lmxbs.tex` SHA-256 `27e9310059452f032ce652aa45e0e2a96cd3b0f70ac6ef1c95ce0011790480aa`. The figure extraction uses Poppler's pdfimages and Pillow. [arXiv PDF v2](https://arxiv.org/pdf/1711.05214v2)

~~~bash
source artifacts/full_gr/repair_20261202/test_env.sh
export PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G21_response/version
mkdir -p "$OUT"
python3 "$d/volume_sequence.py" "$GENERATED" "$OUT/results.json"
python3 "$d/matched_volume.py" "$GENERATED" "$OUT/temp" "$OUT/matched.json"
python3 "$d/figure_curves.py" "$CJ18_PDF" "$OUT/matched.json" "$OUT/figure.json"
for name in results matched figure; do cmp "$OUT/$name.json" "$d/$name.json"; done
~~~
