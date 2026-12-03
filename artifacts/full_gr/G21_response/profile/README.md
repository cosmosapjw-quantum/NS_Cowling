# Recovering \(\kappa\) from the plotted vorticity

At \(C=GM/(Rc^2)=0.15\) the secondary \(m=2,n=1\) frequency printed in the LFA preprint is encoded in its published fluid and metric profiles. A wrong number in the accompanying prose alone cannot reconcile the illustrated mode with the conserved-current eigenfrequency. The calculation uses the original Xmgr centerlines, the barotropic TOV star, and the first-order Hartle dragging field. No mode eigenfunction from the G21 solver enters the inversion. The prior continuity-row measurement and the present two dynamical vorticity rows probe different equations on the same primary data. [LFA v1, Eqs. (19), (21), (22) and §III](https://arxiv.org/abs/gr-qc/0210102v1) · [Continuity and metric measurements](../../G21_cubic/profile/README.md)

## A surface measurement

Use the paper’s real leading-order displacement functions, \(m=2\), signature \((-+++)\), \(x=r/R\) in areal radius and positive \(\kappa=-\omega_{\rm co}/\Omega\). Define \(w=(\Omega-\omega_{\rm drag})/\Omega\), \(Q_j=\sqrt{(j^2-m^2)/(4j^2-1)}\), and \(T=w'+2w/x-2\Phi' w\), with prime denoting \(d/dx\). The \(\ell=2\) angular equation gives
\[
 6\kappa(U_2+h_2)=4 w U_2+2 Q_3(x T W_3+8 w V_3).
\]
The \(W_3\) term vanishes exactly at the regular surface. With the paper’s \(U_2(1)=1\) normalization the observable is
\[
 \kappa=\frac{w(1)[4+16Q_3 V_3(1)]}{6[1+h_2(1)]}.
\]
All quantities are dimensionless. The stellar exterior fixes \(w(1)=1-2GI/(c^2 R^3)\) through regular Hartle integration and vacuum matching. For \(n=1\) we use \(p=K\rho_0^2,\ \epsilon=\rho_0 c^2+p\). The \(n=0\) control uses the analytic Schwarzschild interior and numerical dragging.

| Preprint secondary | \(V_3(1)\) | \(h_2(1)\) | \(w(1)\) | Inferred \(\kappa\) | Preprint | G21 conserved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| \(n=0\) | −0.214286 | 0.00059286 | 0.8611323 | 0.3878711 | 0.3879 | 0.3879372 |
| \(n=1\) | −0.189429 | 0.00087143 | 0.9068442 | 0.4310470 | 0.4313 | 0.4331878 |

The axes give \(0.6/1400\) per ordinate unit of \(V_3\) and \(0.03/1400\) per unit of \(h_2\). Their surface samples occur at the identified radius itself. Let both ordinates vary independently by at most one drawing unit. Evaluating all four corners gives \([0.4306464,0.4314476]\) for \(n=1\). Three units (one plus half of a four-unit pen stroke) widen this to \([0.4298452,0.4322489]\). At the measured \(h_2,w\), the printed 0.4313 requires moving \(V_3\) by 0.65 drawing units, while 0.4331878 requires 5.47. The latter would alternatively require \(w(1)=0.9113481\) at the displayed \(V_3,h_2\). These are deterministic drawing-coordinate allowances for the adopted background and normalization. They do not describe the numerical error of LFA's unpublished solver.

## Interior equations and opposite parity

For each radial sample of Eq. (21) write \(D_i\kappa=N_i\) and estimate \(\kappa=(D^\mathsf{T}N)/(D^\mathsf{T}D)\) over \(0.15\le x\le0.93\). This form remains well defined across individual radial nodes. At \(\ell=m,m+2\) on the secondary branch all neighboring polar fields needed by the equation are printed. At \(\ell=m+1\) on the polar-led branch both adjacent polar harmonics are available. Three radial windows and both native drawing abscissae and nominal \(j/100\) are recorded.

For Eq. (22) multiply by \(\psi=[1-((2x-a-b)/(b-a))^2]^3\) on each shell. Integrate derivatives of \(e^{-2\Phi}f\) or \(w e^{-2\Phi}f\) by parts. Each shell yields \(A_j+\kappa B_j=0\). Normalize both moments by the integral of the sum of absolute field contributions to both coefficients. Five overlapping shells then give \(\kappa=-B^\mathsf{T}A/(B^\mathsf{T}B)\). Xmgr trace endpoints, tick scales and the factors \(5,10\) on displayed harmonics come from the respective panel axes and labels. A monotone cubic interpolant connects vertices. Five Gauss points in each interval of length .01 integrate the shell fields. The panels with the narrowest range clip beyond the final integration radius.

| \(n\), parity | Printed | Eq. (21), lowest \(\ell\) | Eq. (21), \(\ell=4\) | Eq. (22), lowest \(\ell\) |
| --- | ---: | ---: | ---: | ---: |
| 0, axial | 0.3879 | 0.387941 | 0.387755 | 0.387688 |
| 0, polar | 1.028 | 1.028170 |   | 1.027657 |
| 1, axial | 0.4313 | 0.431134 | 0.431399 | 0.430789 |
| 1, polar | 0.9068 | 0.906909 |   | 0.906638 |

The Eq. (22) estimate is sensitive to moment cancellation. Individual \(n=1\) axial-shell quotients range from 0.428989 to 0.431339. The fit uses the moments themselves and retains their signs and denominators in the receipt. On the \(n=1\) axial branch, the preprint's measured shape has a vorticity frequency near 0.4313 while its \(W,V\) violate the conserved radial flux. Their joint occurrence localizes the discrepancy beyond a frequency-only misprint under the printed field definitions. This establishes a property of the preprint data at .15. The frozen .165 comparison, the generating solver and the journal’s numerical table still require separate evidence. Whole-profile rescalings, discretizations and the rest-density derivative hypothesis are discussed in the linked continuity study.

A manufactured regular polynomial vector exercises every term on both backgrounds and in both parities. The new pointwise algebraic coefficients agree with the existing strong rows to \(3.3\times10^{-15}\) absolute. The weak Eq. (22) moments agree to \(1.3\times10^{-16}\) after normalization against integrals of the independently coded strong rows. This is an implementation check of the moment reduction. The low-order vorticity balances and primary plot readings supply the physical discriminant.

## Replay

The original arXiv TeX archive has SHA-256 `4ebe88a67d650637f95f2abaddf3cf0cbd3f566743e4a4c886c7743b13384dc4`. The local `G23_development_e5a7d2a9/sources.tar.gz` backup contains it as `./gr-qc_0210102v1.tar.gz`. The script compares the measurements with the existing leading-mode continuation after reconstructing the frequencies. The source archive is consumed read-only. [Original vector graphics](https://arxiv.org/src/gr-qc/0210102v1)

```sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
dir=artifacts/full_gr/G21_response/profile
python3 "$dir/invert_vorticity.py" "$LFA" /tmp/g21-vorticity.json
cmp /tmp/g21-vorticity.json "$dir/results.json"
```
