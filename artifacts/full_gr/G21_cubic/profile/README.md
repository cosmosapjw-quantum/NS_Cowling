# Which continuity equation do the published hybrid profiles satisfy?

At \(C=GM/(Rc^2)=0.15\) the displayed axial-led secondary *and* an independent polar-led mode of the \(n=1\) polytrope track a modified continuity row. The same analysis of their \(n=0\) controls tracks the printed physical row. We measured this from the authors' original vector paths. The measurement uses neither a frequency fit nor eigenfunctions from the G21 solver. The four principal \(n=1\) results support a reference inconsistency under the paper's displacement definitions. The unavailable original solver and the pre-plot arrays leave the location of the inconsistency unresolved. [LFA, the original preprint and figures](https://arxiv.org/abs/gr-qc/0210102)

## Shell calculation

Take \(x=r/R\) in Schwarzschild areal radius and \((-+++)\). Let \(A=(\epsilon+p)e^{\Phi+\Lambda}\) with \(\epsilon,p\) in the same energy-density units, and let \(W_\ell,V_\ell\) be the radial and angular displacement coefficients with their common normalization. Barotropy and hydrostatic equilibrium give \((\epsilon+p)e^\Phi \propto n_b\). Baryon conservation and LFA Eq. (19) imply
\[
 (xA W_\ell)' - \ell(\ell+1) A V_\ell=0 .
\]
All primes below refer to \(x\). Consider adding \(\beta\,xA\Phi' W_\ell\) to the left side. \(\beta=0\) is the physical row. For the \(n=1\) rest-density polytrope \(\epsilon=\rho c^2+p\), replacing \(\epsilon'\) by \((\rho c^2)'\) only in the row for \(A'/A\) adds \(-p'/(\epsilon+p)=\Phi'\), hence \(\beta=1\). The same replacement in a constant-density star gives \(\beta=0\). This is a diagnostic parameter without a new material interpretation.

For each interval \([a,b]\), set \(z=(2x-a-b)/(b-a)\) and \(\psi=(1-z^2)^3\). Integration by parts gives the linear observable
\[
 B_j+\beta G_j =
 \int_a^b A[-x\psi'W_\ell-\ell(\ell+1)\psi V_\ell
                         +\beta\,x\psi\Phi'W_\ell]\,dx .
\]
Both terms are divided by the integral of the sum of the absolute values of the first two integrands. Least squares through the origin then estimates \(\beta\). The six tests span \([.12,.62],[.22,.72],[.32,.82],[.42,.92],[.50,.96],[.12,.95]\). They overlap and are not independent statistical observations. Each includes both \(W_\ell,V_\ell\) from one panel, which share the same label gain. Their common sign or scale cancels.

The inputs are the explicitly labelled, continuous centerlines in source-archive members f10a/b.eps and f15a/b.eps. These are the polar fluid panels of the axial-led and polar-led stars. The \(n=1\) axial-led panel is printed Fig. 7 in the PDF; the TeX internal figure keys and member names follow a different numbering. Red gives \(V\), blue \(W\). Display gains of ten on the higher harmonics multiply both fields of the pair. Each trace has 101 vertices except for one clipped terminal segment of f15b. Every support ends before that clip. Integer ordinates are read directly from Xmgr's drawing commands. Horizontal ticks fix \(x=(X-434)/1680\). The encoded coordinates of the plotted samples differ by less than one drawing unit from \(x=j/100\) apart from the clipped endpoint. The shell integrals use six Gauss nodes per subinterval of length 0.01. A separately integrated relativistic TOV model supplies the \(n=1\) background. The \(n=0\) test uses the analytic Schwarzschild fluid interior.

| Family | \(\ell\) | \(\hat\beta\), \(n=0\) | \(\hat\beta\), \(n=1\) | \(n=1\) RMS defect at \(\beta=0\) | \(n=1\) RMS defect at \(\beta=1\) |
|---|---:|---:|---:|---:|---:|
| axial-led secondary | 3 | −0.013 | 0.977 | 0.0251 | 0.0015 |
| axial-led secondary | 5 | −0.020 | 0.971 | 0.0236 | 0.0013 |
| polar-led | 2 | −0.034 | 0.985 | 0.0315 | 0.0005 |
| polar-led | 4 | +0.009 | 0.994 | 0.0286 | 0.0008 |

These nominal values use monotone cubic interpolation on \(j/100\). Switching among the native \(X\) values, linear, cubic, monotone cubic, and every second point gives \(n=1\) estimates in [0.965,1.011] over all four rows. The small polar amplitudes of the sectoral mode in f5a/b give \(\hat\beta=-0.895,0.732\) respectively; its \(n=0\) coefficient is poorly identified. These two control profiles are in the results but excluded from the principal four-row statement.

## Coordinate error, scaling and independent metric checks

For an envelope calculation, treat each trace as piecewise linear on its nominal sampling grid. The integral is an explicit linear functional of *all* vertex ordinates. For each \(\beta=0,1\) we used linear programming to find the smallest \(t\ge0\) such that **one common set of perturbed vertices** satisfies all six moments. Each ordinate may move independently within \(t\) plus its adjacent-slope allowance for one unit of horizontal-coordinate error. This allowance models bounded field error on the fixed grid; it does not certify an arbitrary underlying curve between printed samples. The widths below are in original Xmgr drawing units. One unit is a conservative rounding allowance, and three units add half the four-unit stroke to that allowance. The exact path centerlines are available, whereas the unknown authors' discretization and extraction errors have no certified bound.

| \(n=1\) mode and component | Minimum \(t\) at \(\beta=0\) | Minimum \(t\) at \(\beta=1\) |
|---|---:|---:|
| secondary \(\ell=3\) | 1.22 | 0 |
| secondary \(\ell=5\) | 1.80 | 0 |
| polar-led \(\ell=2\) | 2.65 | 0 |
| polar-led \(\ell=4\) | 3.36 | 0 |

All four printed centerlines distinguish the two candidates at the one-unit allowance. The polar-led \(\ell=4\) row retains the separation at three units. In the uniform-density polar-led \(\ell=2\) control the reverse comparison requires 3.57 units to impose \(\beta=1\); the printed row with \(\beta=0\) fits within the horizontal allowance. Four synthetic examples on the same \(n=0,1\) backgrounds, with analytic \(W\), prescribed \(\beta=0,1\), derived \(V\), and integer quantization recover the true row with corrections below 0.10 ordinate units at fixed \(x\). These checks assess the method and the finite vector data. They are not error bars on the original reference calculation.

Allowing \(V\) an additional relative gain and fitting that gain with \(\beta\) gives \(0.974\le\hat\beta\le0.991\) for the four principal \(n=1\) cases, with gains 0.9987–1.0019. Fitting a gain *alone* at \(\beta=0\) requires gains 0.925–0.935 although the curves carry identical relative label gains. Fitting an additional common power \(x^p\) to the differential row is more ill-conditioned; the per-shell sensitivities, column correlations and two-parameter values are retained.

Since the extra row term can be absorbed in \(W,V\mapsto e^\Phi(W,V)\), the continuity equation alone cannot tell whether the code or the plotted variable definitions caused the discrepancy. Two independent field equations constrain simple plotting explanations in the secondary \(n=1\) panel. LFA Eq. (18) fixes \(H_{1,\ell}\propto -x(\epsilon+p)e^{2\Lambda} W_\ell/[\ell(\ell+1)]\). We fit an overall amplitude to the **separate** vector path of \(H_1\) for each trial. The relative shape residual with raw \(W_{\ell=3,5}\) is 0.00645, 0.00485. Multiplying the fluid fields alone by \(e^\Phi\) increases those residuals to 0.02865, 0.02797. Alternatively, scaling **all** metric and fluid fields by \(e^\Phi\) worsens the weak axial Einstein Eq. (20) test at \(\ell=2\) (normalized RMS 0.00440 → 0.01276) and \(\ell=4\) (0.0307 → 0.0439). The \(\ell=4\) metric curve has a small amplitude. These tests constrain the two stated rescalings; they cannot reconstruct an arbitrary undocumented field or processing convention.

The calculations explain why two correct discretizations of the printed equations can converge and still miss the designated frequency. The physical and modified rows and the benchmark frequencies remain distinct. Attribution to a particular historical source statement would require additional evidence.

## Replay

From the repository root with NumPy and SciPy, set LFA to the original gzip-compressed TeX archive (SHA-256 4ebe88a67d650637f95f2abaddf3cf0cbd3f566743e4a4c886c7743b13384dc4). A copy is in the verified G23_development_e5a7d2a9 source bundle, member ./gr-qc_0210102v1.tar.gz. The original archive is also available from [arXiv source v1](https://arxiv.org/src/gr-qc/0210102v1).

```bash
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
p=artifacts/full_gr/G21_cubic/profile
python3 "$p/figure_continuity.py" "$LFA" /tmp/g21-figure-continuity.json
python3 "$p/envelope.py" "$LFA" /tmp/g21-figure-envelope.json
cmp /tmp/g21-figure-continuity.json "$p/results.json"
cmp /tmp/g21-figure-envelope.json "$p/envelope.json"
```
