# G19 stratified low-frequency polar anchor

The fixed smooth analytic EOS, central enthalpy 0.15, frozen composition, angular degree 2 and exp(−iωt) convention are taken from the G19 low_g_probe request. The final installed public solver recovered one simple polar pole in the off-cut disk of radius 0.00005 in k=ωM/c. The displaced seed was 7e−8 above the historical real part with imaginary part −4e−13. Parent and local tile both counted one. The result required 150319 native operator evaluations. Its empirical rate field still reports DAMPING_UNRESOLVED. The independent finite-model assessment below supplies the requested same-model spectral comparison. The local branch has no established global family/overtone assignment.

## Real-frequency flux estimator

Write x=r/M and Y=(R/M)(dZ/dx*)/Z, where dx*/dx=(1−2/x)⁻¹. On the positive real k axis, the Zerilli potential is real and the radial current J=Im(Z* dZ/dx*) is constant. An outgoing solution normalized to exp(ikx*) at infinity has J=k. We start at x=R/M+L/k from the inverse-radius outgoing expansion, evaluate its current there and integrate the unstripped Zerilli equation inward on the real axis. Then Im Y=(R/M) J/|Z(R)|². This restores the very small absorptive part through the conserved flux instead of subtracting nearly co-linear complex vectors.

The interior uses G14's separate radial-coordinate GL6 discretization of the LD equations and logarithmically graded meshes at the center and surface. At real k the matched stellar matrix has four real rows and one complex outgoing row. Its determinant splits exactly by linearity into F+iG. F uses the real boundary row, G the imaginary row. The code evaluates these determinants separately in binary64 and again at 45 digits on the same propagated matrices. It solves the real standing-wave zero F(k₀)=0 and samples F,G at symmetric offsets. A quartic local analytic interpolant supplies the complex pole correction. For a weakly radiating isolated root the first estimate Im k=−G/F′ follows from the linearized dispersion relation. All runs compare this estimate, the full complex Newton correction and the quartic root. The final widths are finite-stencil estimates, conditional on local smoothness and isolation. No full-interior multiprecision solve or rigorous analytic error bound is claimed. The flat-space exact outgoing spherical-Hankel case independently checks flux normalization, sign and differential coordinates.

## Numerical result

At 144 cells on each side the flux/GL6 estimate is ω=(639.17736121419 − 2.39660184779e−10 i) rad/s. The final installed package returns (639.17736152372 − 2.37407461761e−10 i) rad/s. The imaginary discrepancy 2.2527230e−12 rad/s fits the unchanged 2.3962476e−12 target including the independent reference's five-indicator allowance of 4.67377e−14. The two imaginary estimates differ by more than the reference's narrow internal interval. The latter describes the reference's measured sensitivity; it is not a portable error bar on the direct public solver.

Eight source-matched runs cover two mesh refinements, changed background, center and surface cuts, real-axis outgoing distance/tolerance, and a joint change. G16's component accounting yields real and imaginary indicator sums of 7.25148e−6 and 9.34754e−15 rad/s. The five-indicator imaginary interval is [−2.3970692e−10, −2.3961345e−10] rad/s. Replaying the installed request and comparing to this estimator passes both frozen accuracy targets. This supports admission of the fixed stratified_g representative. It neither infers a validated damping API for other inputs nor counts other modes. The earlier G16 direct-matching estimate remains a distinct result.

The 48-cell pilot did not bracket the real zero in the predeclared small window, as recorded in coarse48.log. Its frequency/width was not scored. The 96, 144 and 192 cell roots do bracket consistently. Because the source checkout was in concurrent development, the final wheel and its worker receipt are the authority for the public result.

From the repository root (D is this directory, V the installed interpreter, RUN a new raw output directory):

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=python_frontend python3 "$D/flux_width.py" --case full --output "$D/transfer.json"
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$V" -I "$D/public_case.py" "$RUN" "$D/installed.json" --require-installed
    PYTHONPATH=python_frontend python3 "$D/assess.py" "$D" --public "$D/installed.json" --output "$D/installed_budget.json"
    PYTHONPATH=python_frontend python3 -m pytest -q "$D/test_flux.py"
