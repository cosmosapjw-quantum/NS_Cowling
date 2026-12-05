# G19 frozen-composition low-frequency polar branch

The G16 baseline for the G19 stratified-g fixture retained four unknown
contributions: background, regular-centre cutoff, interior controls, and
their joint interaction. This experiment runs the existing G16 local
complex-root and conditioning solver with the full set of variations on
the analytic EOS at central enthalpy 0.15. The model has frozen-composition
closure, ell=2 and a retarded outgoing exterior. The dimensionless coordinate
is k=omega M/c with geometric mass M in km and time dependence exp(-i omega t).
The base uses 64 exterior collocation points. Individual or joint refinements
use the G16 matrix controls including 112 exterior points, with a separate
complex-contour outgoing check and 40/80-digit same-grid exterior checks.

To replay from the repository root, run
`PYTHONPATH=python_frontend:. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 artifacts/full_gr/followup_20261202/g19_conditioning/low_g_budget.py`.
The G16 executable explicitly checks the hashes of the original native
kernels under the full-GR local backup root. All eight local complex
solutions meet the original residual checks. Comparison with the G14
GL6 benchmark verifies that every physical EOS field and numerical
background control is unchanged, and that radius and mass agree. The
prior endpoint implementation fix changed the byte-based identifiers.

| Quantity (rad/s) | Estimate | Empirical total indicator | Locked target |
|---|---:|---:|---:|
| Re omega | 639.177362868 | 1.682817566e-6 | 0.06391773629 |
| Im omega | -2.396247614e-10 | 4.416488682e-11 | 2.396247614e-12 |

No required component remains unknown. Surface-cut variation dominates the
real part. Independent GL6 real delta is 1.6544219e-6 rad/s. The damping
error exceeds its target by a factor of 18.43. The G16 search indicator
(3.56861e-11) and roundoff indicator (7.49822e-12) each exceed the imaginary
target. In particular, the real-valued magnitude of the complex residual
correction contributes to both components under the existing conservative
search rule. The exterior-ray shift in Im omega is only 2.18726e-13.
The five-indicator imaginary interval lies below zero, while the prescribed
accuracy requirement for a damping time still fails. No damping time is
reported. This fixture supports the real frequency at the stated controls;
the integrated G19 stratified-g admission remains withheld. Full independent
imaginary-frequency validation and improved full-BVP precision/polishing
remain open along with branch-family identification.
