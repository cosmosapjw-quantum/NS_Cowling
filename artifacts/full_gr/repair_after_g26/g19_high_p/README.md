# G19 high-frequency polar anchor

This test uses the distinct equilibrated high_p_probe case on the G19 analytic star, with exp(−iωt), ell=2. The installed worker counts and recovers one candidate in a disk of radius 0.00005 in k=ωM/c. It returns (70192.9647742873 − 2.26131068545e−10 i) rad/s after 176911 native operator evaluations. The numerical root remains unclassified by physical family and overtone.

The independent GL6 LD and real-axis Zerilli-current calculation is documented in ../g19_radial/README.md. Here Im k=−G/F′ alone is inaccurate: the complex Newton/analytic-stencil correction includes the derivative of the loss term. At 144 cells per interior side, the two width estimates are −5.81159e−10 and −3.18166e−10 rad/s. Moving the surface enthalpy cut from 1e−4 to 5e−5 changes the quartic estimate to −1.03793e−10 rad/s. This change greatly exceeds the frozen 8.43664e−12 rad/s imaginary-frequency target. Changing the exterior launch distance and tolerance changes it by less than 1e−19 rad/s. Thus the surface chart and conditioning of the small interior/outgoing overlap are actionable limitations on this fixture.

Using the same G16 aggregation, the real frequency is empirically resolved (indicator 0.05254 rad/s versus 7.01927). The imaginary indicator 8.27284e−10 rad/s exceeds the target and its five-indicator interval contains zero. The installed/reference comparison accordingly returns REFERENCE_COMPATIBLE_LOW_RESOLUTION. high_p stays withheld. An attempted development-checkout run encountered source drift from concurrent edits. The immutable installed-wheel replay succeeded and is the scientific record.

From the repository root, with H this directory, D the sibling g19_radial, V an installed interpreter, and RUN a new directory:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=python_frontend python3 "$H/run.py"
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$V" -I "$D/public_case.py" "$RUN" "$H/installed.json" --fixture high_p_probe --require-installed
    PYTHONPATH=python_frontend python3 "$D/assess.py" "$H" --public "$H/installed.json" --output "$H/installed_budget.json"
