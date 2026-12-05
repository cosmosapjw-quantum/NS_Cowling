# G19 H8 on the KR3 energy-density polytrope

The signed radial public solver returns F through H8 for the fixed equilibrated KR star with n=1, K=100 km² and central mass-equivalent energy density 3e15 g/cm³. It finds the unwrapped Prüfer phase crossing at 8π. The regular center has displacement variable ζ proportional to r³ and the natural outer condition is vanishing Lagrangian pressure. The conservative radial model has zero gravitational-wave damping.

G16 recorded a P1 finite-element estimate 16.45038 Hz away from the historical G12 phase frequency for 512 elements. The pre-change public implementation produced a phase frequency within 0.004 Hz of that reference, but its independent P1 comparison at mesh 256 differed by approximately 64 Hz. The discrepancy came from the lower-order comparison. The high-overtone public call now compares the phase roots to conforming P2 elements. For a public mesh parameter m it uses floor(m/2) elements with eight Gauss nodes each, bounded by the previous 4m integration samples and the same maximum matrix dimension m+1. Small public meshes retain P1 when the P2 element count would be below its valid minimum. Other existing selections use the previous path.

On the fresh mesh-512 public native call, all nine modes had their expected node counts. H8 was 29055.25580116038 Hz. The reference was 29055.25186093047 Hz, an absolute difference of 0.00394023 Hz. The 256-element P2 cross-check gave 29055.35028406 Hz, a phase difference of 0.09448290 Hz. Refining P2 to 512 elements changed it by 0.09236611 Hz. The complete public call consumed 104344 of 200000 reserved evaluations. The public per-mode signed uncertainty is still a method comparison. It does not incorporate the separate control experiment.

The finite-control uncertainty experiment in controls.py changes the background mesh and tolerance, center and surface cuts, IVP and root tolerances, phase arithmetic backend, FE mesh, quadrature and eigenvalue driver. It measures signed one-at-a-time phase offsets, the nonlinear remainder on the simultaneous perturbation, the P2/phase difference and the reference difference. Five times the sum of their absolute contributions gives 0.97366775 Hz, below the locked 2.90717022 Hz target. This is a conditional numerical envelope for H8 on this model, with IEEE binary64 arithmetic and fixed stellar and boundary equations. The phase-reference comparison shares the radial equations. Basis and shooting comparisons use different discretizations. General high-n mode coverage, full arbitrary precision and other EOS models are outside the tested claim.

From the checkout with its standard Python dependencies:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=python_frontend
    D=artifacts/full_gr/followup_20261202/g19_radial
    python3 "$D/public_probe.py" "$D/public.json" --cache /tmp/full_gr_radial_build
    python3 "$D/controls.py" /tmp/full_gr_radial_build
    python3 -m pytest -q python_frontend/tests/full_gr/test_radial_overtone_crosscheck.py

A wheel installation can run the first script from a separate directory with its own interpreter in isolated mode. Set the output to a fresh path to keep the source and installed receipts distinct. The historical G19 manifest is immutable. This supplement addresses the fixed H8 row only.
