# Internal08: thermo-chemical and core diagnostics

Scope: local isochoric SFHo npe trajectories, thermodynamic beta-equilibrium
constant local-temperature truncated TOV cores, GFZ G30M independent frequency
sweeps and steady shear, published J0437 mass-radius posterior summaries.
Not a full hot-star or rotating-spacetime calculation.

From a checked-out repository set PYTHONPATH to its absolute python_frontend
directory; set OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1. Run from a separate
data/output directory. The original execution directory on the research machine
is ~/research_runs/RKTE_INTERNAL08_20261130/data.

1. python <repo>/validation/rkte_internal08/sfho_isochore.py <extracted SFHo electron-free EOS directory>
2. python <repo>/validation/rkte_internal08/thermal_trajectory.py
3. python <repo>/validation/rkte_internal08/validate_consumer.py
4. python <repo>/validation/rkte_internal08/sfho_core_tov.py <same EOS directory>
5. python <repo>/validation/rkte_internal08/independent_material_optical.py
   requires GFZ_Rudolf2016.zip (DOI 10.5880/GFZ.4.1.2016.001) and
   J0437_XPSI_headline.tar.gz (Zenodo 13766753, headline_result_samples_and_contours.tar.gz).

Initial direct-run scripts and results remain in the separate data directory.
This integration imports the prior rate modules from compose_eos and invokes
the shared thermal_rhs for the feedback branch. The six-trajectory consumer
readback checks equality to the original RHS and tests the terminal event map.
No external redistribution rights are asserted.
