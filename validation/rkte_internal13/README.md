# Internal13 — multilepton matter and energy-resolved radiation
Fixed-entropy beta-equilibrium normal SFHo core plus inherited common crust; not a kinetic stationary star. Radiation diagnostic solves static spherical charged-current direct-Urca emission and absorption with vacuum incoming boundary at n=0.22 fm^-3. No NC angular/energy redistribution, MU, pure leptonic reactions, pairing, radiation stress, or time-dependent stellar closure. NC is evaluated separately.
Use the exact Internal11 data copies sfho_slices.npy, beta_slices.json, micro_slice.npy; paths and hashes are in the workstation archive. Work in a separate output directory. Set PYTHONPATH to <checkout>/python_frontend:<checkout>/validation/rkte_internal13:<checkout>; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1.
1. python <checkout>/validation/rkte_internal13/build_stars.py
2. python <checkout>/validation/rkte_internal13/transport_campaign.py
3. python <checkout>/validation/rkte_internal13/refine_transport.py
4. python <checkout>/validation/rkte_internal13/boundary_refinement.py
5. python <checkout>/validation/rkte_internal13/cell_campaign.py
6. Copy spectral_original.py from this validation directory to the run directory and run source_parity.py. The original campaign used the ratio-derived inverse coefficient; final module computes inverse phase occupancy directly, checked against original at 40 points. Original exact driver logs and full arrays remain separately preserved.
The initial bracket failure is preserved. BaryonFit's final explicit baryonic API deliberately does not expose the earlier inherited total-EOS methods.
Set RKTE13_DATA and RKTE11_BLOCKS to exact fixtures before running tests/test_rkte_internal13.py, test_rkte_internal11.py and test_rkte_internal12.py. All physical and convergence claims are finite-scope. The two closed-cell calculations use a fixed equilibrium reference, local proper time and an illustrative fixed reservoir escape rate, not an inferred stellar transport rate.
