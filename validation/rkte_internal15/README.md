# Internal15: radiation momentum and moving-cell response
Base f481ecffc078582faa053f795e54f3bc84653350 (Internal14), full-GR source a91273634dada5e9e45000799f448f14dfb0b967 (G06 includes G05), merge 5ec4755b5846586c2eded7f65ee74e2eaaee6b34.
Source-locked input copies: see data/input_sha256.txt in the workstation archive. Use an isolated output directory containing the exact input files, and PYTHONPATH=<checkout>/python_frontend:<checkout>, OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1.
Replay:
1. run_angular.py (N16/M4, N32/M4, N16/M8 stationary control).
2. build_radial.py (reuses G05 conforming assembly with explicit source-backed RKTE compressibility and effective crust).
3. run_force.py (N16/M4 and N32/M4 frequency response).
4. refine_force.py 16 8; refine_force.py 64 4.
5. run_moving_cell.py; derivative_checks.py; projection_audit.py; plots.py.
Scripts are in validation/rkte_internal15; use python <path>/script.py. Outputs are saved in the working directory; figures in ../report/figures. The exact original run sources and data, plus integrated changed source, are archived separately.
Tests: set RKTE15_DATA and RKTE14_DATA to exact run data directories. Run tests/test_rkte_internal15.py and test_rkte_internal14.py, and tests/full_gr/test_radial.py -k 'stable_and_signed_solver or unstable_and_interface_guard'.
Scope: static background, DU and approximate MU plus inherited static-vertex independent-quasiparticle NC, full azimuthal integral but polar midpoint discretization. Open velocity-only port excludes thermodynamic, density, composition, metric and radiation-stress tangents; not the physical full radial pole. Moving homogeneous cell includes local momentum, energy and flavor conservation but no streaming or gravity. No new observational data. No claim of physical closure or novelty priority.
