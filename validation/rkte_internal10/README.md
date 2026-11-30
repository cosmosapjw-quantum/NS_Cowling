# Internal10
Fixed baryon-mass quasi-static evolution of entropy and charge fraction; no dynamic metric, muons, superfluidity, neutrino transport, or crust reaction closure.
Inputs: the exact Internal09 sfho_slices.npy, beta_slices.json, micro_slice.npy and reaction_source.npz; original CompOSE source locks remain in the earlier receipts.
Run from a separate working directory containing these four files. PYTHONPATH=<checkout>/python_frontend:<checkout>:<checkout>/validation/rkte_internal10. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1.
Build the optional native evaluator explicitly:
g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror -fPIC -shared <checkout>/validation/rkte_internal10/rkte_helm_eval.cpp -o <work>/librkte_helm_eval.so
Set RKTE_HELM_LIB=<work>/librkte_helm_eval.so. Run run_fast_case.py N K O p using separate outputs (N core knots, K midpoint steps, O Urca order, p central composition perturbation). Actual cases: N=17 K=4 O=4 p=0,+/-0.0001,+/-0.00005; N=33 K=4 O=4 p=0. Earlier pure Python N17 K2 reference completed before the mass-residual shooting repair and is preserved as historical control, not identical-code temporal refinement. All cases end at 0.04 s.
audit_path.py reads the original campaign outputs and affinity_crosscheck.py compares direct chemical-potential interpolants. Both depend on those saved outputs. For clean replay of the historical coarse path use exact original remote archive, not the modified solver.
For source-backed tests set RKTE10_DATA=<work> and RKTE_HELM_LIB as above. The high-temperature fit is qualified only on tested profiles/slices. The crust is the inherited surrogate with energy blending; do not silently treat as a finite-temperature unified exact EOS.
