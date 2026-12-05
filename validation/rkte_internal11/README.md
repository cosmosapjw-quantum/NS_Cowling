# Internal11 finite-inertia and validity diagnostics
Scope: prescribed Internal10 quasi-static SFHo npe trajectory, instantaneous frozen GR radial operator and six transported modes, source Jacobian, static mass-functional mixed derivative and lapse/mass feedback. No fully dynamical GR radiation stress, transport, or multi-lepton stellar evolution. NC scattering diagnostics use independent quasiparticles and static weak vertices; no charged-current absorption, many-body correlations, weak magnetism, or blocking by neutrinos. Ideal npe-muon beta states assume vanishing neutrino chemical potentials, not kinetic equilibrium.

Use exact Internal10 inputs sfho_slices.npy, beta_slices.json, micro_slice.npy, reaction_source.npz, path17.npz/json (N17 K8), path33.npz/json (N33 K4), and pathplus/minus/halfplus/halfminus.npz from N17 K4. Set PYTHONPATH to <checkout>/python_frontend:<checkout>, RKTE_HELM_LIB to the exact compiled evaluator and OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1. Run from a separate directory containing inputs, in order:
python <checkout>/validation/rkte_internal11/build_transported.py
python <checkout>/validation/rkte_internal11/propagate_radial.py
python <checkout>/validation/rkte_internal11/radial_foundation_audit.py
python <checkout>/validation/rkte_internal11/opacity_diagnostic.py
python <checkout>/validation/rkte_internal11/dynamic_opacity.py
python <checkout>/validation/rkte_internal11/muon_equilibrium.py

The archived execution used standalone drivers. Integrated drivers use the same expressions imported from compose_eos. The reference path has the approximate crust and vacuum tail of Internal10. Dense re-integration changes the ODE tolerance, not bitwise identity. Surface displacement is mode-truncation sensitive. No scientific priority or full physical closure asserted.
