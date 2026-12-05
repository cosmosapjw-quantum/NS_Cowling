# Spherical full-GR local research candidate (G19)

This is a linear, nonrotating, spherical relativistic-star research packet.
It is not a public release and not an all-mode or all-EOS solver. See the
accompanying claim report and known failures before interpreting output.
The installed runtime remains the exact G18 source revision; the G19
release utilities are outside that runtime.

## Reproduce from a fresh extraction

Local tested profile: Linux x86_64, CPython 3.12.3, gfortran 13.3.0, binary64,
one BLAS/OpenMP/MKL thread. The packet contains source distribution,
prior wheel, dependency wheelhouse, exact inputs, reference receipts,
and executable replay. Keep run/venv paths **outside** the immutable packet.
No network install or third-party EOS download is needed. Do not redistribute.

From the extracted packet directory (set RUN to a new sibling path):

```sh
python3 scripts/full_gr/release_claims.py .
export RUN="$(pwd)/../g19-reproduction"
mkdir "$RUN"
python3 -m venv "$RUN/venv"
"$RUN/venv/bin/python" -m pip install --no-index --require-hashes --find-links wheelhouse -r requirements/production-reference.lock
"$RUN/venv/bin/python" -m pip wheel --no-index --no-deps --no-build-isolation --wheel-dir "$RUN/wheels" distributions/*.tar.gz
"$RUN/venv/bin/python" -m pip install --no-index --no-deps "$RUN"/wheels/*.whl
"$RUN/venv/bin/python" -m pip check
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONNOUSERSITE=1
unset PYTHONPATH
"$RUN/venv/bin/python" -B -I scripts/full_gr/reproduce_spherical.py --packet . --output "$RUN/results"
```

The replay uses the installed compose_modes API, native point kernels and
Python BVP orchestration. Separate fixed-input low-level dipole, CSS,
low/high-frequency and high radial probes are explicitly named. They are
not automatic public adapters. See specs/full_gr/spherical_release_matrix.json
for exact controls, budget and prior reference hashes.

For a single public radial run, copy a case from that matrix's public cases
to a fresh JSON request with schema ns_cowling.full_gr.run.v1. Then use
compose-modes run --config REQUEST --output-dir NEW_RUN, and
compose-modes resume --run-dir NEW_RUN. Use inspect for immutable receipts.
The public batch exit 0 means all worker executions completed; exit 2 means
a non-completed case, exit 3 a request/environment-level failure in G17.
It is not a scientific pass indicator. Read execution, regions, modes and
accuracy separately.

## Physics and interpretation

Metric signature (-,+,+,+), asymptotic time in seconds, exp(-i omega t).
Angular frequency is rad/s; f=Re omega/(2 pi). Positive Im omega is growth.
Amplitude e-fold time is 1/abs(Im omega) only if resolved; a null is not
zero or infinite accuracy. The stable ideal spherical radial sector has
no gravitational radiation damping by symmetry. A near-neutral signed
omega squared result may have both omega components null.

Public inputs include analytic KR energy-density polytrope and declared
analytic material EOS; nonrotating perfect fluid, explicit equilibrium or
supported frozen closure, vacuum surface. Fixed radial and smooth ell>=2
local radiative disks are executable. Use the tested ell=2 domains, not a
claim about every ell/overtone. The off-cut coordinate is k=GM omega/c^3.
Numerical winding and recovered multiplicities pertain to a finite disk,
not the entire spectrum. An empty verified disk is different from an
incomplete search. Stationary local rank is not a global kernel basis.
Family labels remain unknown unless separately admitted. G16's selected
empirical frequency envelopes are prior comparison data; the public
result does not silently inherit their damping certificate. Different
EOS or closure, source, boundary or ray requires new validation.

For layered radial diagnostic use the exact CSS input and explicit ideal
slow or rapid no-shell laws from the replay matrix. They are different
physical equations, not a numerical error. The native/Python TOV
endpoint issue at max_step_h=.01 is retained; use the tested .003
control. No claim of a general endpoint algorithm repair or of a
layered polar QNM from a fixed-frequency interior solution.
No generic table adapter, rotating, elastic, two-fluid, magnetic,
thermal/reaction, on-cut inversion, full nonlinear NR, or global
spectrum certification. High p and weak damping, n=8 FE precision and
global stationary rank have unresolved obligations. Legacy Cowling v1
omits metric perturbations, and has distinct time/surface/closure
contracts; no transferred speed or accuracy claim.

## Follow-up public COM-fixed dipole bracket

The updated runtime accepts the positive-frequency, real internal polar
dipole with `sector="dipole"`, `ell=1`, and `boundary="COM_fixed"`.
For the tested analytic model (`central_h=0.15`, `quartic_mev=0`,
`susceptibility_mev=300`, equilibrated closure), set the spectral domain to
`{"kind":"dipole_bracket","lower":1.7451,"upper":1.7454,"unit":"kHz"}`.
The bracket uses cyclic frequency. The returned `omega.real` uses rad/s.
The mode has zero gravitational radiation damping in this isolated
spherical perfect-fluid model. Its multiplicity and the total count in
the interval are undetermined.

A ready-to-run request with the native backend lives at
`artifacts/full_gr/followup_20261202/g19_dipole/request.json`.
Give that file to `compose-modes run --config ... --output-dir NEW_RUN`.
Each candidate propagation and the final dense profile reconstruction
consume one frequency evaluation apiece. The operator budget covers the
background, dipole RHS, gauge transport RHS and profile evaluations.
`accuracy.center` measures radius divided by stellar radius and
`accuracy.surface` and `accuracy.match` measure enthalpy divided by central
enthalpy. The root estimate is local to the sign-changing bracket.
The componentwise empirical frequency estimate in the follow-up record
applies to the specified model and numerical controls. Other requests
return their own root and residual evidence.
