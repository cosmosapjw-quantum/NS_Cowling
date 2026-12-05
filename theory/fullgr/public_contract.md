# G17: versioned full-GR public research contract

## Physical and numerical identity

The physical problem consists of material/EOS and central state, geometry,
closure, sector, ell and m, boundary and time convention. A numerical
problem additionally specifies the finite domain, retarded sheet,
precision, center and surface cuts, integration and exterior controls,
backend and source/build identity. A root identity concerns a particular
local solution of that numerical problem; its family/branch label and
its accuracy are independent claims. Spherical m-degeneracy does not
multiply a contour count by 2ell+1. The API does not implicitly expand m
or infer a global family from frequency order. Phase-equivalent finite
profiles are compared by G13 overlap, not equality of their bytes.
Unknown algebraic multiplicity is null; local rank-one evidence can
support continuity without certifying a counted multiplicity.

For exp(-i omega t+i m phi), a real solution's conjugate is represented
by (-conjugate(omega),-m) in the same convention. No automatic duplicate
generation on an unimplemented sheet. f=Re(omega)/(2 pi),
amplitude rate=-Im(omega), and tau=1/abs(Im(omega)) only when the
rate sign is resolved against the supplied error. Energy e-fold time
is tau/2 for quadratic amplitude. Positive imaginary rate means growth.
In the radial signed problem omega^2, a near-neutral interval that
straddles zero keeps both omega components null, while retaining the
signed omega^2 and its error. Gravitational radiation is absent for
ideal spherical radial pulsation; no finite damping time is manufactured.
G16 integrated accuracy is NOT automatically inherited by a new root
solve. G17's independently checked matching root is not a new complete
error budget.

## API and wire format

The v1 request/result schemas separate structural validation from
semantic validation in contracts.py. Numeric values are finite, complex
observables are real/imag/unit objects, and unsupported physical
combinations fail closed. A finite region with numerical count=0 is
distinct from an incomplete region, even when both modes arrays are
empty. The result has modes, regions, zero_subspaces, continua, response,
execution, and provenance. Off-cut disks explicitly report the branch
cut as NOT_EVALUATED, not a measured continuum density or an absent
continuum. Stationary constraint rank is a local diagnostic, not a global
kernel basis. Root, identity, and accuracy are independent. The existing
Cowling v1 request/result, CLI, and fixed accepted mode rules are
unchanged; no implicit legacy alias or Cowling fallback.

Scope implemented: analytic KR and analytic material backgrounds;
smooth signed radial modes; smooth ell>=2 axial/polar off-cut local
complex disks via existing G11/G12 matching, with a second exterior
path checked at each accepted root. Empty regions require agreement of
two numerical contour counts. No rigorous contour completeness or
full-domain spectrum. Low/high-frequency conditioning and G16 accuracy
remain separate. Actual G13 profile samples can be compared in the
same declared comparison space (not freshly solving a parameter path).
Unsupported EOS sources, rotations, coupled material and on-cut
lateral prescriptions return explicit unsupported states. No generic
material interface or general forced-fluid solver is implemented.

For the prescribed axial master derivative jump J at the surface,
write the regular and outgoing surface vectors as a,b, each in (Z,P)
with P=dZ/d(r*/R). The linear boundary source is [Z]=0, [P]=J.
Solve [a,-b](c_in,c_out)^T=(0,-J)^T, with fixed column equilibration
and a condition screen. The returned surface Z is independent of
nonzero basis normalization. This is a Green response of the master
equation to a prescribed jump, NOT a self-consistent surface stress,
matter conversion, or branch-cut inversion. Actual test frequencies
k=0.15 and 0.2+0.03i have jump residuals below 1.3e-16.
Wolfram checked the conjugate harmonic, integral of exp(2 b t) for
b<0, and determinant of the two-column matching matrix. Context query
timed out; the direct algebraic result and local tests are the evidence.
No new scholarly-source claim is needed for this integration node.

## Build and restart

Python Packaging User Guide entry-point and setuptools data-files
specifications provide the packaging interface. A local sdist is built
and its wheel is built without network/build isolation using the
previous hash-locked wheelhouse; a fresh venv installs those exact
dependencies and the wheel outside the checkout. Both original CLI
entry points remain, and compose-modes is added. Native Fortran point
kernels compile in an explicit gfortran profile in an isolated build
directory. Python owns IVP integration, collocation and orchestration;
"fortran_native" denotes native point kernels, NOT an all-native solver.
No implicit native-to-Python fallback. The build manifest binds compiler
binary/version, flags, actual source hashes, environment, and library
bytes. Actual checkout and installed closure hashes match for 124
source/schema files; analytic EOS inputs are inline, no hidden
downloaded EOS table or unqualified data dependency. The package version
remains the local 2.0.0 distribution; full-GR wire schema is separately
versioned. No redistribution license clearance or release claim.

run_request accepts a bounded batch; a new config creates a generation.
Each case has physical/background, operator and domain dependency keys
and a case digest. A change invalidates the affected case, but the
current v1 intentionally recomputes its whole background/solve;
there is no persistent cross-case dense-background cache. One process
worker per executed case, single BLAS thread, 2 GiB address-space cap,
bounded frequency/operator budget and timeout. The final 12-case
campaign declares 200000 operator evaluations; 179218 known evaluations
were reported and the intentionally timed-out worker count is null.
Do not call that an exact count of all evaluations. Failed attempts
are retained; successful reuse requires verified content hashes,
matching identity, semantic result, and a last atomic commit marker.
The marker is a local consistency receipt, not a signed attestation.
The parent records process exit separately from science; exit 0
means worker execution completed, not that every requested physics or
accuracy claim passed. CLI batch returns 2 if a case has non-completed
execution, 3 for contract/environment-level rejection. A deliberately
incomplete scientific region can still have completed execution.

Local native build/installed run validation includes missing compiler,
changed compiler profile, source byte mutation, EOS, closure, BC,
complex disk and sheet, unsupported precision, duplicate ID,
nonfinite/unknown field, interrupted marker, changed result, timeout,
and mixed batch. Old attempts are not overwritten by rerun. Installed
API and CLI result objects compare exactly for the same native radial
case; first run reports 6204 evaluations, resume 0.
The actual G13 polar enthalpy step h=.15 -> .1515 compares three
uncounted local roots without manufacturing multiplicity. The final
G17 source was rebuilt and the 12-case campaign rerun after fixing
this serialization issue. Initial module absence was not a behavioral
red; actual worker environment drift, forced response scalar and
uncounted-profile failures are preserved. The empty count alternate
path initially exhausted its budget; redistribute declared budgets,
not tolerances. All three main campaign attempts are retained.

## Reproduction and limits

From checkout:
    PYTHONPATH=python_frontend python3 -m compose_modes.cli run --config examples/full_gr/radial_request.json --output-dir /path/to/new/local/run
    PYTHONPATH=python_frontend python3 -m compose_modes.cli resume --run-dir /path/to/new/local/run
    PYTHONPATH=python_frontend python3 -m compose_modes.cli inspect --run-dir /path/to/new/local/run
After local wheel installation use compose-modes without PYTHONPATH.
The final evidence is artifacts/full_gr/G17. The separate local
backup includes actual distributions and run receipts; no wheels,
native libraries, third-party data or virtual environments are committed.
The prior N13 redistribution blocker remains. The final focused
regression includes 335 tests, including legacy unit/contract tests.
An earlier 356-test run included the legacy public solver tests
before the final branch-sample extension. That earlier result is not
claimed as a final full regression of all legacy paths. G02/G03 full
suites, independent reviewer, full dependency matrix and G18
equal-accuracy performance campaign were not run. Same-context review
and targeted behavioral tests were performed.
