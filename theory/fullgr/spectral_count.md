# G11: finite-window complex stellar spectrum accounting

## R1–R4: spectral problem and source contract

Continue the G01 time dependence exp(-i omega t), with physical angular
frequency omega in rad/s, M=GM_phys/c^2 in km and k=omega M/c.
G11 tests the right-half-plane, off-cut retarded sheet. A declared
SpectralWindow is a closed disk for counting and open disk for root
localization, with ell, parity, sheet and explicit exclusions. Require
Re(center)>radius, |center|-radius>=1e-4 and |center|+radius<=5, plus a
single fixed outgoing-decaying upper ray for the WHOLE disk. Reject
zero frequency, cut crossings, exceptional ell<=1, geometry-only
material, non-vacuum backgrounds. No on-cut continuation, rotation,
finite-rate conversion or stationary-sector inference.
The physical campaign is one G03 smooth analytic EOS at hc=.15,
ell=2, equilibrium closure, two small disks selected from exploratory
root searches. It is not a blind broad-spectrum benchmark.

Sources checked:
* W.-J. Beyn, arXiv:1003.1580v1, LAA 436 (2012) 3839–3863,
  doi:10.1016/j.laa.2011.03.030; Theorems 3.1,3.3,5.2.
  Holomorphic matrix, no contour eigenvalues, rank of eigenvector/
  generalized-eigenvector and testing spaces required. Keldysh residues
  yield projected resolvent moments; do not infer all eigenvalues
  from a rank-truncated numerical moment alone.
* Ching, Leung, Suen & Young, arXiv:gr-qc/9507034v1, Sec VI
  (PDF p.28), negative-imaginary cut and time-domain incompleteness
  for long-range wave potentials. A finite disk count does not certify
  a complete time-domain expansion or enumerate all stellar modes.
* AKS, arXiv:gr-qc/9503014v1, G10 checked source. Reuse G10 complex
  outgoing method and independent compactified collocation.
PDF text of Beyn/Ching checked, requested screenshots failed cache
miss; no source byte hash claimed. Exa, SciSpace and Parallel
retrieved corroborating source metadata/excerpts. Wolfram computed
log-derivative residues {2,-1} and the Jordan determinant.

Use scalar determinant winding for count, independent Beyn
resolvent moments for initial locator, local two-real-component
polish, then disjoint subdisk counts and an independent validation
callback. The collocation-based exterior is an independent radiation
selection and root cross-check, not the primary analytic count
representation. No spectral discretization of the whole star yet.

## R5–R6: holomorphic frame and pole accounting

At a fixed static equilibrium, G07 uses raw center 4x2 and free-surface
4x3 frames, with fixed radial/enthalpy cuts. Let I(k) and O(k) be
their values at a fixed internal matching point, S(k) the 2x3
vacuum master map of the three free-surface columns. V(k) is the
G10 outgoing phase-stripped Jost pair, converted from derivative
with respect to r*/M to derivative with respect to r*/R. The
surface constraint row is B_j=S_{0j} V_1 - S_{1j} V_0.
Then the square matrix is

    M_p = [[I, -O],
           [0,  B]],

with four internal-continuity rows and one outgoing row. A null
vector supplies the two center amplitudes and three surface
amplitudes. Axial M_a=[u,-V] with two raw columns.
No division by Z_out, no SVD-selected interior phase or normalization
in D=det(M). Zero determinant iff matching columns lose rank,
within the declared nondegenerate frames. At a candidate, check
nonzero physical master pair and outgoing line in addition to
matrix residual. A pure ratio pole (G10) is not a determinant pole.

The G07 central indicial matrix A0 has characteristic polynomial
z^2(z+2ell+1)^2. Exact symbolic audit gives
det(2I-A0)=4(2ell+3)^2, so the fixed second-order center correction
does not introduce frequency poles off k=0. G07 bulk LD algebraic
denominator depends on continuous positive background quantities
and ell, with w^-2 the zero-frequency exclusion. At positive finite
cuts, bulk coefficients and endpoint series are holomorphic in k
away from zero. Fundamental matrix dependence on k follows from
analytic parameter dependence for the finite regular ODE intervals.
G08 regular center and bulk coefficients polynomial in k^2.
G10 finite-endpoint asymptotic coefficients rational in nonzero k;
fixed ray, endpoint and order on each disk, principal tortoise log,
fixed surface point. The stripped phase differs from physical Jost
normalization by a nowhere-zero analytic exp factor. Thus the
finite-cut/finite-endpoint continuum matching determinant is
holomorphic on the specified disks; net determinant pole registry
empty. True infinite-endpoint outgoing solution uses G10's retarded
sheet. Agreement between two finite methods at sample points is
not a rigorous uniform error bound.

For a nonsingular constant basis change C (polar first two columns),
D_new = det(C) D_old. A holomorphic nowhere-zero varying factor
would also leave winding unchanged on a simply connected disk.
SVD/QR norms and phase conventions depending on conjugates are
not holomorphic; the SVD is used ONLY after localization to assess
the matrix nullspace. A positive continuous factor can preserve
winding but is not an analytic determinant derivative; phase
normalization may even erase winding. Native pivoted LU computes
the raw determinant (pivot selection is a numerical algorithm,
not a change in continuum determinant); small pivots at numerical
underflow may fail. No arbitrary magnitude rescaling.
Adaptive DOP853 steps depend on k and floating-point decisions:
the computed map is not mathematically holomorphic at every bit;
the above is the continuum contract, supported by sample/refinement
checks, not a rigorous interval-arithmetic theorem.

## R7–R9: count, multiplicity, failure accounting

For a meromorphic determinant with COMPLETE net pole registry on
a disk and no zeros/poles on boundary:
  (1/2pi i) integral D'/D = N_Z-N_P.
Count with sampled phase increments arg(D_{j+1}/D_j) and sum/2pi.
Use dyadic N,2N,4N with maximum increment <2.5 rad and boundary
relative minimum >1e-9. Add two off-grid golden-fraction probes
in finest intervals (largest phase and smallest |D| or opposite
interval), require agreement with split increments and deviation
<.65 rad. This is a guard against a known alias, not a bound
on all possible winding. Exact z^64 is invisible on 4,8,16 grids;
the guard rejects that fixture. A finite sample can still miss a
boundary zero or hidden winding. Do not interpret integer closure
of polygonal phases as rigorous certification. On a pole boundary
or small sampled determinant, return BOUNDARY_OR_UNRESOLVED.
Unknown net poles, nonfinite values, budget exhaustion or failure
to reconcile counts -> INCOMPLETE_WINDOW. Invalid analytic or
branch input is rejected rather than assigned a spectrum.

Use the complete net determinant poles (after cancellation), not
all matrix-entry poles. For diag(z-a,(z-a)/(z-b)), D has double
zero and simple pole; count winding +1, corrected zeros 2.
For diag(z-b,(z-a)/(z-b)), determinant has removable cancellation
and no net pole at b, although the matrix itself is meromorphic.
Never apply the holomorphic Beyn theorem to that meromorphic
matrix at b without suitable regularization.

Beyn moments on a disk centered z0:
  A0=(1/2pi i) integral M(z)^(-1) dz,
  A1=(1/2pi i) integral (z-z0) M(z)^(-1) dz.
With rank r, A0=U Sigma V^H, reduced matrix
U_r^H A1 V_r Sigma_r^(-1) has eigenvalues shifted by -z0 under
the theorem's rank assumptions. Use whole identity probing matrix,
rank assumed from count and inspect actual singular values.
Only a locator; eigenvalue order from the count/validation.
A repeated root is not assumed from two converged seeds:
disjoint contained subdisks must sum to parent corrected count.
A tile of count >1 with one located candidate remains unresolved
unless independent algebraic multiplicity evidence is supplied.
For the exact Jordan/factored fixtures such evidence exists,
not for unclassified physical clusters. Near-coincident distinct
fixture roots separated by 2e-4 resolved in disjoint subdisks.
Duplicate relation means proximity until the tile count confirms
single-root recovery. No global completeness label even for
COUNT_MATCHED_NUMERICALLY. A zero-count disk states only a
numerical zero count for that disk, not NO_PHYSICAL_MODE.

Finite API caps: n<=256 dyadic, finest 4n; moment nodes<=1024,
16 tiles/32 seeds default, explicit limits up to 64 each; no
recursive tile generation. Evaluator explicit frequency-call
budget, physical matching operator budget. Final campaign has
fixed 18 cases and 200000 counted evaluation cap. Use two
physical disks and one smaller disk for each; max 80 primary
frequency calls per disk, 22 maxfev for each refined local solver,
two arbitrary-precision exterior runs per root. The actual
per-campaign accounting records operator evaluations, fixture
determinants, high-precision collocation nodes and independent
interior RHS, plus physical frequency evaluations. Exploratory,
symbolic, and regression runs separately scoped.

## R10 / C1–C10: computed results and limits

G11 adds contours.py, spectrum.py, gr_matching_determinant.f90 and
test_complex_spectrum.py. Reuses unmodified G03/G07/G08/G10 kernels
and physics. Both fixed smooth-star ell=2 disks counted one
simple root numerically; use finite_audit.json for exact raw
frequencies, windows, count grids, determinant samples, off-grid
guards, moments, candidate/duplicate relations, subdisk counts
and all failure fixtures. Root windows were selected by exploratory
search, not pre-registered global spectral search. The independent
exterior count uses compactified collocation on each original
contour sample, holding interior frames fixed; each local root
is also recomputed with changed interior cuts/match/mesh/tolerance
and independent exterior collocation, including changed ray and
scale. Independent residual uses G07's SVD interior response
and G08 alternative metric propagation, not just a minimum
of the raw matching matrix. Rebuild actual G10 collocation nodes
and matrices in 40/70-digit arithmetic at refined roots, still
binary64 interior and background. No arbitrary-precision full
stellar solution and no uniform Rouché/interval bound.
The compactified collocation inverse may have numerical poles;
its counts are corroborating sample evidence only, not a
proof that its matrix is holomorphic on a disk.
Root real and imaginary differences retained separately; weak
polar damping especially sensitive. No f/p/w/overtone family
identification; G12/G13/G14 own conditioning and classification.
G09 layered polar spectral roots not attempted here; interface
conversion laws are rejected rather than ignored.
Initial red was missing module; later actual behavioral red
detected cluster multiplicity conflation and dyadic alias.
First alias guard had Python complex.conj error; fixed and logged.
No fresh native reviewer available; same-context review and
independent computational checks performed.
Full-GR release remains NOT_CERTIFIED; G12 next, no auto start.

Reproduce from repo root and a fresh scratch directory:
    REPO=$PWD
    mkdir -p /tmp/ns_g11_replay
    cd /tmp/ns_g11_replay
    gfortran -O2 -Wall -Wextra -Werror -fcheck=all -fPIC -shared \
      "$REPO/fortran_modes/src/gr_matching_determinant.f90" -o libgr_matching.so
    gfortran -O2 -fPIC -shared "$REPO/fortran_modes/src/gr_polar_ld.f90" \
      "$REPO/fortran_modes/src/gr_polar_center.f90" -o libgr_polar.so
    gfortran -O2 -fPIC -shared "$REPO/fortran_modes/src/gr_axial_master.f90" \
      "$REPO/fortran_modes/src/gr_tortoise_map.f90" -o libgr_axial.so
    gfortran -O2 -fPIC -shared "$REPO/fortran_modes/src/gr_exterior_complex_contour.f90" -o libgr_exterior.so
    export G11_NATIVE_KERNEL="$PWD/libgr_matching.so"
    export G07_NATIVE_KERNEL="$PWD/libgr_polar.so"
    export G08_NATIVE_KERNEL="$PWD/libgr_axial.so"
    export G10_NATIVE_KERNEL="$PWD/libgr_exterior.so"
    cd "$REPO"
    export PYTHONPATH=python_frontend PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python3 artifacts/full_gr/G11/symbolic_audit.py
    python3 -m pytest -q python_frontend/tests/full_gr/test_complex_spectrum.py
    python3 artifacts/full_gr/G11/finite_audit.py

Preserve committed JSON before replay. Fixed exact files, source/compiler
receipts, source tree, tests, and native binary hashes stored in node record.
