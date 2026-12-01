# G13: local eigenpair identity and restoring-character continuation

## R1–R4. Distinct claims and source conventions

Use G01 exp(-i omega t), physical angular frequency omega in rad/s,
M=GM_phys/c^2 in km, k=omega M/c and x=r/R. Root existence and its
numerical error receipt, local branch ID, physical restoring character,
family and overtone are separate. G11 counted only two small disks;
G13 does not extend that count. G12 supplied conditioned V chart.
Local validated candidates here have unknown algebraic multiplicity,
with a numerical rank-one indicator, not an invented count of one.

Read the existing N07 Cowling profile and continuation code:
compose_eos/mode_identity.py and stellar_mode_continuation.py.
N07 admits only scoped f/p1 real profiles with phase-separated W
overlap >=.95 and fractional step <=.12, and rejects unresolved
competitors. Preserve that path; no transfer of real Cowling node
conditions to complex full-GR roots.

Sources:
* Krueger, Ho & Andersson, arXiv:1402.5656v2, Sec IV.A–B:
  g0 is highest-frequency composition mode in their convention,
  i1 highest-frequency material interface mode. Their interface
  mode assignment by a peak alone is not unique; a mode changes
  character under stratification, and avoided crossings occur.
* Kokkotas & Schmidt, Living Rev. Relativity 2,2 (1999),
  DOI 10.12942/lrr-1999-2, Sec 4.2: illustrative g1 nomenclature,
  w1 curvature and wII spacetime interface mode. Do not equate wII
  with a material density-discontinuity i-mode or transfer an index
  without a convention and source anchor.
* Andersson & Kokkotas, arXiv:gr-qc/9711088v1, Sec 3 and App A:
  f, first p and least damped w benchmark conventions; empirical
  frequency relations are not a classification oracle for our EOS.
* Kokkotas & Ruoff, arXiv:gr-qc/0011093v1, p.3: self-adjoint
  radial Sturm-Liouville node theorem, rendered page inspected.
* Rodriguez et al., MNRAS 523,2236 (2023), Sec 3:
  alternative mode classification schemes for protoneutron stars.
  Not a direct theorem for outgoing full-GR complex eigenfunctions.
AKS gr-qc/9503014 outgoing convention from G10. Primary extracted
texts checked; screenshots for KHA and AK failed cache miss, no
PDF byte hashes. Exa, SciSpace and Parallel corroborate literature.
Wolfram exact characteristic polynomial of two-channel fixture
and Jordan determinant checked.

## R5–R6. Finite profile pairing and adjoint qualification

G07 displacement harmonic convention gives proper radial component
R x^(ell-1) W and angular norm R sqrt(J) x^(ell-1) V, J=ell(ell+1).
For common areal fraction x in [.01,.99] define a two-component
dimensionless displacement d=(x^(ell-1)W,sqrt(J)x^(ell-1)V).
Finite positive kinetic-shape weight is
  q(x)= (H/Hc) exp(Lambda-Phi) x^2,
from H times proper spatial volume and inverse lapse; H and Hc
are G07 dimensionless enthalpy densities. This is a comparison
weight, not a conserved GR canonical energy. Transport as a
half-density sqrt(q) d on common x; trapezoid weights multiply
by sqrt(dx_weight). Cross-background coordinate choice is explicit
and not unique; no cross-star orthogonality claim. Same-profile
complex scale c!=0 cancels in normalized absolute Hermitian
overlap. Scale before squaring to avoid overflow and underflow.
Metric shapes x^ell H0, x^ell K, |w| x^(ell+1) H1 stored separately.
Axial compare Z on finite interior x with tortoise weight dx/F.
Do not independently normalize W and V, mix polar and axial,
or compare distinct profile coordinates/grids by length alone.

The local compression proxy integrates |Delta p|^2/(H chi1)
times exp(Lambda+Phi)x^2/Hc. The local buoyancy proxy integrates
(H/Hc) Nhat^2 |x^(ell-1)W|^2 exp(Lambda-Phi)x^2, where
Nhat^2=exp(2(Phi-Lambda))g^2(1/chi_eq-1/chi1).
These are diagnostics, not a positive-definite partition of
total canonical energy or a variational theorem. Core and
interface-band fractions depend on the stated finite domain and
weights; no material derivative taken through an interface.
Near-real sign changes use phase alignment and an amplitude
threshold, decline if imaginary component too large. A sign
change is not a node theorem for complex QNMs. True radial node
count enabled only for the real self-adjoint radial problem.

For a weighted subspace, normalize each column, apply square
root of Hermitian positive weight, obtain rank-revealing
orthonormal basis Q via SVD. Singular values of Q_old^H Q_new
are cosines of principal angles; invariant under nonsingular
basis changes in exact arithmetic. Require full numerical rank
and compatible dimensions. At a multiple or uncertainty-close
cluster preserve subspace comparison or AMBIGUOUS_IDENTITY,
not individual vectors. Conservative implementation handles
entire same-sector/ell cluster rather than forcing a split.
A single supplied vector at algebraic multiplicity>1 is
insufficient to establish a full invariant eigenspace.

Outgoing Z ~ exp(i omega r*/c) diverges on real exterior for
Im omega<0. Thus no naive spatial infinite L2 product or
Hermitian orthogonality for QNMs. For analytic finite matching
pencil M(k), simple null vectors M v=0, u^H M=0 imply
  delta k ~ -u^H delta M v/(u^H M_k v).
Derivative includes outgoing boundary response. Evaluate fixed
positive column scales for M and derivative locally. Require
small null residual, next singular value separated, nonzero
relative derivative pairing. Jordan double root has vanishing
pairing even when geometric nullity is one. This is a finite
matching-pencil diagnostic, not a full adjoint PDE/QNM norm.
Actual G11 polar candidate checked; no full left eigenfunction
or contour-regularized canonical product claimed.

## R7–R9. Bounded continuation and numerical evidence

At each fixed parameter point solve actual outgoing matching
problem then independently assign by overlap, never by frequency
sorting. Explicit sector, ell, root IDs, error indicators, profile
space, duplicate and missing controls. Frequency distance is a
step gate, not a score. One-to-one maximum-overlap assignment
with unmatched dummies; require overlap>=.9 and margin>=.06
against alternatives. Default step<=.2, finite caps 32 modes,
8-dimensional subspace, 64 points; no infinite adaptive retry.
No new anchor after missing predecessor or ambiguous cluster.
A local rank-one candidate permits conditional tracking but
algebraic multiplicity remains None unless independently counted.
Use separate phase/normalization-invariant branch ID and family
evidence, retain unassigned roots. Parameter subsampling and
sampling-grid refinement must agree at identical endpoint roots.

Exact fixture H(t)=[[3+t,.16],[.16,3-t]], eigenvalues
3 +/- sqrt(t^2+.16^2). Lower branch pressure-component weight
(1-t/sqrt(t^2+.16^2))/2 exchanges from .99372 to .00628;
at t=0 mixed 50/50. Fine 41-point path retains eigenvalue
branches, coarse endpoints alone exchange their IDs by shape
despite excellent overlap. compare_path_refinement marks
ambiguity. This is an exact two-channel avoided-crossing
fixture, NOT a newly observed stellar avoided crossing.
Also frequency-reversal fixture, phase/scale mutation, exact
and near-degeneracy, rank collapse, Jordan and full-rank
pencil counterexamples, missing/duplicate/predecessor guard,
regular Dirichlet SL sin((n+1) pi x), n=0..5.
Newtonian two incompressible half spaces in uniform gravity:
omega^2=g k_h (rho_lower-rho_upper)/(rho_lower+rho_upper).
Displacement decays exp(-k_h |z|). For k_h=20, finite |z|<=1,
band |z|<=.1 has fraction (1-exp(-4))/(1-exp(-40)).
Numerical one-sided integration converges; jump->0 restoring
frequency vanishes. This is an analytic interface fixture, not
a full-GR interface eigenmode. G09/G12 close-interface response
is not a root and no interface label is assigned.

Physical campaign: analytic cold EOS (quartic=0), h_c=.1500,
.1515,.1530, equilibrated closure. Four branches at each point:
G11 polar and axial seeds, additional f-like and p-like seeds
found by G13 exploratory local root search. For each use actual
G12 all-V center/surface frames or G08 axial master, G10
collocation and independent complex contour at the candidate.
Fixed disk around previous predicted k, finite chord polish,
next singular-value ratio, residual and alternative exterior
correction gates. No additional argument-principle counts.
Dense frame extraction at candidate via full matching null
vector with arbitrary global normalization. Use 65 and 129
common radial samples; axial uses interpolation of dense
master samples. Compare unrestricted polar profile overlaps
as well as gated assignments. Subsampled parameter path uses
same endpoint solutions (not independent root recomputation).
G12 additional higher polar root at h=.15 also verified at
one point; not another continued branch.

Second path: h=.15, frozen composition, susceptibility
S=300,270.75,243 MeV. Rebuild G03 model and check same R,M.
Start G12 low-g candidate, predict sqrt(S_new/S_old).
Actual frequency 101.7282 -> 96.7456 -> 91.7473 Hz;
logarithmic slope .4900659, strong adjacent profile overlap.
This supports a buoyancy-sensitive candidate, not a g-order
identification or a proof of the exact S=0 limit. Tiny imaginary
parts of new candidates change sign. G13 root error indicators
and G12 previous damping estimates must not be conflated:
DAMPING_NOT_REASSESSED, no instability or lifetime claim.
Previous G12 damping receipt preserved.

At h=.15 sampled near-real radial sign changes:
904.819 Hz -> 0 (f-like hypothesis);
2233.540 Hz -> 1 (p-like hypothesis);
3448.481 Hz -> 2 (p-like hypothesis);
5729.485 Hz -> 4 (p-like hypothesis).
No verified f/p overtone label without independent family
anchor, no generalization of radial theorem. KHA and AK
nomenclature in receipts. Axial finite-frequency nonrotating
perfect-fluid ell>=2 has delta u_A=0 by field equation and
RW master; broad w-family is scoped, wI/wII/trapped index
not resolved. Recheck G12 radial n=8 with actual independent
G05 displacement shooting and node events. Radial n0 is
fundamental convention. All polar family fields remain None,
with alternatives and physical evidence; source-calibrated
family anchors require G14. No new mode count/coverage.

## R10/C1–C10. Execution, limitations and replay

New mode_identity.py, continuation.py, mode_profiles.py and
test_mode_identity.py. All existing equations and Cowling
admission code unchanged. 29-case final finite campaign,
170318 counted evaluations; 16 physical local candidates,
five tracked branches (four + one); separate analytical fixtures.
Initial module red is not behavioral proof. Actual red exposed
full-rank false adjoint result; fixed null-residual check and
missing-predecessor guard. Added comparison-space rejection,
degenerate anchor handling and unknown-multiplicity receipt.
Superseded finite runs retained as logs. No fresh-context native
reviewer exposed; same-context review and independent algebra,
exterior and radial checks. Full GR canonical adjoint norm,
stellar interface spectrum, global mode identity, damping of
new path points, completeness and G14 oracle remain unresolved.
No G14 execution in this node. Release NOT_CERTIFIED.

Reproduce with prior verified native binaries:
    export PYTHONPATH=python_frontend
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
    # G05_NATIVE_KERNEL G07_NATIVE_KERNEL G08_NATIVE_KERNEL
    # G10_NATIVE_KERNEL G11_NATIVE_KERNEL G12_LOW_NATIVE point to
    # exact prior libraries listed in native_reuse_receipt.json.
    python3 -m pytest -q python_frontend/tests/full_gr/test_mode_identity.py
    python3 artifacts/full_gr/G13/finite_audit.py

Retain exact committed JSON before replay. Node record lists
locked inputs, sources, scoped acceptance, checksums and exits.
