# RKTE INTERNAL03: native background and internal response integration

This task branch preserves two original merge parents: N02
`c87cb20c991e63f24503a7bfa2225d96af83a5a2` and RKTE02
`d4ae08ada3e29752985275c02ac92ed8cefe2fae`. During integration, production
completed N03 at `85dcc8395398735523dfd60a914cf895e515af90`; that immutable
commit was also merged. User production/N04 worktrees and processes are
independent and are not changed by this task.

## Mathematical and software contracts

The native `rkte_bridge` now calls N03 `solve_tov_contract` and carries the
finite-cutoff background contract, phase-side conventions, actual native
source backend, code execution revision and source byte identity to exported
profiles and optical backgrounds. It retains the existing barotropic
nonradial Cowling closure `Gamma1=Gamma_eq`. No chemical perturbation equation
was inserted into that eigensolver.

For the separate local chemical response, e(n,x) is energy per baryon,
H=e_xx is positive definite on the active composition tangent space,
d=-n e_nx is the beta-imbalance derivative with respect to delta(n)/n, and
M_c is a symmetric positive-semidefinite chemical mobility. In local time,

    d(delta x)/d(tau) = M_c [d delta(n)/n - H delta x],
    delta P = K_f delta(n)/n - n d^T delta x.

For a frequency s measured at infinity and lapse a=d(tau)/d(t_infinity),

    z=s/a,
    K(s)=K_f-n d^T(z I+M_c H)^(-1)M_c d.

`passive_response(H,mobility,d,n,s,Kf,lapse=1,du_mobility=None,active=None)`
uses this density factor n. H,d in MeV and n in fm^-3 yield moduli in
MeV fm^-3; mobility then has units 1/(MeV local-second). K_f is explicit;
it is never inferred from a cold equilibrium EOS. `geometric_response`
converts s[km^-1] to physical s[s^-1] with explicit c_km_s=299792.458.

The spectral construction writes M_c=L L^T on its resolved range and
diagonalizes B=L^T H L. If B u_j=gamma_j u_j, the nonnegative weights are
A_j=n (u_j^T L^T d)^2/gamma_j, so

    K(s)=K_f-sum_j A_j gamma_j/(z+gamma_j).

Original-coordinate linear solves are returned alongside the spectral
answer. The implementation distinguishes full equilibrium
K_eq=K_f-n d^T H^(-1)d from the accessible static K_0 when mobility has a
null space. For selected direct-Urca mobility with range basis Q,

    K_DU=K_f-n d^T Q(Q^T H Q)^(-1)Q^T d.

An inactive muon coordinate must be explicitly removed using the Boolean
`active` mask or omitted from the supplied one-dimensional system. A formal
infinite inactive susceptibility is not promoted to a second equilibrating
degree of freedom. The numerical mobility rank tolerance and any discarded
positive eigenvalues are returned. A caller retaining a known tiny physical
rate may set rank_rtol=0 and must inspect numerical conditioning. Poles within
floating-point resolution are rejected explicitly.

## Independent source reuse

Only the three standalone reference files from
`b21a9cb6a9d93283badbde4bc66c52b2b97a1d81` are imported. Their historical
branch is not merged. `independent_reference.py` validates pressure/energy
ordering, explicit equal-pressure jumps, controls and output geometry before
using the pinned C ABI. Build files are isolated from production cache.

This independent kernel uses RK4 and log-linear pressure/energy tables.
Pressure-grid and RK4 step changes are measured separately. The first table
row is a finite positive-pressure cutoff; k2 and Lambda remain cutoff
diagnostics. Slow-conversion propagation and an outward W-node count are
available in the upstream kernel but do not certify f/p1 identity here.

## Bounded validation and interpretation

The current M2 rapid and M3 slow f/p1 anchors use the unchanged immutable EOS
archive `299de43bb4f0a87ebfc4f1139ab3c8b51c344937ec3637cdff644e9ca8ab2c04`.
Migration accepts <=0.005 Hz relative to RKTE02 anchors and <=2e-7 relative
background changes. Native source and typed-background metadata must agree.
One joint native refinement is a sensitivity measurement. Independent table
and step refinement use the same source, central pressure and finite cutoff,
with a declared 5e-4 relative M,R comparison gate, not a mode-frequency gate.
The final execution receipt records actual commands, statuses and hashes.
No previous 40-star campaign is replayed.

The local response tests cover the one-channel analytic limit, n factor,
lapse/c units, noncommuting H/M, composition-coordinate covariance,
nonnegative spectral weights and positive-real viscosity kernel, constrained
DU and blocked channels, intermediate plateau, inactive-muon tangent space,
input failures and relaxation poles. Root-side consumption additionally
compares actual HHJ stellar inputs with its original-coordinate and independent
native C++ implementations; that is separate from Cowling mode validation.

## Reproduction

From the task checkout, set PYTHONPATH to python_frontend and all BLAS/OpenMP
thread counts to 1. Use an isolated TMPDIR. Prebuild the native library
serially. Run the targeted pytest files and then

    python3 -m compose_eos.rkte_internal_validation OUTPUT --build-directory BUILD

The task branch, exact final commit, code SHA manifest and retained Git bundle
are the code delivery. Local source copies used for inspection are working
copies and need not be duplicated in the research report archive.
