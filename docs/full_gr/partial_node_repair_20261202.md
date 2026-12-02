# Partial-node repair, 2026-12-02

Base 5ef55ddc70fb42489438b147d862267b077d5a5a, tree
bc6a768d15ba16776153f08cab14a18a3610294e. Scope: G19, G21, G22, G25.
No G26 or subsequent dependent science node was executed. All locked
criteria and previous receipts remain immutable. This is a research
repair, not a public-release certification. Evidence in
`artifacts/full_gr/repair_20261202/`; third-party bytes and new local wheel
are preserved in the local backup, not published to GitHub.

## G19: numerical endpoint, high overtone, installed reproduction

Reproduced the G19 CSS endpoint rejection with both native and Python
background kernels, same central h=.35, max_step_h=.01. The last
enthalpy increment is of order 1e-17 and the final two state vectors
are byte-identical. The monotonic-radius assertion previously rejected
this representational duplicate. The repair admits only a final
duplicate when all earlier radii strictly increase, both integrated
state components are identical, the step is within the explicit
binary64 endpoint bound, and the two actual endpoint RHS increments
fit within one local rounding unit. No clipping, phase merging or
negative-step acceptance. Original red 2 failures, green 2 passes.
Comparison with .003, surface pressure, two phase boundaries and
radius inversion tested. This removes the specific historical failure,
not the whole G18 campaign/resource limit or a general CSS mode claim.

Independent conforming quadratic Rayleigh--Ritz discretization:
zeta=x^3 y, piecewise quadratic continuous y, natural free-surface flux.
Kij=integral(P zeta_i' zeta_j'-Q zeta_i zeta_j) dx;
Mij=integral(W zeta_i zeta_j) dx. Eight-point Gauss integration, mass
diagonal congruence before signed generalized eigensolve. Actual KR
energy-density n=1,K=100,rho_c=3e15 g/cm^3. n=8 FE target remains
2.9071702243371753 Hz versus G12 phase reference 29055.25186093047 Hz.
P2 meshes 32,64,128,256 errors 155.901,18.8361,1.48192,.0984231 Hz.
All sampled node counts 0..8. Fresh scaled phase at reference
25.132741273530854 (8*pi); at fine FE lambda 25.132832714958152.
The P1 target miss is removed for this fixture; no general spectral
bound and no public automatic error-envelope inheritance.

Rebuilt local wheel from current sources; offline target installation
with prior verified wheelhouse, separate cwd and import paths. Four
new tests passed installed, 438 full worktree regression tests passed.
Historical G19 admission manifest remains 7/16 mandatory; the newly
obtained frequency and background evidence is not a replacement for
all admission axes. Dipole public adapter and integrated uncertainty,
interface radial/polar spectrum and envelope, stratified g and high p
accuracy, polar-w count/envelope, stationary global nullspace, damping
API, optional forced response and fresh empty-window evidence remain
open. Redistribution not certified.

## G21: distinguish branch selection from model/equation discrepancy

Primary source Lockitch, Friedman, Andersson, arXiv:gr-qc/0210102v1,
Eqs.19--22 and Appendix A, Fig.3/7, Table IV. Actual PDF fetched
locally and SHA recorded. Web PDF screenshot fetch missed cache;
local pdftocairo vector conversion used instead. The explicit
C=.15 n=1 figure references are .5907 (r), .4313 (second hybrid);
C=.165 Table IV model 9 references .5796, .4206. Same EOS and
central compactness constructed; not a new empirical fit to kappa.

Extended angular truncation to 18, radial basis to 22 in bounded
diagnostic runs. Broad scalar minimization can select an unrelated
minimum or edge; narrower continuation bracket (.587,.593) recovers
r at C=.15 for L=10,14,18. Finest kappa=.5901684106113241,
relative reference error 0.00089993125. r reference target .001 is
met; direct vector extraction of thick solid black U2(R)=1 from
Fig.3 right panel, 91 path points, normalized endpoints, compared on
101 common radial points: overlap .9999967402675629 and relative L2
.00597965. This is a figure-level diagnostic of ONE component, not an
independent full eigenfunction dataset. Not a new physical global
norm or a proof of full mode identity.

At C=.15, secondary branch .4331878267 versus .4313 (relative .004377);
at C=.165, L=18 result .4226486789 versus .4206 (relative .00487085).
At C=.165 the secondary off-grid residual drops from ~3.57e-6 to
1.62e-7 with little frequency change. Thus a simple angular or radial
truncation explanation is disfavored. The frequency discrepancy
persists; source model/equation/branch identification remains open,
higher-order rotation and stratified/nonbarotropic regularization
are not implemented. Neither G21 partial acceptance is promoted.

## G22: independent nonlinear rotating equilibrium

Same physical n=1 rest-mass polytrope, p=K rho0^2, eps=rho0+p,
K=100 in nominal solar geometric mass units, hc=log(1+.256).
LORENE Debian 0.0.0~cvs20161116+dfsg-1.3build1: actual packages
downloaded and unpacked only to scratch, no system installation.
Built independent spectral Nrotstar with output-only observer; actual
inputs, stdout, result grids, observer source, libraries, binaries
and .deb hashes in the local backup. Explicit native G,c,unit density
and 10 km length scale conversion in run_lorene*.py. No rescaling
to observed outputs. Same Omega as historical RNS inputs, not
same forced axis ratio. Polar/equatorial coordinate radii distinguished
from equatorial circumference. Ten original independent calculations
(5 models, two spectral resolutions); ten additional asymptotic/
small-spin runs. All exited 0. At BU0/4/8, max relative discrepancy
across M,Mb,J,Re,re,rp,Omega <=3.911e-4, below original .002;
near shedding BU8 fine GRV2=-1.5524e-6, GRV3=1.07158e-5.
AC-G22-02 now PASS_SCOPED.

The zero-spin LORENE M and Re agree with a fresh TOV at 4.26e-10
and 1.49e-10. Historical G22 TOV metric/parity checks retained.
Extract Q from rho=nu-log B, gamma=nu+log B, even angular
polynomial moment integration and multiple 1/r fits;
Q_oblate=Qraw+4/3(1/4+b)M^3, b from the asymptotic gamma monopole.
Pappas--Apostolatos correction as used in historical G22.
Small additional spins at 1/4 and 1/2 of slow1, plus slow1 and
slow2, give leading coefficient extrapolation of M-M0, Re-Re0,
J/Omega and Q/Omega^2. The 'relative' fields for small additional
spins in raw run_lorene_far results use slow1 as reference and
are NOT used as cross-code comparisons. New coefficient audit uses
actual Omega, globals and Q, not those fields.
Fresh Hartle leading coefficients relative errors M2 6.21e-6,
Re2 3.88e-6, I0 1.92e-7, Q2 2.59e-6.
At historical slow1/2, total M and Re discrepancies fit the
unchanged G20 even omission indicator (1.67877e-5,2.71119e-4).
J and Q are *leading spin-dependent* quantities, relative next
order O(Omega^2); explicit comparison with existing eta scale,
.007275 and .029236. J errors .006177,.024900; Q errors
.005313,.021597. Both small spins meet the empirical order-aware
screen. This is a finite scoped truncation assessment, not a rigorous
uniform error bound. It explains why the previous RNS low-spin
M/Q comparison was insufficient; do not erase the original discrepancy.
AC-G22-01 now PASS_SCOPED. Prior AC03/04 only as originally qualified:
parity-even derivatives at fixed samples, legacy GRV2 coefficient
discrepancy retained, KEH j-law Ahat=1. No universal derivative or
mass-shedding theorem. G22 now PASS_SCOPED; G23 still blocked by G21.

## G25: complete interrupted A2(a) probe; polar solid block and matching

RNS A/B byte identities from G22/G25 backups. SA arXiv:0903.2437,
Table 2 A2(a), not exact historical DH model: reconstruct the same
A-only log-linear table used before, rho_c=4.110e15 g/cm^3.
Fixed geometrically graded RK4 grid N=512,1024,2048, precompute
background coefficients at endpoints and midpoints, reuse during
frequency solves; local caps, retain separate exterior counts.
At N=2048, compactified collocation and complex ray give
9104.7681013 Hz, tau=72.21958611 us, versus 9107.043 Hz and
72.028558 us, relative .0002498 and .0026521. Frequency difference
between exterior methods ~2.3e-8 Hz. Root mismatch 3.28e-15
on contour. This completes the previously resource-blocked
approximate (a) probe. Not a retroactive S-profile cap pass.
Exact DH composition/splice/mu remains missing, no fit of synthetic
material to published torsional values; AC03 remains partial.

Full-GR polar block from Krueger--Sotani 2411.03940v2,
Appendix A (33)--(41), signature (-,+,+,+), exp(-i omega t).
G07 dimensionless variables; H=e+p, mu=sH, state
(H1,K,H0,W,V,T2/s), so T2=0 at fluid contacts.
H2=H0+32*pi*mu*V, total normal traction combination
N=x^2 exp(-Phi) X+T1. Eliminate X,T1 using the two algebraic
equations; no division by omega^2 in the solid block. A singular
change of chart is required at exactly mu=0, not an arbitrary
small shear floor. Compare first five rows on well-prepared fluid
states with existing independent G12 equations and numerical total
derivative of H0. Maximum differences at s=1e-4,1e-6,1e-8
are .5872,.005976,5.977e-5; X errors 1.604e-5,1.608e-7,1.608e-9.
Sixth scaled traction row not certified by this local limit.

Actual synthetic shell BVP: G12 regular center two columns, solid
six equations (inner V free, T2=0), fluid envelope three columns,
H1,K,H0,W continuous and zero T2 plus Zerilli outgoing wedge;
total normal traction follows the algebraic relation. Do not impose
an extra X-continuity equation: for these states X is not total
traction, and Eq.(40) with T1 generally nonzero gives continuity of
the combined quantity. Explicitly check the combined quantity rather
than treating the source prose as a substitute for junction algebra.
Synthetic analytic EOS hc=.15, x=.8.. .98, s=.003. Two independent
outgoing methods and interior tolerances give k=.16603579041316
-2.015536389e-7 i (3337.947391 Hz), outgoing residual <5e-14.
Additional s=.001,.0003,.0001 local searches approach the G12 fluid
seed .1715339268-6.92864e-8 i at small s, last k=.1719884469
-7.69635e-8 i. The branches need not be identical through
avoided crossings. All combined normal-traction residuals
<=2.05e-10, whereas the X relative jump can exceed .71. This is a
new local full-GR polar calculation, not independent global elastic
spectral validation: no count, no full zero-shear family proof,
no full profile-based identity or damping error budget. Remain
RESEARCH_LOCAL_ONLY and DAMPING_UNRESOLVED; AC01 stays partial.
No modification of axial solution or its historical receipts.

## Disposition and review

G22 two AC promotions only; G19/G21/G25 retain partial status.
91 PASS_SCOPED / 5 PARTIAL_SCOPED / 32 NOT_RUN; 21 of 32 nodes
PASS_SCOPED, 3 partial. G26 remains the next independent ready node.
Historical public release stays NOT_CERTIFIED. Same-context adversarial
source/equation/numerical review; independent native agent dispatch
not available. Scope of local BVPs, branch mismatch and physical
inputs not silently promoted. No user-locked target was lowered.
The Q relative next-order comparison and choice of P2, LORENE,
narrow branch and finite repair budgets are research decisions,
explicitly documented rather than presented as prior authorization
of a universal result.
