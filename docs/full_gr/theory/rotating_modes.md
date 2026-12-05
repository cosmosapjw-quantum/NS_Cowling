# G21: relativistic slow-rotation inertial hybrids, partial qualification

## R1–R4: physical model, conventions and source scope

Use the G20 smooth, uniformly rotating background with only its O(Omega)
frame dragging. The phase convention is exp(i m phi - i omega_in t),
t is asymptotically normalized, and omega_co = omega_in - m Omega.
Lockitch–Friedman–Andersson (LFA) use the opposite time-frequency sign
and kappa=(sigma+m Omega)/Omega=-omega_co/Omega. Thus
omega_in=(m-kappa)Omega. Both m and Omega sign reversals were tested.
No magnetic field, viscosity, composition buoyancy, elastic crust,
differential rotation or rotating interface is included.

Sources: Lockitch, Andersson & Friedman, Phys Rev D 63, 024019
(arXiv:gr-qc/0008019v1), the isentropic degeneracy and hybrid limit;
Lockitch, Friedman & Andersson, arXiv:gr-qc/0210102v1, Eqs.(5),
(19)–(22), (27)–(34), (41)–(42), App.A, Tables II/IV, Figs.3/4;
Lockitch, Andersson & Watts, arXiv:gr-qc/0106088v2 for the singular
axial equation and regularization limitations. Primary extracted text
checked; PDF page screenshots failed (cache misses); no byte-locked
PDF or numerical same-model published profile arrays are claimed.
Kraav et al.'s nonanalytic slow-rotation results in Cowling are
context, not an independent full-GR oracle here.

The LFA n=1 rest-mass polytrope is p=K rho^2, e=rho+p,
h=ln(1+2K rho), rho=expm1(h)/(2K), chi=dp/de=1-exp(-h),
de/dh=exp(2h)/(2K). Here densities are geometric km^-2.
This is NOT the KR energy-density polytrope. K=160.7001460058232
km^2 is chosen by length scaling to reproduce the reported R=11.55 km
of Table II model 9; h_c=.28028507245107614 was located in the pilot
at compactness .165, then frozen. Matching C and radius fixes the
dimensionless EOS family and scale, not unrounded source input bytes.
Baryon rest mass is separately integrated, not identified with M.
The weak-field fixture uses h_c=.0003. The only G20 source change
is admitting the explicit new EOS kind to its existing smooth-surface
guard. No change to the Hartle equations, matching or old EOS branches.
The prior G20 receipt is historical; G21 records new source and
background identities. Native G20 binary reused with verified hash.

The O(Omega) inertial equations follow from degenerate stationary
current subspaces. Their spherical ancestors are G06 stationary axial
and G12 barotropic polar zero constraints, not the ordinary finite
frequency spherical QNM list. Global static kernel dimension and
finite-frequency ancestor continuation remain unmeasured.
We choose the real coupled near-zone spectral pencil, not a single
axial equation or a new 2D time evolution. The latter would need a
different rotating radiation and gauge contract.

## R5–R6: dimensionless coupled operator

Use x=r/R, H=(e+p)R^2, g=Phi_x, S=Phi_x+Lambda_x,
B=exp(2Lambda), N=exp(-2Phi), w=bar_omega/Omega, T=w'+2w/x-2gw.
Primes below are d/dx. Let L=l(l+1) and
q_l=sqrt((l^2-m^2)/(4l^2-1)), zero at/below |m|.
For the axial-led family axial U_l,h_l occur at l=|m|,|m|+2,...,
polar W_l,V_l at |m|+1,|m|+3,... . The underlying rank-one rotation
coupling connects opposite parity l±1; combined vorticity rows also
connect axial l±2. No pure-axial ansatz for the hybrid.

Mass conservation (LFA 19), scaled by H_c:
H(W+x W'-LV)+x(H'+HS)W=0.
Static axial metric equation (20):
h''-S h'+[(2-L)B/x^2-2S/x-2/x^2]h-4S U/x=0.
Vorticity theta-phi (21):
L kappa(h_l+U_l)-2m w U_l
 +(l+1)q_l[x T W_(l-1)-2(l-1)w V_(l-1)]
 -l q_(l+1)[x T W_(l+1)+2(l+2)w V_(l+1)]=0.
Define D(f)=(N f)', J(f)=(N w f)' and
F_j = D(V_j)+NB[16 pi x H/(j(j+1))-1/x]W_j.
Vorticity r-theta row (22) in the implemented combination:
m kappa D(U_l+h_l)
 + kappa[(l-1)q_l F_(l-1)-(l+2)q_(l+1) F_(l+1)]
 +(l-2)q_(l-1)q_l[-2J(U_(l-2))+(l-1)NT U_(l-2)]
 +m q_l[-2J(V_(l-1))+(l-1)NT V_(l-1)]
 +2[(l+1)q_l^2-l q_(l+1)^2]J(U_l)
 +NT[m^2+L(q_l^2+q_(l+1)^2-1)]U_l
 -m q_(l+1)[2J(V_(l+1))+(l+2)NT V_(l+1)]
 +(l+3)q_(l+1)q_(l+2)[2J(U_(l+2))+(l+2)NT U_(l+2)]=0.
R H1_l=-16 pi H B x W_l/L. The source equations have stationary
metric perturbations in the O(Omega) near-zone expansion; this is
not Cowling but is not the full finite-rotation Einstein–Euler
radiative boundary problem.

The center basis U,h~x^(l+1), W,V~x^l times polynomials in x^2,
with W carrying (1-x^2), gives analytic origin regularity and W(1)=0.
Angular harmonics are regular at the axis for the supported |m|.
For h match to the decaying static exterior
h_ext=x^-l 2F1(l-1,l+2;2l+2;2C/x).
Its logarithmic derivative at x=1 is -l-2C ab/c
times F(a+1,b+1;c+1;2C)/F(a,b;c;2C), a=l-1,b=l+2,c=2l+2.
No outgoing-wave or radiation flux matching is implied.

Oversampled real rectangular Chebyshev pencil A+kappa B;
first construct a constraint map from free U,W to h,V. Exact Robin
nullspace for h followed by least-squares stationary metric solve,
and least-squares continuity solve for V, precede dynamical fitting.
Enforce U_|m|(1)=1 exactly, scan a specified signed kappa bracket,
minimize scaled dynamical residual by QR least squares, retain the
local candidates. Independently sample all rows on an off-grid
radial mesh and evaluate omitted angular rows by zero padding.
The row floor and leading-column scale are independent of polynomial
degree; full row norm is an alternate weighting check, not another
physical reference. Finite residual minima and profile overlaps
do not certify isolated roots or global spectral completeness.
This is a bounded dense projected solve exploiting block structure,
not a general sparse global eigenvalue solver.

For C->0, w->1, h->0 and the sectoral r solution U=x^(l+1),
W=V=0 solves the Newtonian equations at kappa=2m/L. Wolfram and
exact rational substitution give zero for both retained vorticity
rows and the omitted l=4 row for l=m=2. Omega=0 is a stationary
degeneracy, and is rejected as a finite mode request.

## R7–R9: actual verification and limits

Matrix frozen in specs/full_gr/rotating_mode_matrix.json before the
final campaign, two compactness values, eta=.008,.002,.0005, angular
cutoffs 6,8,10, radial degrees 7,11,15 on the declared subset
(not Cartesian all combinations), two branch windows. Actual
33 cases and 19213 counted evaluations in 7.706 s; 2 GiB address
limit, one BLAS thread; count includes samples, fits, quadrature,
native point calls, not every scalar linear algebra operation.
Pilot runs and regressions are separate. Weak compactness
.00029979250666050663, kappa_r=.6665546540838482, U2 relative
profile L2 difference from x^3=.00011919476391511587.
kappa_i=.517197062548261 vs Newtonian N1 .5173.

Table model C=.16500000000003218, M_geom=1.9057500000003718 km,
R=11.55 km, baryon rest mass=1.3997223085091817 nominal solar masses.
Relative M and baryon mass differences from rounded Table II:
.000300539, .000198351. Frame dragging w center=.5349826692643218,
surface=.895582525808122. r anchor kappa=.5791061006735233
vs Table IV .5796: relative error .0008521382444, within .001
target but exceeds printed rounding halfwidth .00005.
Secondary candidate .42265051808061893 vs .4206: relative error
.0048752213, TARGET_MISSED. A small discretization residual alone
does not establish the correct reference root or branch identity.
Same-model independent eigenfunction comparison BLOCKED_REFERENCE:
the published Fig.3/4 profiles use C=.15, whereas Table IV model 9
uses .165, and numerical arrays were not acquired. No fabricated
digitization or exact same-model eigenfunction claim.

Table r positive fluid norm weights: A2 .992631322, A4 .005591085,
P3 .001775036, with nonzero further harmonics. Weak r A2
.999999991229. These are interior diagnostic weights (H exp(Lambda-Phi)
and radial/polar angular factors), not gauge-invariant mode energies
or percentages of emitted radiation. Common-grid normalized overlap
with cutoff and degree variants exceeds .9999991 on the table r branch.
Angular and radial fine-pair kappa changes are 2.11487e-5 and
1.37626e-7 relative; alternate row weighting 4.65134e-6.
Off-grid row max 4.51308e-5, omitted angular max 4.28690e-4,
surface Robin absolute residual 2.65e-14. Fortran point residual
agreement on actual solved profiles max 8.45e-15 across r anchors.
This verifies native residual evaluation, NOT an independent native
eigenvalue solver. The second candidate has very small residual
but misses the reference; exact cause (model rounding, operator,
local branch selection, or residual conditioning) is not established.
The initial full fit pilots showed degree/weighting sensitivity;
constraint projection changed the method, not the acceptance target.

At the three spins kappa is unchanged in this leading-order pencil;
physical frequencies scale with Omega. This is not evidence of
convergence under adding O(Omega^3) corrections, which are NOT_RUN.
No measured frequency truncation bound at finite spin, no radiation
error bound. The observed real-frequency branches are local
near-zone candidates. Only m=±2 and axial-led tested; the API admits
other |m|=2..4 within its declared layout but these are unqualified.
No generic gravito-inertial calculation or polar-led mode certification.

Kojima diagnostic: drop polar variables only in the formal singular
axial reduction. alpha=L kappa/(2m), (alpha-w)U+alpha h=0.
Metric equation in j=exp(-Phi-Lambda) weighted weak form gives
K h=-D U. Conforming FE with regular x^(l+1) basis and exterior
Robin; solve D_w U=alpha (D-D K^-1 D)U. This is an actual finite
generalized eigenproblem for the formal reduction, NOT the coupled
isentropic problem or a physical stratified EOS solution.
The degeneracy band alpha in [w(0),w(1)] corresponds to kappa in
[.35665511,.59705502] for m=l=2. Mesh 16,32,64 gives 17,33,65
in-band eigenvalues respectively; tiny algebraic residual does
not distinguish these from discretized singular spectral features.
All remain SINGULAR_UNRESOLVED; outside candidates are unvalidated.
No physical absence of a discrete r-mode is inferred.

CFS diagnostics: canonical E follows the leading-order LFA Eq.(42)
integral with arbitrary surface normalization U_m(R)=1; interior
integral includes axial U(U+h) and the W,V terms. The dimensionless
record is E_c/(R mean energy density), with R-scaled H convention,
i.e. normalization-dependent and not a nonlinear physical energy.
For the table r anchor eta=.008, omega_in=1339.9461151 rad/s,
omega_co=-546.1146467 rad/s, normalized E_c=-.2674390818.
Opposite pattern speeds and negative leading canonical energy support
a kinematic CFS candidate. Physical outward GW flux would be
nonnegative, but neither actual flux nor Im omega was computed.
Return null for Im omega and amplitude time; DAMPING_UNRESOLVED.
A conservative real pencil is not a proof of zero growth/damping.

## R10 and C1–C10: execution and handoff

New module rotating_modes.py, native point kernel
fortran_modes/src/perturbations/slow_rotation_blocks.f90 and
test_inertial_modes.py. Exact inputs, per-mode profiles, failed
reference comparison, native and local fit diagnostics saved in
artifacts/full_gr/G21/finite_audit.json. Pilot JSON and historical
operator snapshots retained; the snapshots are not installed replay
modules. The final audit script is the reproducible campaign:
set G20_NATIVE_KERNEL to verified G20 libgr_slow_rotation.so and
G21_NATIVE_KERNEL to the compiled point library; run
PYTHONPATH=python_frontend:. python3 artifacts/full_gr/G21/finite_audit.py
with single-thread BLAS and bounded resources. Build command in receipt.
The first red was a missing module, not a proven behavioral red.
Native fresh-context subagent/reviewer unavailable; same-context
review and actual independent analytic limit/native equation checks only.

AC-G21-01 PASS_SCOPED, AC-G21-02 PARTIAL_SCOPED,
AC-G21-03 PARTIAL_SCOPED, AC-G21-04 PASS_SCOPED (diagnostics only;
conditional growth-rate validation not triggered because none reported).
The node is PARTIAL_SCOPED. G22 independent equilibrium comparison
can proceed; dependent rotating-mode release remains blocked.
G23/G24 must revisit the same-model eigenfunction comparison,
secondary-branch reference miss, O3 operator and nonbarotropic
regularization; no conversion of these unknowns to solved fields.
No changes to the G19 partial qualification or G20 historical receipt,
no public rotating-solver certification, no execution of G22.
