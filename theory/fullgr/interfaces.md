# G09: sheet-free moving phase interfaces in full GR

## R1–R4. Physical contract and sources

Static spherical perfect-fluid equilibrium from G03, with cold local
adiabatic response and canonical (-,+,+,+), exp(-i omega t).
Sharp Maxwell-like boundaries, equilibrium pressure and chemical
potential continuous, no stress-energy sheet, no surface tension.
Use inner = high-density, outer = low-density, [f]=f_out-f_in,
and a single outward-oriented normal on both sides. Radial coordinates
and displacement are areal-coordinate chart coefficients, not proper
distance or a gauge-invariant scalar by themselves. The joint
perturbed hypersurface geometry is gauge covariant.

Tonetto & Lugones, arXiv:2003.01259v2 (22 July 2020), Sec III,
Eqs (32)–(41), and (42); the rendered PDF pp.5–6 were inspected.
Kruger, Ho & Andersson, arXiv:1402.5656v2 (20 Aug 2014), Sec II E.4,
Sec III and Appendix C, gives the slow/material-interface geometry and
global layer matching construction. Text inspected; rendering page 9
failed. The first reference distinguishes rapid conversion and slow
conversion in nonradial oscillation, not a finite-rate kinetic model.
We do not import its frequency tables, infer a polar spectrum or assert
that all buoyancy modes disappear in every stratified EOS.
Source PDF byte hashes unavailable; no exact-byte acquisition claim.

G03 exact phase-local dense traces carry EOS identity, r, pressure,
energy density, chemical potential, n, Phi, Lambda, one-sided p', etc.
G09 admits only explicit slow/rapid conversion IDs; no-shell background
geometry and chemical potential are checked. Nonzero shell stress,
positive-pressure cutoff as vacuum, missing/finite-rate law and
mismatched/reordered/duplicated one-sided traces are rejected. A finite
kinetic law would require an independent constitutive flux/chemical
potential response, possibly surface dynamics and dissipation, not
a free mixing parameter between ideal limits. No shell model implemented.

## R5–R6. Moving surface, fluid and geometric junction

Let R be the equilibrium radius of the star in km. Internal chart
x=r/R, tau=ct/R, w=omega R/c, scaled energy and pressure e=epsilon R^2,
P=p R^2 in geometric units, H=e+P, g=dPhi/dx, L=dLambda/dx.
All primes in dimensionless equations below mean d/dx, except p_0'
in physical areal radius formulas explicitly indicated.
Let U=xi^r/R and eta be dimensionless interface displacement
(multiplied by R for physical displacement). Factor Y_lm exp(-iw tau).

The actual pressure perturbation on the moving surface is
 delta P_surface = Delta P + P' (eta-U).
Slow: U_i=U_o=eta and Delta P_i=Delta P_o.
Rapid: delta P_surface=0 on each side, with
 eta=U_i-Delta P_i/P'_i=U_o-Delta P_o/P'_o.
With P'=-H g and g continuous, continuity of normal energy flux gives
H_i(U_i-eta)=H_o(U_o-eta), hence Delta P_i=Delta P_o.
Baryon flux is also continuous since H/n is common at chemical
equilibrium (constant geometric conversion factor). No omega division
is needed for these algebraic rows; the nonzero-frequency fluid BVP is
separate from the exactly stationary problem. Slow has zero relative
fluid flux on each side. Tangential fluid slip is not constrained by
a nonexistent shear stress.

For the G07 scaled LD state y=(H1,K,W,X_s), X_s=X/Hc,
 d=x^(ell-1) exp(-Lambda), t=-x^ell exp(-Phi) Hc,
 U=d W, Delta P=t X_s.
H1,K and X_s are continuous and the algebraic H0 is continuous
because the G07 H0 denominator and all its background coefficients
depend only on continuous r,m,P,Phi,Lambda. Slow W is continuous;
rapid W_o-W_i=(t/d)(1/P'_o-1/P'_i) X_s. Thus the one-event shear
matrix is identity except the W,X_s entry; det=1. Rapid also preserves V
by substitution in the LD reconstruction, while slow can have V jump.
Do not use a pressure derivative interpolated across the discontinuity.

Independent geometry check: induced metric q_ab and extrinsic
curvature K_ab on the hypersurface x=x_j+eta Y exp(-iw tau).
The following is the general first variation in the common RW chart
(with background normal toward increasing x, B=exp(2Lambda),
and a,b coordinates intrinsic to the timelike cylinder):
 delta q_ab = h_ab + eta Y q'_ab,
 delta K_ab = [h'_ab-D_a h_xb-D_b h_xa
                -h_xx q'_ab/(2B)
                + eta Y(q''_ab-L q'_ab)]/(2 sqrt(B))
              -sqrt(B) D_a D_b(eta Y).
The harmonic time factor is implicit; D_a is the induced-background
covariant derivative. Background induced geometry continuous. The
linearized intrinsic and extrinsic rows are evaluated from one-sided
LD metric reconstruction, including the actual derivative of H0
via the TOV slope and the four LD ODEs, not assumed continuous.
The angular extrinsic jump contains -x^2[k']-2x eta[L] with
k=x^ell K. Using K' from G07 and TOV, this row is proportional to
[H U]-eta[H], which vanishes by the normal flux condition.
An independent numerical hypersurface calculation constructs the
embedding tangent vectors and normalized covector normal explicitly,
forms Christoffel symbols of a perturbed metric Taylor extension
on EACH side, and evaluates q=T^T g T and
K_ab=-n_mu (partial_ab X^mu + Gamma^mu_nu_rho T^nu_a T^rho_b).
Central difference in a small formal perturbation parameter checks
the coordinate formulas and the jump. This is independent geometry
evaluation on the same reconstructed field, not an independent bulk
eigenvalue solver. m=0, ell=2,3 checked. The exact symbolic audit checks
rapid pressure, energy/baryon flux, moving mass and angular V identity.

Free surface at finite density: Delta P=0, eta=U at R, match H1,K to
vacuum metric-only solution. Evaluate interior with finite chi and
H>0 exactly at surface; reconstruct vacuum metric using G07 formulas
without fluid denominators. Independent one-sided exterior H0 slope
is evaluated by local analytic vacuum extension/difference; no
difference through the density discontinuity. The exterior trace
agrees with displaced interior first/second fundamental forms.
At vanishing-density surface reuse G07 limiting basis, not the
finite-density endpoint routine. No positive-pressure vacuum gluing.

## R7–R9. Layer operator and radial mode movement

For n material layers, evolve center regular 4x2 basis on innermost
layer, 4x4 basis on each intermediate layer, and 4x3 free-surface basis
backwards on outermost layer. Unknown amplitudes count 4n-3 plus n-1
independent eta_j. For each interface impose H1,K,X_s continuity
(three rows) and eta equal to the prescribed trace from each side
(two rows). Total 5(n-1) independent rows in generic finite-frequency
interior => one complex solution line, not a QNM. For n=1 split the
smooth material at an artificial regular location with the identity
law. Row/column equilibration then SVD; require full row rank
(else UNRESOLVED_NULLSPACE); never multiply all interface transfer maps.
Normalize surface line, preserve eta, actual left/right states,
geometry and flux residuals. Interface radius and p' computed with
phase-local G03 queries, actual order from center outward. Exact
finite-density surface uses three independent data and X=0.
Native G07 LD kernel runs interior columns; exact x=1 point uses
Python because native G07 excludes endpoint. Fortran G09 shear
kernel tests single-event map parity and direct radial transfer;
block matching uses independent explicit eta rows.

To quantify actual frequency movement, use the full-GR radial
displacement/pressure system (G05) with signed lambda=omega^2 R^2/c^2.
u=xi^r/R, d=Delta p/Hc_geom (note d here is radial pressure variable,
not polar displacement factor); Hbar=(epsilon+p)/Hc_geom.
 u' = -(2/x-g)u-d/(Hbar chi_1),
 d' = Hbar[g^2+4g/x-8pi R^2 p B+lambda B/A]u-(L+2g)d.
Center leading u=x, d=-3 chi_c; finite density free surface d=0.
Independently integrate 2x1 center and surface bases and intermediate
2x2 bases. Unknown count 2n-2 plus n-1 eta; 3(n-1) matching rows
(pressure and two eta rows) -> square determinant, signed roots in
explicit brackets. Root verified by independent outward transfer
and relative singular value. The radial moving mass trace
delta m + eta R m' uses delta m=-4pi r^2 (epsilon+p) xi^r;
matching follows from energy flux. Moving pressure checked separately.
The signed real lambda representation is not a claim of completeness,
global stability, or mode order. All roots in the final finite
campaign happened to be positive; no unstable-root calibration.

Fixtures: CSS self-bound background, single, two and three actual
interfaces, close two jumps with h=.1001,.1; density jump -> 0
with SAME sound speed in every phase compared to single continuous
CSS law with same surface density. This tests smooth interior limit,
not an unphysical zero-density surface limit. Separately compare
G07 smooth analytic vanishing-density response.
Change jump heights independently of sound speeds, and vary bulk
phase sound speeds at fixed jumps; this is bulk stiffness, not
surface elastic stiffness or a finite-rate kinetic coefficient.
Both change selected radial roots. Empirical background-location,
one-sided p' and root change compared with refined TOV, smaller
center cut, smaller ODE step, tighter tolerances. No certified error
bound; no claim all branches followed or new interface g-mode found.
Near-zero and finite-rate spectroscopy remain G12/G14/G15 obligations.

## C1–C10. Reproducibility, limits, and handoff

New interfaces.py, gr_junctions.f90, test_gr_junctions.py. G03/G05/G07
sources unchanged. Final campaign records 39 cases, exact one-sided
events, source IDs, algebraic and independent geometric probes, 13
selected/refined radial roots, 11 polar interior responses, negative
controls and unit-preserving raw arrays. Initial fixture hc=.28,
max_step_h=.01 hit existing G03 nonmonotone-radius check. Retained
the failure and selected existing verified hc=.35 fixture with default
background controls; no G03 defect resolution claim.
No fresh native subagent available; same-context review plus independent
embedding and transfer computations. Source plugin batch timed out,
primary rendered pages retrieved independently, Exa secondary review,
Wolfram exact flux check. No PDF byte hash.
Resource S default 8 GiB unavailable under half-MemAvailable preflight;
serial 2 GiB, locked 64 cases/200000 counted operator evaluations
retained. Do not elevate ideal laws to finite-rate or shell support.

Reproduce from repository root in fresh scratch:
    REPO=$PWD
    mkdir -p /tmp/ns_g09_replay
    cd /tmp/ns_g09_replay
    gfortran -O2 -Wall -Wextra -Werror -fcheck=all -fPIC -shared \
      "$REPO/fortran_modes/src/gr_junctions.f90" -o libgr_junctions.so
    gfortran -O2 -Wall -Wextra -Werror -fcheck=all -fPIC -shared \
      "$REPO/fortran_modes/src/gr_polar_ld.f90" \
      "$REPO/fortran_modes/src/gr_polar_center.f90" -o libgr_polar.so
    export G09_NATIVE_KERNEL="$PWD/libgr_junctions.so"
    export G07_NATIVE_KERNEL="$PWD/libgr_polar.so"
    cd "$REPO"
    export PYTHONPATH=python_frontend:artifacts/full_gr/G09
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
    python3 artifacts/full_gr/G09/symbolic_audit.py
    python3 -m pytest -q python_frontend/tests/full_gr/test_gr_junctions.py
    python3 artifacts/full_gr/G09/finite_audit.py

Preserve committed audit JSON before replay. G10 owns outgoing DtN;
G11 consumes surface master line and explicit law receipts; G12/G14/G15
own low-frequency conditioning, interface mode identification and
independent time evolution. Existing axial sheet-free matching remains G08.
