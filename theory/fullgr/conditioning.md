# G12: low-frequency charts, phase resolution, damping uncertainty

## R1–R4. Scope and source map

Use G01 signature (-,+,+,+), exp(-i omega t), physical omega in rad/s.
x=r/R, w=omega R/c, k=omega M/c with M=GM_phys/c^2 in km.
Retain G03 background identities, G07 LD85, G08 axial, G09 junctions,
G10 outgoing sheet and G11 raw analytic determinant. G12 concerns
conditioning, not broad root enumeration or family assignment.
Test one smooth analytic equilibrium at hc=.15, with equilibrium
and frozen-composition responses; n=1-like vanishing-density endpoint.
High-frequency axial block and radial n=8 fixtures are separate.
A close sharp-interface pair is a separate fixed-frequency response,
not a smooth EOS derivative through a jump.

Sources: Krueger, Ho & Andersson arXiv:1402.5656v2 (2014-08-20),
Phys. Rev. D 92,063009 (2015), Sec III Eq (35), Appendix B
Eqs (B1)-(B9). Primary extracted text read; PDF page image retrieval
pp.22–23 cache miss. Their thermal F is H chi for our cold
conservative closure. They switch charts before discontinuities,
so do not assume a differentiable EOS across a jump. Our direct
surface V-frame experiment is an additional scoped construction.
Detweiler & Lindblom, ApJ 292,12–15 (1985), Eqs (5)-(11), extracted
text read; page image retrieval failed. Reuse G07 conventions and
G10 AKS gr-qc/9503014 complex-ray implementation. Kokkotas & Ruoff
arXiv:gr-qc/0011093v1, A&A 366,565 (2001), Eqs (7),(13)–(17):
signed radial Sturm-Liouville and absence of radiative monopole
damping; rendered page 2 inspected. Exa, SciSpace, Parallel
provided corroborating literature discovery. No new PDF byte hash.

Separate four numerical failure mechanisms: algebraic cancellation
in V reconstruction; physical buoyancy singular scale as w->0;
growth of high-frequency phase and ill-conditioned shooting basis;
small imaginary root component below empirical uncertainty.
A stationary current, radial conservative mode, and unresolved
tiny complex damping are distinct. A high-frequency candidate is
not automatically a named p/w overtone. G13/G14 classify families.

## R5–R6. Direct V chart and transform

As in G07, e=epsilon_geom R^2, p=p_geom R^2, H=e+p, Hc=H(0),
u=m_geom/r, A=exp(2Phi), B=exp(2Lambda), bL=exp(Lambda),
g=Phi_x, L=Lambda_x, gx=g/x. Let J=ell(ell+1),
n=(ell-1)(ell+2)/2 and Q=u+4pi x^2 p. X means the unscaled
LD pressure variable; actual LD fourth state is Xs=X/Hc.
chi=Gamma1 p/H, ce=dp/de along equilibrium.

Angular Euler yields

    X=H exp(Phi) [w^2/A V + gx/bL W + H0/2].

Eliminate X from rr constraint, without dividing by w^2:

    dV = n + 3u - 4pi x^2 e,
    dV H0 = -(J Q/2 - w^2 x^2/(AB)) H1
          + [n - w^2 x^2/A - B Q(3u-1+4pi x^2 p)] K
          + 8pi x^2 H [gx W/bL + w^2 V/A].

Here dV is a scalar denominator, not a derivative. For monotonically
nonincreasing equilibrium e, 3u >= 4pi x^2 e and dV>=n>0.
The LD denominator dX=dV+4pi x^2 H. Transformation determinant
from (H1,K,W,V) to (H1,K,W,Xs) is
    H exp(-Phi)/Hc * w^2 * dX/dV.
It is nonzero for nonzero w in the smooth bulk, but singular as
w->0 or H->0. This is a coordinate-conditioning statement, not a
physical spectral pole.

Define U=w^2 V/A+gx W/bL+H0/2 and
    b = p_x/(H chi) - e_x/H = g*(chi-ce)/(chi*ce).
The latter uses the TOV relation p_x=-Hg and equilibrium ce,
rather than differencing EOS tables. b=0 exactly for barotropic
closure; for frozen stratification b is generally nonzero.
The differential equations from Appendix B in G07 convention:

    x H1_x = -(ell+1+2u B+4pi x^2 B(p-e)) H1
                + B(H0+K-16pi H V)
    x K_x = H0+J H1/2-(ell+1-xg)K-8pi H bL W
    x W_x = -(ell+1)W+bL[x^2(U/chi+H0/2+K)-J V]
    x V_x = (x b+2xg-ell)V
            + x A b/(2w^2) (H0+2gx W/bL)
            + x^2 H1-bL W.

B1's x(L-g) equals -2uB-4pi x^2 B(p-e) by TOV. Differentiating
the X map with TOV derivatives and the four new rows recovers
the original G07 X row; independent mp chain-rule probes rebuild
geometry and derivatives (not a finite difference of the production
matrix). The remaining w^-2 term is physical buoyancy stiffness.
Do not subtract it or set it to zero for a stratified background.

The bounded-displacement w=0 limit satisfies
    delta p=-H x^ell H0/2 (in dimensionless pressure),
    b(H0+2gx W/bL)=0.
For b=0 the finite-displacement V-chart ODE has a regular local
limit (the buoyancy term is identically zero). For b!=0 the
second relation is a constraint, not an arbitrary V evolution
at zero frequency. Reject zero-frequency stratified IVP. H1 is
a scaled amplitude of h_tr proportional to w; this limiting chart
does not enumerate stationary velocity or gauge null spaces.
Keep G06 stationary constraints and global UNRESOLVED_NULLSPACE.

Center: regular H0=K, V=-W/ell, H1=(2ell K+16pi Hc W)/J.
Build second-order correction by extrapolating actual xM in x^2
and solve (2I-A0)B2=A2 B0; reject excessive correction at chosen
center cut. At the true vanishing-density surface, U_s=0 and
    W_s=-bL_s/g_s (w^2 V_s/A_s+H0_s/2).
Choose free surface coordinates H1,K,V_s; compute W_s directly,
rather than evaluating V_s by cancellation. This frame is invertible
relative to G07 for nonzero w, with determinant proportional to w^2;
do NOT use as an analytic frame across k=0. The surface expansion
reuses G07 pressure slope F_s and W derivative, and at regular
surface b term in V_x cancels by U_s=0. Hence
    V_x,s=(2g_s-ell)V_s+H1_s-bL_s W_s.
Propagate in V chart to fixed enthalpy match. Raw free surface
metric pair comes from G07 vacuum map; Xs(R)=0. Valid for the
supported n=1-like smooth endpoint and cold closure with
chi/ce ->1 there. Compare actual LD and V-chart eigenpairs at
nonzero frequencies. A hybrid fixed match pressure-chart option
is also supplied. Never differentiate through jumps; G09 matching
remains separate.

## R7. Phase resolution and scaled propagation

Axial high-frequency test: x master state (Z,P/s) with constant
s=max(1,abs(w_center)). Use regular center series and propagate
regularized center to a fixed first cut. On each phase-local
segment propagate raw 2x2 fundamental matrix with a fixed
phase-resolving mesh. Estimate characteristic rate max(1/F)
on 65 actual background points, choose N so
    (|w_center|+radius_w) max(1/F) Delta x <= pi/8.
This is a sampled characteristic-scale target, not an analytic
bound on phase near turning points. Refine phase resolution by
halving target and compare physical residual. Keep exact density
interface cuts and one-sided coefficients. Use a global block
matrix with independent node states and two boundary amplitudes;
each T_j y_j-y_{j+1}=0, y_0=center*a, y_N=outgoing*b.
Native column equilibration avoids overflow/underflow by scaling
before norm evaluation. Segment relative singular values and
global next singular value are rank diagnostics. Positive row/
column equilibration changes complex determinant by a real
nonanalytic factor: use only as local zero locator, not winding
or holomorphic derivative. G11 raw determinant remains counting
authority. Independently compare to single shooting and G10
outgoing complex contour. No new contour count or high-w family
ordering in G12.

Radial phase test: G05 zeta,Pi=P_SL zeta_x. For positive fixed s,
theta=atan2(zeta,Pi/s), hence
    theta_x = s cos^2(theta)/P_SL + (Q_SL+lambda W_SL) sin^2(theta)/s.
Use true unwrapped phase, two-sided matching, independent finite
element and displacement node counts at n=8. Sample accepted
phase-step increments; refine the mesh and check convergence.
Radial lambda=omega^2 R^2/c^2 is signed; stable radial fixture
has zero gravitational-wave damping by spherical symmetry only,
not a statement about viscosity or reactions.

## R8–R9. Error budget

For fixed finite controls estimate changes in physical omega from
background (recomputed TOV and mass), interior cutoff/integration,
surface expansion, exterior method, root polish and roundoff.
Compare physical omega rather than k when M changes. Use
fixed forward derivative and bounded chord iterations near
previously located candidate, evaluate every corrected state and
retain final residual-derived correction indicator; no completeness
claim. Local roundoff indicator uses 64 epsilon ||Mscaled||/
|u^H Mscaled' v| at a simple candidate with fixed column scales
during derivative comparison. This is a heuristic backward-error
amplification, not a rigorous forward bound. Independently rebuild
G10 compactified matrices in 40/70-digit arithmetic, with actual
mp nodes/linear algebra; estimate induced root shift via determinant
derivative. Only exterior arithmetic escalated, background/interior
remain binary64. Local mp RK4 checks use original LD equations and
actual sampled G03 background, not arbitrary-precision TOV. Compare
mesh and arithmetic explicitly; exact barotropic local zero
equations also checked. Distinguish observed differences from
rigorous interval estimates.

Damping estimate: let v=Im omega and u=sum nonnegative empirical
error contributions. Screen with abs(v)<=5u. Return
DAMPING_UNRESOLVED, no lifetime, sign interval v +/- 5u
(includes possible unstable sign). Otherwise give empirical
resolved status and time interval from reciprocals of
abs(v) +/- 5u. A stationary nonradiating current or conservative
spherical radial GW channel may use ABSENT_BY_MODEL with explicit
reason and no inferred finite lifetime. A failed precision rung
does not become mode absence. Explicit finite 16/40/70 precision
ladder, 256 phase cells, maximum n=12, ell=4 policy bounds,
fixed 64 cases and 200000 evaluation cap; actual tested ranges
smaller than policy limits. No arbitrary relaxation. High-p fixture
tests that increased exterior precision does not cure surface
error; retain unresolved status. No on-cut G10 continuation,
no stationary global kernel certification, no interface-spectrum
certification.

## R10/C1–C10. Reproducibility

New lowfreq.py, precision_policy.py, scaled_propagation.py,
two native Fortran kernels and focused tests. Predecessor physics,
locked plan, benchmark and source registry unchanged.
G12 numerical results and exact controls in finite_audit.json.
First campaign hit locked operator cap; retained log. Revised
finite campaign reduces redundant local determinant calls, not
tolerances. Initial module-red tests not behavioral regression
proof; native parity and negative fixtures executed. Independent
fresh-context reviewer not exposed; same-context review plus
independent algebra and numerical paths. G13 only after scoped
G12 acceptance, release remains NOT_CERTIFIED.

Replay from repo root with native G05/G07–G11 libraries already
built per predecessor records. Build G12 in fresh scratch:
    REPO=$PWD
    mkdir -p /tmp/ns_g12_replay
    cd /tmp/ns_g12_replay
    gfortran -O2 -Wall -Wextra -Werror -fcheck=all -fPIC -shared \
      "$REPO/fortran_modes/src/gr_polar_lowfreq.f90" -o libgr_lowfreq.so
    gfortran -O2 -Wall -Wextra -Werror -fcheck=all -fPIC -shared \
      "$REPO/fortran_modes/src/gr_scaled_propagation.f90" -o libgr_scaled.so
    export G12_LOW_NATIVE="$PWD/libgr_lowfreq.so" G12_SCALED_NATIVE="$PWD/libgr_scaled.so"
    cd "$REPO"
    export PYTHONPATH=python_frontend
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
    # G05_NATIVE_KERNEL,G07_NATIVE_KERNEL,G08_NATIVE_KERNEL,
    # G09_NATIVE_KERNEL,G10_NATIVE_KERNEL,G11_NATIVE_KERNEL
    # must point to the respective validated shared libraries.
    python3 -m pytest -q python_frontend/tests/full_gr/test_conditioning.py
    python3 artifacts/full_gr/G12/symbolic_audit.py
    python3 artifacts/full_gr/G12/finite_audit.py

Preserve committed audit JSON before replay. Native hashes, exact
input byte identities, command exits and scientific scope recorded.
