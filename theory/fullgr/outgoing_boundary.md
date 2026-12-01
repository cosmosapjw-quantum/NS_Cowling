# G10: Schwarzschild outgoing exterior and projective DtN

## R1–R4. Physical and analytic contract

Canonical signature (-,+,+,+), exp(-i omega t), omega physical rad/s;
M=GM_phys/c^2 in km, x=r/M, k=omega M/c (c in km/s).
Radiative ell>=2, axial RW and polar Zerilli. An isolated exterior
problem can be instantiated with a geometrized mass and r>2M.
A stellar handoff MUST originate from G03's vacuum-matched Background,
p(R)=0, continuous metric/normal curvature, infinity-normalized time.
Reject positive-pressure truncation as a physical vacuum surface.
No shell, rotation, or general time-dependent exterior. G06 handles
exceptional ell=1; zero frequency is a separate analytic problem.

Primary source: Andersson, Kokkotas & Schutz, arXiv:gr-qc/9503014v1
(8 March 1995), MNRAS 274,1039–1048, Secs 3–5, especially their
complex ray and anti-Stokes discussion (preprint pp.4–6, Eqs 18,27).
Their time convention uses the opposite sign of damped Im omega;
our convention requires exp(+ik x_*) and Im k<0. Primary extracted
text verified. PDF screenshots pp.4,6 failed (cache miss), no byte hash.
Leins, Nollert & Soffel, PRD 48,3467 (1993), DOI
10.1103/PhysRevD.48.3467, publisher abstract and AKS description
of their continued fraction/Wronskian methods verified, not full
coefficient transcription. G10 chooses the alternative independent
collocation allowed by AC-G10-02 instead of implementing an unverified
continued-fraction recurrence. Samuelsson, Andersson & Maniopoulou,
arXiv:0705.4585v2 / CQG 24,4147 (2007), characteristic compactification
plus complex phase function, supports selection at infinity; our
collocation discretization derived below is a separate implementation.
Casals & Ottewill, PRD 87,064010 (2013), DOI
10.1103/PhysRevD.87.064010, and PRD 86,024021 (2012) establish the
negative-imaginary frequency cut of Schwarzschild Green functions.
We do not compute branch discontinuities or on-cut QNMs.

The outgoing analytic solution is a Jost solution on a specified
frequency sheet, NOT a stellar spectral root. Its nonzero solution
line is a point in CP^1. The ratio DtN = P/Z (in chosen units)
can be singular when Z=0 even though the outgoing line is regular.
A stellar QNM requires matching to a regular center/fluid interior.
The exterior Dirichlet zero in this node is not such a match.
Normalization and complex phase matter to analytic determinant/winding
calculations; a normalized absolute wedge is only an error metric.

## R5–R6. Equations, phase strip, asymptotics, independent method

Let f=1-2/x, J=ell(ell+1), n=(ell-1)(ell+2)/2.
Dimensionless Schwarzschild potential U= M^2 V:
 U_RW=f(J/x^2-6/x^3)
 U_Z=f 2[n^2(n+1)x^3+3n^2 x^2+9n x+9]/[x^3(nx+3)^2].
Physical V in km^-2 is U/M^2, in SI m^-2 another 1e-6 factor.
The wave equation is Z_{**}+(k^2-U)Z=0, d_*=f d_x,
x_*=x+2 log(x/2-1). Use the principal logarithm, real for x>2,
continued into the upper half plane without crossing the radial cut
x real <=2. The pole at x=-3/n of the polar coefficients is avoided.

Outgoing phase factor Z=exp(ik x_*) A, P=exp(-ik x_*) Z_*.
Define B=f A_x; P=ik A+B. Then
 A_x=B/f, B_x=(U A-2ik B)/f.
This is the actual complex Fortran point ABI; it avoids evaluating
exp(ik x_*) during integration and preserves a raw analytic
normalization A(infinity)=1 rather than rephasing the solution.
Physical state is exp(ik x_*) (A,P); log_phase is stored.
For x=x_match+exp(i theta)s, use chain rule dx/ds=exp(i theta);
select Im(k exp(i theta))>0. Default theta=-arg(k)+0.35 clipped
below at 0. Numerical allowed ray 0<=theta<0.9pi with
Im(k exp(i theta))>0.03 |k|. This lies on the outgoing-decaying
side of the asymptotic anti-Stokes ray; incoming amplitude divided
by the outgoing phase grows exponentially there. For right-half-plane
k continue from the retarded solution, use one upper ray without
winding around radial singularities. Allow positive imaginary k,
reject exactly negative imaginary k without lateral prescription,
negative Re k (explicit reflection symmetry needed), and k=0.
Numerical guard 1e-4<=|k|<=5 is not a certified domain.

For q=1/x, write U=f q^2 G(q). The outgoing amplitude equation is
 f q^2 A_qq+(2q-6q^2-2ik) A_q-G(q)A=0.
G_RW=J-6q; G_Z=2[n^2(n+1)+3n^2 q+9n q^2+9q^3]/(n+3q)^2.
With A=sum a_j q^j, a_0=1, G=sum g_j q^j,
 2ik(j+1)a_{j+1}=j(j+1)a_j-2(j-1)(j+1)a_{j-1}
                  -sum_{m=0}^j g_m a_{j-m},
where the negative-index term is zero at j=0.
The code derives g_j by rational polynomial division. It evaluates
A and B=-f q^2 A_q at finite complex endpoint, records last term
size, then integrates inward with DOP853. This is an asymptotic
truncation, not a convergence proof. Flat ell=2 reduces exactly to
1+3i/(kx)-3/(kx)^2. Symbolic check at rational k verifies the
truncated residual through order 6 for both parities.

Independent compactified collocation: choose b=exp(i theta)L,
a=x_match-b, x=a+b/z, z in [0,1], with z=0 at infinity.
d_x=-z^2/b d_z, q=z/(az+b). The actual equation is
 z^2 A_zz + [2z-b(f_x+2ik)/f] A_z
           -b^2 G(q)/[f(az+b)^2] A=0.
At z=0 the limiting equation is -2ik b A_z-J A=0.
Impose A(0)=1 and collocate the second-order ODE at all other
Chebyshev-Lobatto nodes including z=1. Incoming scaled solution
diverges at z=0 on chosen ray; regularity selects outgoing.
The numerical endpoint derivative is NOT imposed from the IVP
series. Its residual is recorded. Row equilibrate the matrix,
solve, obtain P=ik A-f A_z/b at z=1. Record matrix condition,
nodes, compactification scale, algebraic residual, and disagreement
with independently propagated contour. No proof of convergence of
Chebyshev expansion at the irregular singular endpoint is claimed.
An exact symbolic computation derives the compactified operator.

For real k, J_flux=Im(conj(Z) Z_*)=k for A(infinity)=1 and is
conserved. Incoming conjugate has flux -k. This Wronskian current
is dimensionless, not a gravitational luminosity. Compare a pair
of independent Cauchy states W=det[(A,P)_1,(A,P)_2] exp(2ik x_*);
its physical Wronskian is conserved. Independently sample the
unscaled local wave and finite-difference the original second order
equation. Extra exact parity check: define
 W0=n(n+1)/3, W=W0+3f/[x(nx+3)].
 U_RW=W^2-f W'-W0^2, U_Z=W^2+f W'-W0^2.
Thus Z_Z=(d_*+W)Z_RW/(ik+W0) when denominator nonzero, preserving
outgoing normalization. SymPy and Wolfram verify the partner
identities; four actual fixed-frequency transforms compared.

## R7–R9. Finite validation and poles

16 primary fixed frequency probes: ell=2 both parities at
 k=.3, .18-.001i, .25-.35i, .35-.84i, .0002-.4i, .1i,
x_match=5; ell=3,4 both parities at .25-.35i, x_match=8.
Weak/strong damping and near-cut right-hand probes are distinct;
these do not evaluate the cut or establish a continuous certified
frequency rectangle. Both methods agree in line, DtN and raw
normalization at primary probes. Use distance |det(a,b)|/(||a||||b||)
as phase-invariant line error. At strong damping and near-cut point
vary contour angle, endpoint, asymptotic order, IVP tolerance,
collocation nodes/scale, and match radius with actual real propagation.
Independent arbitrary precision 40/70-digit collocation reconstructs
all nodes, geometry and matrices in mp (not recast binary64 matrix),
with 36/52 node-order comparison. Error metrics are empirical,
not rigorous interval bounds.

Real-axis plane-wave backpropagation from x=55 to 5 for
k=.35-.84i gives almost orthogonal line relative to contour result.
At x=5, ell=4, k=.015-.0001i, default 80-point compactification has
roughly 0.49 normalization error for both parities despite a small
line error; status UNRESOLVED_OUTGOING. Changing to points=128,
scale=20 yields pair agreement for THESE two probes. Do not infer
general low-frequency certification; no automatic retry hides failure.
The log-cut mutation changes physical amplitude by exp(-4pi k)
on adding 2pi i to log(x/2-1), without changing the projective
line. Preserve raw log phase, reject radial branch crossings and
wrong time sign. Wrong outgoing sign is caught by flux. Missing c
example lands outside the declared numerical frequency scale;
this is not a universal dimensional-error detector.

Numerically locate one axial ell=2 exterior Dirichlet zero at x=8
using a root of A alone, initialized near flat polynomial root.
Refined contour and independent 112-point collocation agree;
P remains nonzero, so ratio chart switches to inverse Z/P.
Report the pole in registry with classification
DTN_CHART_POLE_NOT_STELLAR_QNM and never count as a star mode.
Branch point k=0, frequency cut, and radial coefficient singularities
recorded separately. No full DtN pole inventory or cut continuation.

## R10 and C1–C10. Actual integration and G11 handoff

New exterior.py, gr_exterior_complex_contour.f90, independent Python
compactified collocation and tests. No changes to old Cowling or
G03/G07/G08/G09 equations. Native RHS in actual contour; Python
drives integration and collocation. Source paths for continued fraction
are proposals; use independently derived collocation per acceptance.
Actual G07 smooth polar, G08 axial and G09 rapid-layered polar
interior surface data evaluated at a single specified complex frequency;
convert exterior derivative P_M to P_R=(R/M) P_M. Report nonzero
normalized mismatch, not a QNM solution. No G11 root search.

For G11 analyticity: do NOT wind the absolute normalized wedge,
SVD phase-normalized interior state or an adaptive chart ratio.
Use a fixed homotopic ray, fixed endpoint/order and analytic phase
normalization on each contour segment; return raw complex pair
and analytic log phase. Interior analytic frame/determinant still
requires G11 construction; current G07/G09 normalized response
does not by itself furnish that frame. Pair agreement at an
individual frequency is not an error bound over a root contour.

Current status AGREE_SCOPED denotes pair agreement only, not
guaranteed outgoing precision across the plane. Preserve failed
default low-frequency probes and on-cut rejection. C9 fresh native
subagent unavailable; same-context review and independent
algebra/collocation/propagation checks. Source access limited as
above; no source PDF bytes claimed. TDD initial red is absent
module/native library, not behavioral failure of an existing solver;
scientific negative controls are separately executed.
Default 8 GiB profile S fails available-memory preflight; serial
2 GiB allocation used with fixed 64 cases/200000 counted limit.

Reproduce in fresh scratch, repo root:
    REPO=$PWD
    mkdir -p /tmp/ns_g10_replay
    cd /tmp/ns_g10_replay
    gfortran -O2 -Wall -Wextra -Werror -fcheck=all -fPIC -shared \
      "$REPO/fortran_modes/src/gr_exterior_complex_contour.f90" -o libgr_exterior.so
    gfortran -O2 -fPIC -shared "$REPO/fortran_modes/src/gr_polar_ld.f90" \
      "$REPO/fortran_modes/src/gr_polar_center.f90" -o libgr_polar.so
    gfortran -O2 -fPIC -shared "$REPO/fortran_modes/src/gr_axial_master.f90" \
      "$REPO/fortran_modes/src/gr_tortoise_map.f90" -o libgr_axial.so
    gfortran -O2 -fPIC -shared "$REPO/fortran_modes/src/gr_junctions.f90" -o libgr_junctions.so
    export G10_NATIVE_KERNEL="$PWD/libgr_exterior.so"
    export G07_NATIVE_KERNEL="$PWD/libgr_polar.so" G08_NATIVE_KERNEL="$PWD/libgr_axial.so"
    export G09_NATIVE_KERNEL="$PWD/libgr_junctions.so"
    cd "$REPO"
    export PYTHONPATH=python_frontend:artifacts/full_gr/G10
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
    python3 artifacts/full_gr/G10/symbolic_audit.py
    python3 -m pytest -q python_frontend/tests/full_gr/test_outgoing.py
    python3 artifacts/full_gr/G10/finite_audit.py

Preserve committed JSON before replay. Source/compiler versions,
commands, hashes, raw pairs, negative fixtures and error estimates
are recorded in the G10 node package. No release certification.
