# G20: uniform Hartle background, fixed central density, through second order

## Conventions, assumptions, and source audit (R1–R4)

Use (-,+,+,+), mode phase exp(i m phi-i omega t), t normalized at
infinity. Omega is the angular velocity relative to this coordinate
time, in rad/s, not the proper angular velocity of a local observer.
Geometric lengths in km: M=G M_phys/c^2, J=G J_phys/c^3,
Omega_geom=Omega/c, I_geom=G I_phys/c^2. The positive oblate convention
Q used here has potential coefficient +Q P2/r^3; the signed oblate mass
multipole is -Q. Q_phys=c^2 Q/G with lengths converted to metres.
The background is a cold barotropic stationary axisymmetric perfect
fluid rotating rigidly. G03 metric exponents Phi,Lambda correspond to
Hartle's nu/2, lambda/2; M(r), p and e refer to the exact nonrotating
TOV star. Fixed central density (p0*(0)=0), not fixed baryon number.
Fixed baryon number would require the additional l=0 homogeneous
central variation and baryon integral constraint; it is rejected.

Primary equations checked: Hartle (1967), ApJ 150,1005,
DOI 10.1086/149400, ADS PDF pp.1015,1020–1021,1024, eqs.46–49,
97–100,120,125–126. Hartle & Thorne (1968), ApJ 153,807, eqs.22–26
(extracted text; PDF rendered-page cache miss), corrects the factor in
the quadrupole formula of Part I. Also checked Posada (2017), MNRAS
468,2128, eqs.22–41; Reina (2016), MNRAS 455,4512, and Reina & Vera
surface-matching correction. Source metadata/excerpts are not byte-
locked papers; no external PDF republished. The finite surface-energy
density correction to delta M is 4 pi R^3 (R-2M) e(R) p0*(R)/M.
G20 rejects finite surface density, jumps, incomplete surfaces, and
unsupported derivative endpoints instead of omitting this term.
The actual numerical fixtures are smooth KR n=1 energy polytropes.
A 2D RNS/KEH adapter is the G22 reference route; its baryonic density
polytrope and axis-ratio must not be equated with KR energy density
without conversion. Lockitch, Andersson & Friedman gr-qc/0008019v1
abstract identifies low-frequency coupling and closure dependence,
not a rotating equilibrium oracle. No G21 mode calculation.

## Equations and shooting (R5–R6)

Internal x=r/R, C=M/R, u=m(r)/R, e=epsilon R^2, p=P R^2,
g=dPhi/dx, F=1-2u/x, j^2=F exp(-2Phi).
alpha=Omega R/c, eta=alpha^2/C. Coefficients computed once for alpha=1;
physical odd terms scale by alpha, even terms by alpha^2.
Use w=bar_omega/Omega. Subtracting background TOV Phi' and Lambda'
gives j'/j=-4 pi x (e+p)/F. The t-phi equation reduces to
(x^4 j w')'+4 x^3 j' w=0, hence
w'=d, d'=-(4/x+j'/j)d-4(j'/j)w/x.
Regular w_c=1 before normalization, w=1+a x^2+O(x^4),
a=8 pi(e_c+p_c)/5. With surface shooting S=w(1)+w'(1)/3,
normalize w,d by S. Define i=I_geom/R^3=w'(1)/6 after normalization.
Exterior w=1-2i/x^3 and w'=6i/x^4; physical omega_fd=2GJ_phys/(c^2 r^3).
Integrating the divergence equation, using j(1)=1, gives independently
evaluated inertia quadrature i=(8 pi/3) integral x^4(e+p) exp(-Phi)
w/sqrt(F) dx. This is an integral identity check, not a separate
finite-compactness equilibrium solver.

For even corrections write m0,m2 in units R and h0,h2,k2,p0*,p2*
dimensionless. Let H=e+p, D=d(e)/dh, q=(j^2)', and
S2=x^4 j^2 d^2/6-x^3 q w^2/3.
The l=0 tt and rr Einstein equations and first integral yield
m0'=4 pi x^2 D p0* + x^4 j^2 d^2/12 - x^3 q w^2/3,
p0*'=-m0(1+8 pi x^2 p)/(x-2u)^2
      -4 pi H x^2 p0*/(x-2u) + x^4 j^2 d^2/[12(x-2u)]
      +(x^2 exp(-2Phi) w^2)'/3.
D is taken from the EOS enthalpy derivative; at surface H/chi can be
0/0 and must not be evaluated as a quotient.
The integrated Euler equation gives h0=C0-p0*+x^2 exp(-2Phi)w^2/3,
p2*=-h2-x^2 exp(-2Phi)w^2/3. The l=2 angular difference equation
m2=(x-2u)(-h2+S2), r-theta equation, and rr equation give v2=h2+k2,
v2'=-2g h2+(1/x+g)S2,
h2'=(-2g+x B(8 pi H-4u/x^3))h2-4B v2/x
    +(xg-B)x^3 j^2 d^2/6-(xg+B)x^2 q w^2/3,
B=1/[2(x-2u)g].
These are the dimensionless translations of Hartle's eqs.97,100,125,126.
The computational derivatives are with respect to x, not physical r.

Regularity: g1=4 pi(e_c/3+p_c), g=g1 x+O(x^3);
p0*=(exp(-2Phi_c)/3)x^2+O(x^4) before normalization,
m0=[4 pi D_c exp(-2Phi_c)/3+8 pi H_c exp(-2Phi_c)/3] x^5/5+O(x^7).
For h2=A x^2, v2=B_c x^4, substituting the actual equations (125–126)
gives B_c=-g1 A/2+(2 pi/3)H_c j_c^2 w_c^2. Indeed q=-8 pi H_c j_c^2 x
and v2'=(-2g1 A+8 pi H_c j_c^2 w_c^2/3)x^3. This directly derived
coefficient is used rather than copying the apparently inconsistent
printed eq.130 of Part I. The homogeneous branch has A=1, B_c=-g1/2;
particular branch A=0. Both h2/v2 components are regular, no r^-3 branch.
After dividing the sourced solution by S^2, match the homogeneous
amplitude and external quadrupole constant with a two-column linear solve.

Exterior m0=dM-i^2/x^3, h0=-m0/(x-2C), where dM=m0(1)+i^2.
Fix C0 by continuity of h0 at the surface, not by setting h0(0)=0:
the latter would generally violate infinity time normalization.
For z=x/C-1, exterior h2=i^2(1/(C x^3)+1/x^4)
+K_phys(z^2-1)Q2''(z), v2=-i^2/x^4-2K_phys Q2'(z).
Q2(z)=sum_{n>=1} 2n z^(-2n-1)/[(2n+1)(2n+3)].
Use the stable series with column scaled by z_R^3. The stored K is
K_phys/z_R^3; Q_oblate/R^3=alpha^2[i^2/C+(8/5)K_phys C^3].
The vacuum equation v2'=-2g h2 verifies the sign convention for
associated Legendre functions; Wolfram returned exact zero for its
homogeneous identity. No growing exterior quadrupole/tidal field.

Eulerian pressure variation is alpha^2 H(p0*+p2* P2); the corresponding
enthalpy shift is alpha^2(p0*+p2*P2). Isobar displacement follows
xi_l/R=p_l*/g (coefficient of alpha^2). The perturbed surface is
r_s(theta)=R[1+alpha^2(xi0+xi2 P2)].
Rpolar/R=1+alpha^2(xi0+xi2), Req_coord/R=1+alpha^2(xi0-xi2/2).
These are coordinate radii in the specified gauge, not proper lengths.
Circumference-equivalent equatorial radius adds -alpha^2 k2/2;
meridional circumference radius adds alpha^2(k2+xi2)/4 to monopole.
No global displaced-surface coordinate mapping is resummed; evaluate
returns Eulerian Taylor data on the reference domain, with explicit
surface side, not a physical density extrapolation through the layer.
The metric in (ct_km,r_km,theta,phi) uses the truncated square of the
dragging shift. First derivative is a recorded centered FD approximation,
not an analytic derivative; surface/center singular derivative requests
are rejected. Frame-dragging derivative is directly from the IVP.

## Independent finite validation (R7–R8, C6–C8)

For the Newtonian n=1 polytrope, H_N=2 K rho and kR=pi. The independent
Poisson/Euler construction gives (nabla^2+k^2)delta H0=2 Omega^2,
delta H0=2 Omega^2/k^2 (1-j0(kr)), at fixed central density.
For l=2, delta H2=A j2(kr). The first integral is
delta Phi2=-delta H2-Omega^2 r^2/3, vacuum condition
delta Phi2'+3 delta Phi2/R=0 gives A=-5 Omega^2 R^2/3.
Since j2(pi)=3/pi^2, independent dimensionless coefficients are
I/(MR^2)=2/3-4/pi^2,
(delta M/M)/eta=2/3-2/pi^2,
Q_oblate/(Omega_geom^2 R^5)=5/pi^2-1/3,
(xi0/R)/eta=2/pi^2, (xi2/R)/eta=-5/pi^2,
polar/equatorial coordinate radius coefficients -3/pi^2, 4.5/pi^2.
Here the xi in the reference formula denotes physical displacement,
including spin; code fields instead store alpha^2 coefficients.
The Wolfram integral check returned the first two expressions and
the symbolic Bessel value; local numerical weak-field calculation
also checks the l=2 coefficients. Three compactness values
0.0029813,0.000997915,0.000299812 converge to all seven coefficients.
At smallest C relative discrepancies range 2.515e-4 to 9.986e-4.
These are GR-to-Newtonian finite-C differences, not numerical errors
of the Newtonian oracle. Independent nonlinear 2D GR not yet run.

Actual KR3 (K=100 km^2, n=1, total energy density/c^2=3e15 g/cm^3):
R=8.861494818033416 km, M=1.8699866703141352 km, C=.21102384064014285.
I=52.079537855980185 km^3, interior quadrature equals exterior read
at stored precision. I/(MR^2)=.3546619807458775. Center w=.4180301323
and w'(0)=0. Largest recorded surface matching residual 1.11e-16,
native/Python point RHS relative agreement 2.66e-16.
Three rotation radial refinement settings and separate TOV refinement:
largest coefficient variation relative to fine 2.111e-12;
separate TOV change largest coefficient variation 1.78e-15.
Finite precision and shared implementation prevent treating these
differences as rigorous continuum error bounds.

The fixed three spins eta=.04,.01,.0025 (494.686,247.343,123.671 Hz)
are solved by scaling the same coefficient IVP, and each signed spin
is evaluated. Omega=0 recovers original metric and matter, J odd and
structural corrections even. To test the actual rotation order rather
than merely scaling the coefficients, evaluate the unexpanded Einstein
tensor of the truncated metric independently via first and second
five-point numerical metric derivatives and exact algebraic normalization
of circular flow in dimensionless coordinates (ct/R,x,theta,phi).
Use E^a_b=R^2(G^a_b-8 pi T^a_b) in those coordinates, numerical
coordinate Frobenius norm, no invariant curvature-norm claim.
Odd residual [E(+alpha)-E(-alpha)]/2 and even residual
[E(+alpha)+E(-alpha)]/2-E(0) are tested at x=.45,.72,1.5, two
FD spacings .002,.001. Observed halving exponents: odd
2.986596–3.013049, even 3.996078–4.012240. Max step-change fraction
<.004 of the respective residual. Static FD bias subtracted,
raw signed residual matrices retained. This is independent local
Einstein-equation validation, not full-domain residual bounds or
a nonlinear equilibrium error measurement.

The spin screen eta<=.04, largest surface/mass correction <=.05,
and eta times largest even correction <= requested heuristic tolerance
(default .002) is an explicit engineering guard, not a measured
higher-order coefficient or rigorous error bound. For order 1 the
guard uses eta directly. For order 2 the tolerance refers to estimated
relative even structural omission, NOT 0.2% relative accuracy of J
or frame dragging; the relative odd omission indicator is eta itself.
At eta=.04 even indicator .000407774, odd indicator .04.
Unmeasured O(Omega^3), O(Omega^4) coefficients and comparison with
2D equilibrium remain unknown. Out-of-range spin rejected before
overflow. No universal maximum physical rotation frequency inferred.
High spin, surface/interface, units and fixed baryon sequence rejected.
No new public compose-modes rotation dispatch, no installation claim;
G20 separate explicit native kernel, G19 release artifacts unchanged.

## Execution and handoff (R9–R10, C1–C10)

The source module is python_frontend/compose_modes/slow_rotation.py;
the independently compiled real point ABI is
fortran_modes/src/background/slow_rotation.f90. Solve once with
SlowRotationBackground.solve(tov,...) then coeff.at_spin(Omega).
The returned object includes tov_id, order, gauge, sequence, surface,
error_budget with separate discretization and truncation, and actual
identity. Finite-difference metric derivatives retain steps. G21 must
consume order-1 frame dragging using normalized coordinate frequency,
and use order-2 corrections only if its coupling derivation admits
them. G22 must compare M,J,Q and radii in consistent gauge/sequence;
equatorial circumferential radius preferred to coordinate radius
when matching different gauges. Actual 65-point profiles and exact
controls/source/binary IDs are in finite_audit.json; recomputation
from these controls is the handoff, not interpolation of a serialized
full BVP. The G19 partial qualification and redistribution restriction
are unchanged. G21 not executed.

The first test red was a missing module, not behavioral failure.
A later actual behavioral red exposed the order-1 ledger incorrectly
claiming even outputs; corrected and rerun, plus huge-spin overflow
guard and explicit derivative chart. The initial finite campaign is
retained separately. Final frozen-matrix campaign 20 cases, 35605
counted evaluations (10660 TOV RHS, 23314 rotation RHS/quadrature,
1050 tensor metric points, 12 point parity, 520 profile, 49 additional
metric/matter samples). This accounting is not every scalar operation
or every internal radius inversion. Initial campaign 26863 reported
under its narrower counter; both attempts retained. Single worker
2 GiB virtual address limit, one BLAS thread; default 8 GiB profile
failed half-MemAvailable preflight. No fresh native subagent/reviewer
available; same-context audit, independent analytic and tensor checks.
