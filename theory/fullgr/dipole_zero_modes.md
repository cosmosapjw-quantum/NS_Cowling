# G06: exceptional dipole and stationary currents

## R1–R3. Scope and source contracts

Static, spherical, vacuum-completed smooth perfect-fluid backgrounds from G03,
cold adiabatic response from G02. Signature (-,+,+,+); x0=ct in km; w=omega/c_km;
time exp(-i w x0), omega in rad/s. All p,e,H in geometric km^-2 (multiply
SI Pa or J/m^3 by 10^6 G/c^4). r in km, displacement u,v in km, stationary
coordinate velocities dimensionless, axial angular velocity in km^-1, J in km^2.
Here H=e+p, chi=Gamma1 p/H, A=e^(2Phi), B=e^(2Lambda), g=Phi', L=Lambda'.
Use m=0 and Y=cos(theta) without unit normalization: spherical symmetry
makes the equations independent of m in this single-l problem.

Primary CT70: Campolattaro & Thorne, ApJ 159, 847 (1970),
doi:10.1086/150362, Sec II and Sec III(a–g), Eqs 9–15,20–21.
Their (+---) metric is not our convention. Use the same gauge/chart idea,
but derive our coefficients directly, not by transcribing noisy OCR.
CT distinguishes differential rotation from polar oscillation and fixes
the residual origin displacement by the unperturbed exterior. Their
4th-order chart retains auxiliary metric/gauge data; our 3-state chart
eliminates a metric constraint and uses a finite-frequency pressure equation.
Lindblom & Splinter, ApJ 345,411 (1989), doi:10.1086/167962, also reduce
the order to three. Takata, PASJ 60,245 (2008), doi:10.1093/pasj/60.2.245,
has a 2nd-order gauge-reduced formulation; only abstract checked.
Lockitch, Andersson & Friedman (LAF), PRD 63,024019 (2001),
arXiv:gr-qc/0008019v1, Eqs 3.20–3.24,3.29–3.30,4.64–4.70:
stationary-current constraints, not ordinary finite-frequency displacement
modes. Full text excerpts checked; rendered-page requests failed.
No source table or published frequency accuracy claimed in G06.

## R4–R6. Direct dipole equations and residual gauge

For l=1, D_A D_B Y=-gamma_AB Y; the even STF harmonic and the
symmetrized odd vector derivative vanish identically. This follows for
all m from the three Cartesian coordinate functions restricted to S^2.
The l>=2 RW condition obtained from the angular STF equation cannot
be imported. There is no spin-2 l=1 Bondi news. An isolated finite-frequency
polar solution can have finite central/surface matter displacement with
no external oscillating metric in the COM chart. Stationary odd parity
can carry a nonzero angular-momentum charge. Neither is a radiative w-mode.
Zero news is for this linear isolated problem, not nonlinear mixing.

In canonical CT-style gauge set h_00=-A a Y, h_01=s b Y,
h_11=B c Y, all angular metric components zero, s=-iw.
xi^r=uY, xi^A=(v/r) D^A Y. a,c are dimensionless, b in km.
Define D=Delta p, dp=delta p, de=delta e (Y factored out).
Independent tensor expansion (derive_polar.py) gives the mixed rt,
rA, rr, tt equations and angular Euler/comoving compression:

    b = -r c - 8 pi B H r^2 u
    a' = (1/r-g)a + (1/r+g)c - s^2 b/A
    dp = [(1-B-gr)a - gr c + r s^2 b/A]/(8 pi B r^2)
    dp + H(a/2+s^2 r v/A) = 0
    D = dp + p' u
    de = D/chi - e' u
    c' = 8 pi B r de + [2 L-(B+1)/r]c
    u' = -D/(H chi) -(2/r+L)u +2v/r-c/2

Recover v algebraically at w>0. This is not a chart for w=0:
the separate stationary velocity formulation below never divides by
frequency. The independent tA residual requires
b'=B c+(L-g)b-16 pi B H r v; symbolic_audit.py differentiates b
and verifies that equality, radial Euler, angular Einstein,
angular Euler and compression exactly on shell for arbitrary chi,e'.
The TOV identities are g=(B-1)/(2r)+4pi B p r,
L=4pi B e r-(B-1)/(2r), p'=-H g,
g'=8pi B p-g^2+g L-(g-L)/r. This calculation is in geometric km,
and the physical omega is restored by c_km, not a frequency in Hz.

Residual gauge in this chart: eta^r=F Y, eta^A=(F/r)D^A Y,
eta^0=s r F Y/A. Requiring (Lie_eta g)_rA=0 yields
F'/F=-(B-1)/r. For h=-Lie_eta g, xi=eta modulo the trivial displacement
along the background four-velocity,

    a_g=-2(g+s^2 r/A)F, c_g=-2(L-(B-1)/r)F, u_g=v_g=F.

The pointwise quotient (a-a_g u/F, c-c_g u/F) annihilates precisely
the translation direction in this 3-state chart, not the polar sector.
It is not an orthogonal projection or a replacement for the global
boundary condition. In Schwarzschild exterior F proportional to
(1-2M/r)^(-1); a nonzero translation changes the origin/asymptotic frame.
For an isolated pulsation set its exterior metric perturbation to zero;
the physical branch has no oscillating mass dipole or radiative charge.

## R7–R10. Endpoints, finite spectral calculation, and zero frequency

Near the center u=u0+O(r^2), v=u0+O(r^2) from smooth Cartesian vector
regularity, a=a1 r+O(r^3), c=c3 r^3+O(r^5).
With g=g1 r+O(r^3), H=Hc+O(r^2), the coefficients are
dp1=-Hc(a1/2-w^2 u0/A_c),
de1=(dp1-Hc g1 u0)/chi_c+Hc g1 u0/chi_eq,c,
c3=8pi de1/5. Both u0 and a1 are free before COM fixing.
The ell>=2 prescription that forces the central displacement to zero
would exclude the observed physical modes.

For n=1-like smooth vanishing density, H=O(R-r), chi=O(R-r).
COM-fixed outer regular series: u finite, c=-8pi B R H u+O((R-r)^2),
b=O((R-r)^2), a=4pi B H (1+Rg)(R-r)u+O((R-r)^3).
Then dp=-p'u+O((R-r)^2), Delta p tends to zero and a,a' tend to zero.
The implemented starts are leading series at finite enthalpy/radius cuts.
Center one physical basis plus residual translation; surface one physical
basis. Integrate both in h using dr/dh=-1/g, match at h=0.45 h_c
in the 2D quotient, find a sign-changing determinant in a requested
positive frequency bracket. Match full state by adjusting the exact
translation amplitude and transport F with the gauge equation.
Report signed real positive w only, no assertion about unstable dipole
roots or completeness; G12 owns low-frequency conditioning and root accounting.
No generalized EOS surface/interface support, no polar l>=2, no rotation.

Stationary axial perturbation: h_0phi=-r^2 sin^2(theta) varpi(r),
delta u^phi=e^(-Phi) Omega(r). For j=exp(-Phi-Lambda),
the momentum equation is

    (r^4 j varpi')'=16 pi r^4 H exp(Lambda-Phi)(varpi-Omega).

Regular derivative at center, vacuum exterior varpi=2J/r^3;
varpi'(R)+3 varpi(R)/R=0. Integrating gives the independent integral
J=(8pi/3) integral_0^R r^4 H exp(Lambda-Phi)(Omega-varpi) dr.
The native kernel solves the point RHS, Python integrates homogeneous and
particular solutions. Arbitrary finite smooth even polynomial rotation
profiles are sampled as stationary currents, not r-mode eigenfrequencies.

Stationary polar currents: delta e=delta p=0, use velocity amplitudes
U,V, not xi/omega. From LAF (3.20),(3.21),(3.23) or directly from our
rt and tA stationary equations,
h_tr=-8pi B H r^2 U Y and
V=[r U'+(2+r(H'/H+g+L))U]/2. Choose U proportional to
(1-x^2)^2 times an even polynomial, x=r/R. This is regular, surface
radial current vanishes, and continuity follows from n'/n=H'/H+g.
For stationary adiabatic currents the independent material constraint is
U A_r=0, A_r=(e'-p'/chi)/H. Equilibrated closure implies A_r=0;
frozen composition can have A_r nonzero. The actual stationary polar
basis is tested against G04 tensor and baryon divergence. The sampled
rank and finite polynomial-basis rank are not the rank of a continuum
operator; physical_degeneracy remains UNRESOLVED_NULLSPACE. Do not turn
a sampled zero rank into a frequency list. The same model with frozen
closure rejects the tested polar currents, not all conceivable null
vectors of a general stratified star. Axial currents remain admissible.
The Omega->0 rotation/inertial-mode connection is a subsequent G20–G21
obligation, not part of this stationary calculation.

## C1–C10. Implementation, numerical evidence and limitations

New compose_modes/dipole.py and zero_frequency.py with explicit native
Fortran gr_dipole/gr_zero_frequency point ABI; G04 native tensor evaluator
is independently called on reconstructed metric and matter jets.
finite_audit.py writes actual profiles, gauge/closure matrices,
refinement, direct residual and source identities. Three sign-changing
positive-frequency brackets in a smooth G02 analytic model are tested.
The first root has independent center, surface, tolerance, gauge and match
refinements. Do not interpret these three roots as a proof of ordering
or exhaustive coverage. Finite-basis rank precision ladder re-diagonalizes
the same assembled matrix at 40/80 digits; it is not an 80-digit BVP.
The stringent exploratory joint cutoff/tolerance runs reached per-problem
200000 evaluation cap; their failure was not hidden by the subsequent
successful bounded campaign. The numerical error floor is not isolated
to a specific background/interpolation/conditioning source by that failure.
We use a 2 GiB serial allocation rather than default 8 GiB in view of
available memory; no DAG or science threshold change.
Native fresh-context agent review unavailable. Same-context review and
independent algebra/tensor operators used. Generalized physical spectral
accuracy, full null-space dimension and independent published dipole
frequency reproduction remain unqualified. Original immutable plan and
G00–G05 tracked evidence remain untouched.

Reproduction from root, fresh scratch and one BLAS worker:

    mkdir -p /tmp/ns_g06_replay
    cd /tmp/ns_g06_replay
    gfortran -O2 -Wall -Wextra -Werror -fcheck=all -fPIC -shared \
      "$REPO/fortran_modes/src/gr_dipole.f90" \
      "$REPO/fortran_modes/src/gr_zero_frequency.f90" -o libgr_dipole.so
    gfortran -O2 -Wall -Wextra -Werror -fcheck=all -fPIC -shared \
      "$REPO/fortran_modes/src/gr_operator_contract.f90" -o libgr_operator.so
    export G06_NATIVE_KERNEL="$PWD/libgr_dipole.so" G04_NATIVE_KERNEL="$PWD/libgr_operator.so"
    cd "$REPO"
    export PYTHONPATH=python_frontend PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python3 artifacts/full_gr/G06/derive_polar.py
    python3 artifacts/full_gr/G06/symbolic_audit.py
    python3 -m pytest -q python_frontend/tests/full_gr/test_dipole.py
    python3 artifacts/full_gr/G06/finite_audit.py

Audit writes its local JSON; preserve committed results before rerunning.
