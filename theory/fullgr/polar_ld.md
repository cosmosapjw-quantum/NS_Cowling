# G07: coupled polar Einstein–fluid operator (LD85)

## Scope, notation, source identity (R1–R4)
Static spherical, isolated smooth perfect-fluid backgrounds from G03, with a
declared cold adiabatic response chi_1=Gamma1 p/(e+p). The canonical signature
is (-,+,+,+), time exp(-i omega t), omega in rad/s. Put x=r/R, w=omega R/c,
m=M_geom/R, e=epsilon_geom R^2, p=p_geom R^2, H=e+p, Hc=H(0),
A=e^(2Phi), B=e^(2Lambda), g=dPhi/dx, L=dLambda/dx.
Here R and geometrized densities are in km and km^-2 before normalization.
For SI epsilon,p, use G/c^4 times energy density/pressure and convert length
consistently. The harmonic Y is unnormalized P_l(cos theta) for m=0 tensor
probes; spherical equations independent of m. All state coefficients below
are dimensionless; y=(H1,K,W,X/Hc). In displayed equations X is unscaled.

Primary: Detweiler & Lindblom, ApJ 292,12–15 (1985), ADS bibcode 1985ApJ...292...12D,
https://adsabs.harvard.edu/pdf/1985ApJ...292...12D, Eqs (1)–(11),(12)–(28).
Cross-check readable expressions: Vasquez Flores et al., arXiv:1901.07157v2,
Appendix A; Kumar et al., MNRAS 530,501 (2024), Appendix A (its printed H1'
sign is inconsistent with DL85 and the independent residual; do not import
that sign). Primary extracted text checked, screenshot attempts failed;
no primary PDF byte hash claimed. Kruger, Ho & Andersson arXiv:1402.5656
Appendix B explains low-frequency issues and an alternative V chart;
Allen et al. arXiv:gr-qc/9704023 describes an independent time-domain
formulation for G15. No low-frequency chart or time evolution imported.

G07 implements a finite nonzero-complex-frequency interior operator and
surface master-data handoff. G09 handles interfaces, G10 outgoing exterior,
G11 spectral roots and G12 conditioning/near-zero frequencies. No QNM,
f/p/g/w identity, completeness, or release certification.

## Coupled equations and reconstruction (R5–R6)
The metric perturbations in physical km coordinates x0=ct, r, theta, phi,
with Y and exp(-i omega t) factored out, are
 h00=-A x^l H0, h01=+i w x^(l+1) H1,
 h11=-B x^l H0, hAB=-r^2 x^l K gamma_AB.
The displacement is xi^r=R x^(l-1) exp(-Lambda) W Y,
xi^A=-x^(l-2) V D^A Y, and Delta p_geom=-x^l exp(-Phi) X/R^2.
The sign of h01 follows the change from source exp(+i omega t) to the
canonical time dependence. The STF angular equation sets H2=H0
for this perfect-fluid chart and l>=2, not for exceptional l=1.

Let n=(l-1)(l+2)/2, J=l(l+1), Q=m+4pi x^3 p. The rr constraint after
eliminating K' and the angular Euler equation give

 D H0 = 8pi x^3 exp(-Phi) X
        - [J Q/2 - w^2 x^3/(AB)] H1
        + [nx - w^2 x^3/A - B Q(3m-x+4pi x^3 p)/x] K,
 D=3m+nx+4pi x^3 p;
 V=[exp(Phi) X/H - (g/x) exp(2Phi-Lambda) W - A H0/2]/w^2.

For x>0, n>=2, p,m>=0, D>0. Divide by x numerically, so the denominator
is D/x=n+3m/x+4pi x^2 p. The coefficient of H1 in the eliminated equation
can vanish at w^2=J Q AB/(2x^3); six actual interior probes test that zero
and both sides. This is not a physical pole. V still divides by w^2 H and
the surface/center are singular charts; "nonsingular" is scoped accordingly.

The four equations, prime=d/dx, are

 x H1' = -(l+1+2mB/x+4pi x^2 B(p-e)) H1
          +B(H0+K-16pi H V),
 x K' = H0+J H1/2-(l+1-xg)K-8pi H exp(Lambda)W,
 x W' = -(l+1)W+exp(Lambda)[x^2(exp(-Phi) X/(H chi_1)+H0/2+K)-J V],
 x X' = -lX+H exp(Phi){(1-xg)H0/2+
          (x^2 w^2/A+J/2)H1/2+(3xg-1)K/2-J(g/x)V
          -[4pi H exp(Lambda)+w^2 exp(Lambda)/A-G]W},
 G=exp(-Lambda)(g'-L g-2g/x).
Use TOV identity g'=8pi B p-g^2+g L-(g-L)/x. The metric constraints
supply H1', K'; baryon compression supplies W'; radial Euler with the
Einstein constraints supplies X'. To avoid circular verification,
tensor_probe.py reconstructs the full metric and displacement jets from
independent local RK4 and five-point differentiation, then calls G04's
covariant operator and matter map. It also checks radial Euler separately.
Exact symbolic checks cover leading center constraints, vacuum master
mapping, wave equation and Newtonian Poisson reduction; the complete
interior tensor elimination is checked numerically, not claimed as an
independent all-symbolic derivation.

## Center, endpoints and response line (R7–R9)
At x=0, g=g1 x+O(x^3); the regular leading constraints are H0=K,
V=-W/l, H1=(2l K+16pi Hc W)/(l(l+1)),
X=Hc exp(Phi_c)[(g1-w^2 exp(-2Phi_c)/l)W+K/2].
The two free amplitudes K,W span regular data. If x A(x)=A0+x^2 A2+...,
the recurrence is (2I-A0)B2=A2 B0. A0 evaluated analytically; A2 is
estimated by three-point extrapolation of the actual G03 smooth
coefficient data in x^2 (not exact symbolic A2). Both orders 0/2,
center radius and invertible basis mix tested. Sampled indicial exponents
0,0,-2l-1,-2l-1 for l=2,3,4.

For supported vanishing-density n=1-like surface H~d, chi_1~g_s d,
d=1-x. With regular W finite, X=O(d^2), and H0 reconstructed without
fluid denominators. Start three free outer amplitudes (H1,K,W), X(R)=0.
Let F_s denote the braces in x X' at x=1 using
V_s=-A_s(g_s exp(-Lambda_s)W+H0/2)/w^2. The leading integration gives
X=-H_cut d exp(Phi_s) F_s/2; order-1 initializer also subtracts
d times the finite surface derivative of H1,K,W using
exp(-Phi) X/(H chi_1) -> -F_s/(2g_s).
No evaluation of V/H or X/(H chi_1) at the exact surface.
Use two center and three outer solutions, integrate in enthalpy with
dx/dh=-1/g. Match at fixed h using column-normalized complex SVD
of 4x5 matrix, require rank four. Null line normalized at true surface.
X(R)=0 imposed by construction, not itself an independent accuracy test.
Measure surface line distances against refined cutoff and separate
center-space projectors at the same matching location. A small algebraic
SVD mismatch alone does not establish BVP accuracy.

At vacuum x>=1, use f=1-2m/x and metric-only H1,K system, no fluid division.
Standard Moncrief gauge-invariant master divided by R simplifies in this
chart to Z=x^(l+1)(f H1-K)/(n+3m/x). Return (Z, f dZ/dx).
The symbolic audit checks the original metric definition and
d^2Z/dx_*^2+(w^2-V_Z)Z=0 for l=2,3,4, with dx_*/dx=1/f;
determinant of the two-state map is -x^(2l+1) f/(n+3m/x).
Nine vacuum probes include the old H1 pole; no outgoing choice made.
G10 owns propagation and outgoing DtN.

## Cowling versus weak-field GR (R10)
Cowling sets delta g=0 in fluid equations, not in the full coupled
Einstein equations. For equilibrated barotrope, scaled W,V satisfy
 xW'=-(l+1)W+(w^2 x^2 exp(Lambda-2Phi)V+xg W)/chi_eq
        -J exp(Lambda)V,
 xV'=(2xg-l)V-exp(Lambda)W.
Map to G04 unscaled variables W_u=R^3 x^(l+1)W,
V_u=R^2 x^l V. Nine actual parity checks. This is not the c->infinity limit.
For C=M/R ->0, w^2=C sigma^2, H1,K=O(C), X=O(C^2),
W,V=O(1). Let k=K/C, h=H1/C, E=e/C, phi_N=x^l k/2.
The leading Einstein rows give phi_N'=x^(l-1)(J h/4-4pi E W),
x h'=-(l+1)h+2k-16pi E V.
Differentiate and use continuity: phi_N''+2phi_N'/x-J phi_N/x^2=4pi delta e/C.
Symbolic cancellation and two actual causal KR energy-polytrope weak
backgrounds confirm nonzero Poisson source and decreasing Poisson/Euler
residual with C. Setting metric to zero discards this source.
No weak-field frequency or general mode classification claim.

## Execution and limitations
Three prescribed complex frequencies (l=2,3,4; both closure types),
six old-denominator zeros, center/surface/step/tolerance/normalization
refinements, negative H0 sign, 20–5000 Hz V-row-norm probes. The V-row
norm grows roughly as 1/w^2; low-frequency numerical certification is
deferred. 40/80-digit checks solve the same assembled binary64
center/matching systems, not a high precision continuum ODE.
Fortran native complex point ABI (packed real/imag) and leading center
basis; Python/SciPy drives integration and matching. Independent
G04 native tensor evaluator uses different tensor equations.
C9 fresh native subagent unavailable; same-context review and independent
math/tensor checks only. No change to G00–G06 or locked DAG.
Resource profile S reduced to serial 2 GiB because available memory
does not satisfy default 8 GiB allocation preflight. Locked case and
operator-count bounds retained for final campaign.

Reproduction from repo root, fresh scratch, one BLAS/OpenMP thread:
    REPO=$PWD
    mkdir -p /tmp/ns_g07_replay
    cd /tmp/ns_g07_replay
    gfortran -O2 -Wall -Wextra -Werror -fcheck=all -fPIC -shared \
      "$REPO/fortran_modes/src/gr_polar_ld.f90" \
      "$REPO/fortran_modes/src/gr_polar_center.f90" -o libgr_polar.so
    gfortran -O2 -Wall -Wextra -Werror -fcheck=all -fPIC -shared \
      "$REPO/fortran_modes/src/gr_operator_contract.f90" -o libgr_operator.so
    export G07_NATIVE_KERNEL="$PWD/libgr_polar.so" G04_NATIVE_KERNEL="$PWD/libgr_operator.so"
    cd "$REPO"
    export PYTHONPATH=python_frontend:artifacts/full_gr/G07
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
    python3 artifacts/full_gr/G07/symbolic_audit.py
    python3 -m pytest -q python_frontend/tests/full_gr/test_polar_operator.py
    python3 artifacts/full_gr/G07/finite_audit.py
Preserve the committed result before replay (audit writes local JSON).
