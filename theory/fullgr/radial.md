# G05 — radial general-relativistic normal modes

## Scope and equations

G04 is the source of the reduced Einstein–matter equations. Here the static,
nonrotating, isotropic, perfect-fluid background is a G03 vacuum-completed
TOV solution. Use signature (-,+,+,+), areal radius r, asymptotic coordinate
time t in seconds, and time dependence exp(-i omega t). Radial adiabatic
perturbations carry no tensor gravitational-wave flux. This is not a
nonradial QNM problem, dissipative model, or Cowling approximation.

Write H=epsilon+p, B=Gamma_1 p=H chi_1, g=Phi', L=Lambda'. In geometrized
length units (km in the implementation), use w=omega/c_km, where
c_km=c/1000 km/s. The displacement xi has units of length and D=Delta p
has the same units as p. The two first-order equations obtained in G04 are

    xi' = -D/B - (2/r-g) xi,
    D' = -(L+2g)D + H [g^2+4g/r-8 pi p exp(2Lambda)
                                  +w^2 exp(2Lambda-2Phi)] xi.

Define zeta=r^2 exp(-Phi) xi. Differentiating gives
zeta'=-r^2 exp(-Phi) D/B. Multiply by
Psl=B exp(Lambda+3Phi)/r^2, so Psl zeta'=-exp(Lambda+2Phi) D.
Differentiate this last equation, substitute D', and cancel its
(L+2g)D term. Hence (Psl zeta')'+(Qsl+w^2 Wsl_geo) zeta=0, with

    Psl = B exp(Lambda+3Phi)/r^2,
    Qsl = H exp(Lambda+3Phi)/r^2 (g^2+4g/r-8 pi p exp(2Lambda)),
    Wsl_geo = H exp(3Lambda+Phi)/r^2.

For r in meters, p and epsilon in Pa=J/m^3, omega in rad/s, the same
equation uses SI Psl, Qsl with 8 pi G p/c^4 instead of 8 pi p, and
Wsl=H exp(3Lambda+Phi)/(c^2 r^2). The units of each term in the
equation are Pa/m. Psl and Wsl are positive in the smooth interior;
Qsl is not forced to have a positive sign. The original first-order
displacement system gives the same flux and spectral variable.

At the center the regular branch has xi=A r+O(r^3),
zeta=O(r^3), D=-3B_c A+O(r^2); the other branch has nonintegrable
weight or divergent displacement. At a vanishing-density analytic
polytrope surface, delta=R-r, H~delta^n, B~delta^(n+1).
The regular branch has finite zeta and Psl zeta'=O(delta^(n+1)).
The singular flux branch generally has zeta~delta^(-n) and divergent
derivative energy. At the free surface D=0, not zeta=0. The integration
by parts form for two regular admissible real functions u,v is
[u Psl v' - v Psl u']_0^R=0. For complex functions conjugate u.
Consequently the separated regular physical domain has the real
self-adjoint eigenproblem with weight Wsl and Rayleigh quotient

    omega^2 = integral(Psl |zeta'|^2-Qsl |zeta|^2) dr
              / integral(Wsl |zeta|^2) dr.

The discrete ordered spectrum and n-node rule here assume positive
bulk coefficients, regular physical endpoint branches, finite star,
smooth single phase and the declared adiabatic closure. Neither a
finite search nor n_max<=20 proves completeness of an arbitrary
stellar spectrum. A specified interface would require its own
self-adjoint boundary-form cancellation and conversion law; no
interface branch is admitted here (G09). Fixed metric is not imposed.

## Numerical representations

x=r/R, lambda=omega^2 R^2/c_km^2, normalize zeta by R^3 and the
coefficient common scale by H_c. With F=p(x) dz/dx,
theta=atan2(z,F) gives dtheta/dx=cos(theta)^2/p+(q+lambda W)sin(theta)^2.
Integrate inward and outward in enthalpy, match at 0.45 h_c;
the ordered target difference is n*pi. Center starts with
z=x_c^3 and F=3 chi_c exp(3Phi_c). Outer regular flux is initialized
with F/z=(q+lambda W)(1-x_s)/(n+1), the leading integrated
surface series. Endpoint cut and integration tolerance variations
are measured rather than assumed exact. A separately coded
displacement/pressure system computes zero events and normalized
matching determinant; its native point kernel does not call the
Pruefer kernel. Conforming P1 elements for y=z/x^3 (4-point Gauss
quadrature, natural outer boundary, consistent mass matrix) provide
an independent symmetric generalized eigenproblem on [0,1].
The finite mesh eigenvalues and sign count are compared to shooting;
uncertainties are empirical indicators, not validated interval bounds.
At an interval containing a requested branch, bracket lambda with
signs of the phase mismatch; reject if the required root is absent.

The returned omega2 is signed in s^-2; a stable mode reports
sqrt(omega2)/(2*pi) in kHz, an unstable mode sqrt(-omega2) in s^-1,
and an uncertainty-overlapping root reports NEUTRAL_UNRESOLVED
with neither derived frequency nor growth rate. The background
identity and explicit closure are included in each mode. Frozen
composition changes chi_1 and must not inherit the equilibrium
turning-point rule; missing chi_frozen rejects rather than silently
substituting chi_eq.

## Source and evidence

* Chandrasekhar, ApJ 140 (1964) 417, DOI 10.1086/147938:
  radial variational stability, regular physical boundary domain.
* Kokkotas & Ruoff, A&A 366 (2001) 565, arXiv:gr-qc/0011093v1,
  Eq. (1), (9), (13)–(17), Appendix Table A.18:
  https://arxiv.org/pdf/gr-qc/0011093. Three selected n=1,
  K=100 km^2 rows transcribed to
  artifacts/full_gr/G05/kr_a18_fixture.json. Density is total energy
  density divided by c^2; it is not baryon rest density. The EOS
  enthalpy follows directly by integration:
  h=(n+1)ln(1+K epsilon^(1/n)), chi=(1+1/n)K epsilon^(1/n).
  Fixed arbitrary mu_surface=939 MeV only normalizes baryon density;
  the equilibrium and radial eigenfrequencies are independent of that
  normalization. Causality chi<=1 enforced; no acausal extrapolation.
  The starred unstable entry is e-folding time in ms, not kHz.
  Selected source values have three printed decimals; numerical
  differences exceed rounding alone but satisfy the independently
  declared comparison tolerances in the fixture. No full A.18–20
  scan is asserted.
* Tonetto & Lugones, arXiv:2003.01259,
  https://arxiv.org/pdf/2003.01259, phase conversion and interface
  boundary prescriptions. Do not infer a sharp-interface stability
  result from this single-phase test.

Evidence is in radial_audit.json and the command/exit logs. The
convergence study varies center fraction, surface fraction, shooting
rtol independently and FE mesh 48/96/192. The 40/80-digit oracle
diagonalizes the same binary64 assembled matrix, not an 80-digit
continuous background or BVP. Near zero, equilibrium and mode
turning points are determined independently on two numerical levels;
the measured root sign at the mass maximum is unresolved. The
weak-field oracle uses rho/rho_c=sin(pi x)/(pi x), enclosed mass
fraction=(sin(pi x)-pi x cos(pi x))/pi, R_N=sqrt(pi K/2),
and lambda/C with C=GM/(c^2R). The limiting coefficients are
p_N=s(x)^2/x^2, q_N=4s(x)m_fraction/x^5, W_N=s(x)/x^2.
The same FE basis evaluates those analytical Newtonian coefficients;
this is an independent physical limit, not an independent FEM code.

Implementation scope: smooth analytic G02 completion and causal
KR energy-polytrope fixture. No sharp interface, self-bound surface,
incomplete tabular EOS, nonradial sector, or global full-GR release
certification. N13 Cowling implementation is untouched. Forward the
signed result, source fixture, and empirical error budget to G12/G14.
G06 remains an independent next node.

## Reproduction

From the repository root (Linux, gfortran, numpy/scipy/mpmath/pytest):

    mkdir -p /tmp/ns_g05_replay
    gfortran -O2 -Wall -Wextra -Werror -fcheck=all -fPIC -shared \
      fortran_modes/src/gr_radial_sl.f90 -o /tmp/ns_g05_replay/libgr_radial.so
    export G05_NATIVE_KERNEL=/tmp/ns_g05_replay/libgr_radial.so
    export PYTHONPATH=python_frontend PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python3 -m pytest -q python_frontend/tests/full_gr/test_radial.py
    python3 artifacts/full_gr/G05/radial_audit.py

The full audit rewrites its local JSON evidence. The native binary hash
is machine/build-specific. Preserve prior committed evidence separately
when rerunning. Resource use is scoped to the recorded serial 2 GiB
allocation with the original S campaign count/evaluation limits.
