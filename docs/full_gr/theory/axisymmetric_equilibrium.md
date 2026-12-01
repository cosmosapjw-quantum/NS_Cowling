# G22: imported nonlinear stationary axisymmetric backgrounds (partial qualification)

## Physical contract and equations (R1–R6)

Cold circular perfect-fluid equilibrium, reflection symmetry, asymptotic
Killing time and signature (-,+,+,+). Use c=G=M_unit=1 in the source
packet, L=1.4766250385 km (nominal solar geometric length), time ct in km
in the public evaluator. The fixed central-rest-density BU family has
p=K rho0^2, epsilon=rho0+p, K=100 in mass units, rho0c=.00128,
epsilon_c=.00144384, H=ln(1+2K rho0). RNS1.1d uses K=1 scaled units:
multiply M,r by 10, J by 100, Q by 1000, divide energy and pressure by
100, Omega and omega by 10 before the public km conversion. This is not
the KR energy-density polytrope. Fixed central density, not fixed rest
mass. Source IDs and exact controls in the frozen matrix and receipts.
Do not silently transfer the G20 fixed-density sequence to another EOS.

In quasi-isotropic gauge,
  ds^2=-N^2 dt^2+A^2(drbar^2+rbar^2 dtheta^2)
       +B^2 rbar^2 sin(theta)^2(dphi-omega dt)^2,
N=exp(nu), A=exp(alpha), B=exp(beta), nu=(gamma+rho_metric)/2,
beta=(gamma-rho_metric)/2. s=rbar/(rbar+re), mu=cos(theta).
Here re is the equatorial isotropic coordinate radius, not Re.
The source arrays span north hemisphere including axis/equator.
Circular flow u^a=u^t(t^a+Omega phi^a) has
v=(Omega-omega)rbar sin(theta) exp(-rho_metric),
u^t=1/[N sqrt(1-v^2)]. Let j=u^t u_phi. The cold barotropic
stationary Euler equation is dH+dnu+d ln sqrt(1-v^2)+j dOmega=0.
Uniform rotation admits H+nu+ln sqrt(1-v^2)=C; KEH j-law
j=Arot^2(Omega_c-Omega), Arot=Ahat*re, gives
H+nu+ln sqrt(1-v^2)-Arot^2(Omega-Omega_c)^2/2=C.
Arot is not the spatial metric A. Raw interior nodes are checked
against EOS, circular speed, first integral, j-law, central density.
For the differential case Omega_c must be read from the actual
central Omega_local array, NOT the RNSID global Omega field. No
arbitrary prescribed Omega array or baroclinic/magnetized equilibrium
admission. No extrapolation beyond source grid; no rapid-rotation
free-surface radiation mode claim.

Einstein equations in 3+1 with shift beta^phi=-omega:
Hamiltonian R3+K^2-Kij Kij=16pi E,
momentum D_j(K^ij-gamma^ij K)=8pi S^i,
stationary Kij evolution and Killing symmetries form elliptic/constraint
system for the four potentials. In the QI metric the lapse/log metric
combination satisfies (Gourgoulhon 1003.5015v2 Eq 3.17)
Delta_2(nu+alpha)=8pi A^2 S^phi_phi
 +3 B^2 rbar^2 sin^2(theta)/(4N^2) grad(omega)^2-grad(nu)^2.
Delta_2=partial_rr+(1/r)partial_r+(1/r^2)partial_thetatheta.
The remaining coupled KEH elliptic equations and first-order alpha
constraint are solved by the actual external codes, not reimplemented
as a new native solver. Regular center, elementary flatness alpha=beta
on axis, reflection symmetry and free surface H=0; metric exterior
approaches flatness. No claim of a new native independent elliptic solve.
The boundary parameter smax=.9999 versus .995 changes both finite
compactification endpoint and spacing, so this comparison does not
isolate only outer-boundary error.

For volume integrals let Gamma_L=(1-v^2)^(-1/2), varpi=B rbar sin(theta),
j_phi=(epsilon+p)Gamma_L^2 v varpi; dV=4pi A^2 B rbar^2 drbar dmu
on north quadrant. Mb=integral rho0 Gamma_L dV; J=integral j_phi dV;
Komar M=integral [N((epsilon+p)Gamma_L^2(1+v^2)+2p)+2omega j_phi]dV.
Derivation from E=(epsilon+p)Gamma_L^2-p and trace S, and
M=integral [N(E+S)-2 beta^i S_i]dV. Surface Komar integrals use
K_rphi=-varpi^2 omega_r/(2N), so J=1/2 integral B rbar^2 K_rphi dmu,
M=integral B rbar^2(N_r+omega K_rphi)dmu. For a=e^(2alpha),b=e^(2beta)
the asymptotically Cartesian ADM flux on finite coordinate spheres is
rbar^2/4 integral [-partial_r(a+b)-(b-a)/rbar]dmu; extrapolate to
infinity rather than equating finite spheres with ADM mass.
The Schwarzschild limit gives M(1+M/(2rbar))^3 at finite radius.
Use surface-fitted quadrature (32 and 64 nodes per dimension).
The positive oblate quadrupole Q=-M2_GH differs from raw RNS
coefficient Qraw: Q=Qraw+(4/3)(1/4+b0)M^3, b0=B0/M^2, B0 the
leading monopole coefficient of exp(gamma)-1 at rbar^-2.
Pappas and Apostolatos arXiv:1201.6067v1 Eq 11. Estimate B0 and
raw rho quadrupole with multiple actual source-grid shell windows;
retain fit spread and source/fitted values separately.
Schwarzschild b0=-1/4 gives zero correction. This is a finite
asymptotic extraction, not a certified multipole error bound.

## Execution and verification (R7–R10, C1–C10)

External RNS v1.1d and Hydro_RNSID pinned source commits, actual
compiled executables, observer-only changes, full raw outputs,
and 16 canonical packets; 2 preserved pilots + 16 matrix jobs.
RNSID and RNS share KEH lineage (the near-identical BU8 results
do not constitute independent full-GR algorithms). RNSID uses
an explicit uniform flag or its KEH Ahat=1 option. Both source
versions and executables retained locally, not vendored or distributed.
Hydro_RNSID GPLv2+; no redistribution clearance assumed for legacy RNS.
Exact source hashes, commands, grid and binary identities in receipts.
Resource profile R reduced to one worker, 2 GiB address-space cap
for matrix runner and analyses, after default memory preflight
did not justify 24 GiB allocation. Two pilots were executed before
matrix freeze. No additional 2D equilibrium jobs in derivative audit.
No separate native 2D Fortran implementation: external C solver is
the chosen initial path under R4/C3.

BU0/BU4/BU8 same central state as published Stergioulas et al.,
MNRAS 352 (2004) 1089 Table 1 (also MNRAS 368 (2006) 1609).
Highest resolution relative M, Re, re and Omega differences from
rounded tables <=6.26e-4; J is not supplied by that table.
BU8 direct cross-implementation M,J,Mb,Re,re,Omega, polar coordinate
radius and meridional circumference agree <=3.26e-10. This is a
cross-implementation consistency check only. Independent Komar
quadrature and exterior flux diagnostics included for all 16 packets.
Polar coordinate radius and meridian circumference radius are distinct;
no use of an ill-defined polar circumferential radius.
Independent algorithm full-GR reference for all three cases is missing.

TOV overlap with r_areal=B*rbar: M rel 8.20323e-7, Re rel
2.42293e-5, metric max abs 6.63650e-4. Same EOS/central state.
Two G20 Hartle O2 predictions compared at exact source spins:
109.887 and 220.287 Hz (eta .007275 and .029236).
M rel .000136536 and .000305380; Re rel .0000278554 and
.000270934; J rel .00637760 and .0250830; corrected Q rel
.0365250 and .0316615. Scalar matrix targets met. Delta-M relative
errors .0605286 and .0348362. Total M difference exceeds heuristic
even remainder estimate for both; do not use a scalar fit target
as a proof of truncation error. Q shell spreads preserved.
No universal slow-rotation remainder bound.

Independent local curvature check computes full Einstein tensor from
metric finite differences in (ct/re,rbar/re,theta,phi), subtracting
perfect-fluid stress. Four fixed off-axis interior/vacuum points,
two FD steps (.004,.002). Cubic ALL-node interpolation gives
large interior residual, e.g. BU8 fine 1.178311. This is a
measured failure of the differentiable interpolant, not direct
native elliptic iteration residual. Splitting source radial
nodes into 0,2,... and 1,3,... (same physical sample points)
makes residual much smaller, consistent with grid-scale odd/even
contamination amplified by second differences. Do not assert the
underlying mechanism is uniquely proven. Raw arrays unchanged.
The explicit parity_even adapter exposes its own interpolation
identity, first/second potential derivatives, matter finite-difference
gradients, reconstructed surface, and same-grid source hashes.
Odd-grid estimator diagnostic only, not exposed as extrapolating API.
On BU8, max norm for parity-even at 101/201/401 original
radial nodes is .05566785/.01333811/.00383426, parity-odd
.06522024/.01264936/.00363456. Fine BU0 .00007508,
BU4 .00373954, Bdiff .00337990. All fine parity estimates below .02
at sampled points; no global derivative certification. Original
all-grid errors and two-step sensitivities retained. G23 must
not blindly differentiate the raw all-node spline or extrapolate.

GRV2 continuum formula in Gourgoulhon Eq 4.34:
I=integral [8pi A^2(p+(E+p)v^2)
+3 B^2 r^2 sin^2(theta)/(4N^2) grad(omega)^2-grad(nu)^2] r dr dtheta=0.
With nu=(gamma+rho_metric)/2 both radial and angular derivatives
have coefficient 1/4 in the square. The legacy RNS v1.1d GRV2
Gauss-Chebyshev and commented alternative diagnostic use 1/4
for radial but 1 for angular term. Source lines 1963–1974.
Independent re-integration retaining that convention gives BU8
.01930737 (source reports .01786012); subtracting precisely
extra 3/4 angular contribution gives .0000449722. No external
solver equations changed, no source claim of improved equilibrium.
GRV3 independent source-form integration .0000629448.
At outer smax=.995 GRV3 ~.001814, source ~.001869, tail effects
remain. Fine global grid change <=.000218 across 4 families and
surface shape difference decreases below .000209 (relative re).
Source first-integral and differential j-law residuals in raw Bdiff
fine ~1.185e-11 and 4.800e-11. Global native Einstein residual not
exported; finite interpolated E and virial checks are distinct.

Adapter load requires packet digest, schema/unit/gauge/radius definition,
supported law, exact grid/fields/finite values and raw checks.
Source arrays immutable read-only byte-backed storage. Public
coordinate derivatives are at fixed isotropic r and theta, even
when invoked via surface_fitted; no implicit claim of derivatives
at fixed z=rbar/r_surface. Potentials order explicitly labeled;
omega potential derivative is in native mass frequency units.
Matter gradients have finite steps, reject center/axis/surface-crossing
stencil. Input trust: locally generated verified manifests; not
authentication of hostile arbitrary external files. The all mode is
raw diagnostic; for perturbative consumption choose explicit
parity_even and retain finite-domain qualification. No independent
reviewer dispatched (unavailable); no rotation mode solved in G22.

AC01 PARTIAL_SCOPED (truncation uncertainty not certified), AC02
PARTIAL_SCOPED (full independent algorithm sequence J missing),
AC03 PASS_SCOPED (corrected continuum virial and explicit parity
derivative path at fixed samples, raw adverse evidence preserved),
AC04 PASS_SCOPED (only selected KEH j-law). No promotion of G19/G21.
G23 remains blocked; next independent G25. Release NOT_CERTIFIED.

Reproduction: use the local archived scratch (including pinned source,
build, runs and normalized packets) and matrix source receipts.
Run normalize_packets.py against restored scratch, then finite_audit.py,
derivative_virial_audit.py and qualification.py with PYTHONPATH=python_frontend,
single BLAS thread and G20_NATIVE_KERNEL from the verified G20 backup.
Run_matrix.py is the bounded 16-job matrix driver; use new empty runs
directory and exact rebuilt executables, not overwrite original raw data.
The two pilots are separately preserved. G22_PACKET_ROOT points to
the packet directory for focused tests and full regression. New
solver runs have fresh hashes; do not expect byte identity across
platforms or NPZ compression metadata.
