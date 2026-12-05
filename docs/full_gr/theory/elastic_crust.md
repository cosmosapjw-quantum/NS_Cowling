# G25: relaxed isotropic elastic shells, actual axial full GR and polar Cowling
Disposition: PARTIAL_SCOPED. G19/G21/G22 partial states and all prior locked
scientific gates remain unchanged. This is not a general elastic QNM release.

## R1-R4: model and sources
Static spherical metric ds^2=-exp(2Phi)c^2 dt^2+exp(2Lambda)dr^2+r^2 dOmega^2,
signature (-,+,+,+), time infinity-normalized, exp(-i omega t).
The material coordinates label the comoving relaxed body, with an
unstrained isotropic background, zero shear stress. Elastic perturbations
use the Lagrangian spatial pullback, not simply an Eulerian coordinate
displacement gradient. The prescribed shear modulus is mu=s(epsilon+p)
in a closed interval [r_b,r_t], zero outside; s is dimensionless. Require
positive enthalpy density throughout the solid and nonnegative modulus,
causal local longitudinal response and explicit free tangential slip.
A vanishing-density/modulus endpoint with s>0 is not supported; a fluid
ocean can terminate the solid before the surface. A finite-density CSS
surface is separately tested without a material surface sheet. No bulk
phase jump, entrainment, anisotropy, plasticity, magnetic field, or
prestrain. This s law is a synthetic constitutive model, not DH microphysics.
The pointwise causality law is checked by samples; no global EOS certificate.

Primary basis: Samuelsson & Andersson, arXiv:0903.2437v1, equations
49-52 and 71-72, 81-84 (axial, single confined current chi=1); Table 1
background models, Table 2 (a) fluid and (b) DH-spliced, Table 3 A2(b)
and Table 4. Source phase exp(+i omega t) must be converted to our
exp(-i omega t). Karlovini & Samuelsson elasticity papers, particularly
Paper IV, supply the pullback strain/axial-current setting. The source
survey also found the Krueger-Sotani full-GR polar elastic formulation;
a consistent executable translation of its metric, stress and traction
variables to the existing G07 chart was not established. Do not substitute
the polar Cowling result for full-GR polar dynamics. Literature on
1811.09419 is discovery/context, not an executed numerical reference.

## R5-R6: constitutive operator and rank change
Let gamma_ab be the spatial rest metric, Delta gamma_ab its Lagrangian
variation including metric perturbation and Lie derivative by xi.
At zero prestress, s_ab=TF(Delta gamma_ab)/2 and
Delta pi_ab=-2 mu s_ab in the chosen stress convention.
Delta p=-chi H div xi for a fixed spatial metric, with H=epsilon+p;
the corresponding Eulerian pressure includes the advected background.
In a local orthonormal frame the acoustic tensor for unit direction n is
   A_ij = (mu/H) delta_ij + (chi+mu/(3H)) n_i n_j .
Its two transverse eigenvalues are mu/H and longitudinal eigenvalue
chi+4mu/(3H), all in units c^2. Positive, subluminal speeds required.
Actual arbitrary-direction three-dimensional acoustic tensor eigenvalues
in qualification.json are .01,.01,.3133333333 for H=2, mu=.02, chi=.3.
The native stress law and Python tensor evaluate the same convention.

The sheet-free comoving contact requires common normal displacement,
continuity of the normal traction and zero tangential traction on a
fluid side; tangential displacement may jump. In the relaxed case
the background p Delta n terms cancel at a pressure-continuous contact
(or p=0 at vacuum). The local linear jump is
   [Delta p] n_i + [Delta pi_ij] n^j .
This is not the perturbed Israel condition for a stressed thin shell.
Metric matching is independent of these matter conditions. In the
axial sector normal displacement is identically zero; the sole matter
BC is zero tangential traction on each free-slip interface.

Computational units: x=r/R, w=omega R/c, F=exp(Phi-Lambda), A=exp(2Phi),
H=(epsilon+p)R^2, mu=mu_geom R^2, L=(ell-1)(ell+2).
For the SA single-current equations use a=x W_t, b=i w W_r/x,
d=varphi/x, T=-L(a+i w x psi)/(16 pi) in the corresponding
dimensionless amplitudes. In our time convention the equations are
 F a_x = -x^2(b+16 pi A mu d),
 F b_x = w^2 a/x^2-A(L a+16 pi T)/x^4,
 F d_x = T/(mu x^4)-a/x^2,
 F T_x = -x^4 H(b+w^2 d)+L A mu x^2 d.
No 1/w^2 is used in the positive-modulus chart. T is the axial
traction variable up to a nonzero convention-dependent normalization;
T=0 is the free boundary condition. a,b are continuous to the RW
fluid variables at a sheet-free interface. With mu=0, finite w,
T=0 and d=-b/w^2 are enslaved rather than independent equations.
The exact two-dimensional RW chart is a=x Z, b=-(F Z+x P)/x^2,
P=dZ/d(r_*/R). Substitute into a,b equations and the G03 TOV
relations to obtain the G08 potential
 Vhat=A[J-6m/r+4 pi x^2(e-p)]/x^2, J=ell(ell+1),
e,p in R^2 units. There is no remaining ghost traction row.
This is a reduction at finite nonzero frequency, not a uniform
singular limit of the entire shear spectrum near w=0.

For mu>0 discretize a/s,d in a Chebyshev solid block; b and T
are recovered through the first and third equations, and the
second/fourth equations supply the two remaining radial rows.
Use four BC rows: inner and outer metric line compatibility,
T=0 at both endpoints. Core regular RW and ocean backward RW
reuse G08, outgoing Schwarzschild uses G10. Row/column scaling
is nonholomorphic: local complex root candidates only, no
argument-principle counts, completeness or multiplicity certificate.
Retain actual equation residuals at a staggered off-grid grid,
line mismatches, scaled traction residuals, SVD and native
point comparison. Python collocation is not a native BVP;
Fortran implements constitutive stress and axial point equations.
Strong material profile shape checks distinguish shear and w candidates;
the positive a,b,d,T diagnostics are not physical global QNM energies.
The named typed ElasticModeCharacter and full canonical energy
decomposition are not implemented; current result fields for physical
energies are null. Local traction_jump implements only the scoped law.

In the fixed-metric torsional limit (a=b=0 in material equation)
 -(mu x^4 F d_x)_x + L A mu x^2/F d = w^2 H x^4/F d .
Natural free traction at each endpoint gives a self-adjoint FE pencil.
For thin shell, radial fundamental w^2 -> L A mu/(H x^2).
For ell=1, L=0, constant d has exact zero frequency, the rigid
rotation of the conservative fixture, not a radiating dipole QNM.
For fixed shell with mu=sH, conservative frequencies scale sqrt(s).
Compare this independent Rayleigh-Ritz discretization to the axial
full-GR results without using Cowling for any damping inference.

## R7-R8: computed results and numerical failure
Frozen matrix elastic_matrix.json: smooth analytic G03/G11 star
(hc=.15, R=21.5373932286261 km, C=.11019703858848495), shell
[.8,.98] and s=1e-4; independent finite-surface CSS star
(200 MeV/fm^3, n_s=.2 fm^-3, chi=.5, hc=.15,
R=12.042204413457492 km, C=.18244211482280046), shell [.85,1].
No material calibration to SA frequencies. 16 axial solves include
different collocation sizes, background meshes, core/ocean step
controls and G10 exterior methods. They are candidates, not 16
distinct modes. Max off-grid relative residual 5.7164e-5,
metric line discrepancy 1.5340e-10, normalized traction 6.5202e-7,
native point agreement 4.509e-16. All meet frozen local thresholds.
Zero-shear response line agreement <2.607e-13 with actual G08;
zero-shear local w root k=0.23448674978225187-0.23448915654857685 i
reproduces the prior counted G11 root to 1.221e-10 in k. This is
local recovery, not a new winding count. Increasing s from 1e-4
to 4e-4 shifts that w branch more than the sampled smaller-s case;
no theorem of uniform convergence of all complex roots.
Selected full-GR axial frequencies (Hz), conservative FE mesh128:
 analytic [.8,.98], s=1e-4: 44.41923877 vs 44.07069213 (t0);
 330.50946795 vs 330.26360943 (t1).
 analytic same shell s=4e-4: 88.83827946 vs 88.14138426 (t0).
 analytic thinner [.9,.98], s=1e-4: 41.64017218 vs 41.55327546;
 717.47392902 vs 717.42788516.
 CSS [.85,1], s=4e-4: 137.60059852 vs 133.31880910;
 1086.55713481 vs 1083.34920673.
The d-profile overlaps exceed .99999 in these samples (unweighted
chart diagnostic, not canonical norm). The maximum t0 correction
here is 3.21% on the synthetic CSS shell, not a prediction for a
realistic neutron-star crust. Thin-shell relative discrepancy
2.4013e-6; rigid conservative zero returned explicitly.
Smooth t0 finest Re change relative to coarse ~1.6153e-10; Im
changes sign between radial/exterior settings and is not admitted.
Empirical sum of indicators (including coarse-fine difference)
1.2541e-7 rad/s; 5u sign interval straddles zero. DAMPING_UNRESOLVED,
Imomega=null in the reported mode character, no amplitude time.
The w-branch at s=1e-4 gives k=0.23449048907792752-0.23449483137982982 i,
f=4714.14575322 Hz, empirical damping time 33.76051659 microseconds
on two different grid/exterior settings. No rigorous damping bound,
nor arbitrary precision full elastic BVP. Other t-mode damping
remains unqualified. SA itself distinguishes accurate real t-mode
frequencies from unresolved tiny imaginary parts.

Polar calculation: fixed metric, radial orthonormal displacement
U Y and angular V D_A Y. Put E=exp(-Lambda), N=exp(Phi), J=ell(ell+1),
D=E(U'+2U/x)-JV/x. The Eulerian enthalpy perturbation is
q=-chi D+Phi_x E U. The local TF strain components are
s_rr=E U'-D/3, s_rA=(E(V'-V/x)+U/x) D_A Y/2,
s_AB trace-free angular part V D_<A D_B>Y/x, with integrated norm
1.5 s_rr^2+2J s_rA_scalar^2+J(J-2)(V/x)^2/2.
The variational energy uses NH/chi |q|^2 and 2N mu s_ij s^ij;
kinetic inner product H/N (U^2+J V^2), proper volume.
Use continuous radial U, piecewise tangential V allowing interface
slip, regular origin, natural traction from weak form. Full-quadrature
fluid compression in the initial pilot lifted the barotropic
stationary displacement nullspace, creating low positive spurious
eigenvalues. Project the fluid compression to one cell average,
leaving the solid shear/compression integral unchanged. For zero
shear the independent scalar acoustic equation follows from
xi_i=N^2 grad_i(q)/w^2 and NH proportional to n:
 -(N^3 H x^2 E q')' + J N^3 H exp(Lambda) q
 = w^2 NH exp(Lambda) x^2 q/chi.
Regular q(0)=0, vanishing-density endpoint natural flux. This
excludes the stationary kernel from nonzero acoustic spectrum.
At meshes 64,128,256 projected zero-shear nullities are 64,128,256;
first two positive w at 256 are .50283949,1.11354706 vs independent
scalar .50281504,1.11319072. At 256, shear shares of the lower/
upper branch near w=.503 change from .98434/.02202 at s=.00032
to .01096/.99666 at s=.00036, with same-grid overlap maxima
.987 and crossed branch assignment. All three grids show character
exchange, but crossing location/minimum gap is not converged;
finite-grid avoided-crossing candidate only, no full-GR polar
mode label or strong traction convergence claim. Lowest shear-like
branch also moves with refinement. Preserve these failures of
classification rather than promote every positive eigenvalue.
Physical full-GR polar metric-induced strain, matching and
radiative spectrum remain unresolved.

## R2/C7: reference source recovery, not exact SA (b) reproduction
Actual archived RNS EOS A/B 102-row tables recovered from the
verified G22 backup (upstream cgca/rns commit
87ea68246ee990256f94aa91a0506f54d78dd8d0). Byte hashes in matrix;
files stay local. A-table (a) probes use explicit piecewise log-linear
e(p) and analytic h=integral dp/(e+p), first slope extended to p=0.
The exact historical table interpolation/low-pressure completion
is not byte-locked; n derived with arbitrary mu_surface=939 MeV,
not a recovered composition. A1(a) TOV M=1.04969515 Msun,
R=9.88828511 km; A2(a) M=1.65361346 Msun, R=8.36746758 km.
A1(a) approximate RW comparison on 513/1025 presampled background
points: 9783.870194/9783.868084 Hz and 21.56634577/21.56634649 us,
vs SA Table 2 9781.128 Hz and 21.574378 us. Relative differences
~2.8014e-4 and 3.7227e-4. Numerical wedge residual <1e-8.
Do not identify historical input equality or attribute discrepancies
solely to discretization. A2(a) direct complex search exhausted
budget; only TOV completed. Exact DH-spliced A1(b)/A2(b) composition,
lattice mu and crust transitions required by Table 4 were not
recovered. Do not fit synthetic mu to the tabulated frequencies.
Table 3 A2(b) fluid/solid difference is not independently reproduced.
AC03 PARTIAL_SCOPED; exact material reference BLOCKED_REFERENCE.

## Resource and handoff (R9-R10/C1-C10)
Primary fixed matrix recorded 31 complete cases and 151656 counted
evaluations before A1(a) direct G08 search hit RESOURCE_LIMIT;
terminal counter was not persisted (budget-accounting defect).
Preserve matrix_primary_partial.json and matrix.log/exit, do not
claim primary S budget pass. Separately declared completion matrix
65000 evaluations, 30 cases; first attempt stopped on a shape mismatch
in profile overlap (missing transpose), retained partial output and log.
Corrected attempt performed the three-grid polar scan and A1(a) two
background grids, then A2(a) first RW probe hit the cap (65001 counter
including rejected call; no second grid). No further BVP calls. This
separate allowance is an implementation decision, not a relaxation
of locked thresholds or a cumulative S-budget pass. Pilot computations,
tests and analyses are separate. Qualification is postprocessing only.
Actual focused 8/8 and full regression 434/434 passed, including
prior G02/G03 and G22 fixtures. Missing-module red is not proof of
behavioral TDD. No independent native subagent/reviewer available;
same-context review with independent mathematical/numerical checks.
Release remains NOT_CERTIFIED. Pass AC02 local/weak thin-shell and
AC04 axial sheet-free matching only; AC01/03 partial. G26 is the
next independent node; G27/G29 remain blocked by G25 partial.
Use only the explicit relaxed single-shell domain and local candidate
status for future work. G26 must not silently set SA superfluid
entrainment chi=1 as a multi-current model; G27 magnetic stress needs
new constitutive and boundary laws. No G26/G27/G29 computation here.
Reproduce actual primary matrix and continuation scripts with
PYTHONPATH=python_frontend:artifacts/full_gr/G25, single BLAS thread,
G25_SCRATCH pointing to local tables and compiled libgr_elastic.so.
The primary and continuation exit nonzero by recorded resource
limits; qualify.py checks existing checkpoints,
not a rerun or a complete campaign pass. Native build:
gfortran -O2 -Wall -Wextra -Werror -fcheck=all -fPIC -shared
-J SCRATCH fortran_modes/src/matter/elasticity.f90
fortran_modes/src/perturbations/elastic_blocks.f90
-o SCRATCH/libgr_elastic.so
