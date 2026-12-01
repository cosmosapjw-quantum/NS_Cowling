# G08: axial spacetime master operator and stationary fluid currents

## R1–R4. Scope, conventions, and source evidence

Static spherical perfect fluid with infinity-normalized time, canonical
(-,+,+,+), time exp(-i omega t). r and geometrized enclosed mass in km;
epsilon and p in km^-2. Use x=r/R, w=omega R/c, m=M_geom/R, e=epsilon R^2,
p_hat=p R^2, A=exp(2Phi), B=exp(2Lambda), F=exp(Phi-Lambda).
Prime on dimensionless equations denotes d/dx. ell>=2; G06 owns ell=1.
Nonzero-frequency homogeneous gravitational waves and stationary sourced
currents have distinct APIs; no outgoing boundary or QNM root search.

Chandrasekhar–Ferrari (1991), paper I doi:10.1098/rspa.1991.0016
(the DOI fetch failed); paper III doi:10.1098/rspa.1991.0104, Eqs (1)–(7)
and their 1991 stellar scattering conventions; Benhar–Berti–Ferrari,
arXiv:gr-qc/9901037v1, Sec 2, independently gives the axial wave potential
with the source density convention absorbing 4pi. Kokkotas (1994),
MNRAS 268,1015–1018, doi:10.1093/mnras/268.4.1015, abstract checked:
rapidly damped modes supplement the long-lived subset. Andersson,
Kojima & Kokkotas, arXiv:gr-qc/9512048v1, establishes both families on
uniform-density models from R/M=100 to near Buchdahl limit. The later
ordinary realistic EOS examples of Benhar et al. also disprove a
trapped-only interpretation. The exact exterior peak is ell dependent.
This node does not calculate their published complex roots.
LAF, arXiv:gr-qc/0008019v1, Eq (3.22) and (3.29), PDF rendered page 8
checked: stationary currents and the buoyancy constraint. Other PDF
screenshots failed; extracted primary text plus direct independent
symbolic/tensor checks, no PDF byte identity claimed.

## R5–R6. Operator, reconstruction, dimensions, center

With J=ell(ell+1), the TOV identities give
 g-L = B[2m/x^2+4pi x(p_hat-e)],
 where g=Phi', L=Lambda'. dr_*/dr=1/F; the dimensionless tortoise coordinate
s=r_*/R is anchored at the center. Define Z=F h1/r, with h0,h1 the
odd RW metric components h_{0A},h_{rA} in km (x0=ct in km);
use Y=P_l(cos theta) and S_phi=(1-cos^2 theta)P_l'(cos theta) at m=0.
This representative probes all ell-dependent radial equations, not all m
numerically. Euler angular-momentum conservation gives dt(delta u_A)=0
for a perfect nonrotating fluid: at w != 0, delta u_A=0. The contravariant
perturbation is generally not zero (index raising includes delta g).
In particular delta T_ab=p h_ab for the homogeneous axial sector.

Set P=dZ/ds, Vhat=R^2 V. The master system and potential are
 Z'=P/F, P'=(Vhat-w^2)Z/F,
 Vhat=A[J/x^2-6m/x^3+4pi(e-p_hat)].
The dimensional V in SI m^-2 is e^(2Phi)[J/r^2-6G M(r)/(c^2 r^3)
+4pi G(epsilon_SI-p_SI)/c^4], with M in kg, epsilon_SI in J/m^3,
p_SI in Pa. In km units V must be multiplied by 1e-6 for m^-2.
The wave frequency enters as omega^2/c^2. Vacuum is exactly
 (1-2M/r)[J/r^2-6M/r^3] in geometric units.

Eliminate the metric constraint or reconstruct in the canonical phase:
 h1/R=x Z/F, h0/R=i(F Z+x P)/w,
 (h1/R)'=-i w (h0/R)/F^2-(g-L)(h1/R),
 (h0/R)'=2(h0/R)/x+i[A(J-2)/x^2-w^2](h1/R)/w.
The first-order metric system is a genuinely different propagation
representation: no input Vhat. Differentiate the reconstruction and use
B=(1-2m/x)^(-1), A=F^2 B and the TOV identity above; both rows
cancel symbolically in symbolic_audit.py. The full tensor equation is
verified numerically by G04 independently reconstructed metric jets,
not claimed as an all-symbolic Einstein-component derivation.

Frobenius k=ell+1 (the singular branch is -ell). Write Z=x^k y,
Qreg=Vhat/F^2-J/x^2 = B[(2J-6)m/x^3+4pi(e-p_hat)].
Then
 y''=-(2k/x+g-L)y'+[Qreg-w^2/F^2-k(g-L)/x] y.
At the center E=e_c, pc=p_hat_c, F0=exp(Phi_c):
 (g-L)/x -> 4pi(pc-E/3),
 Qreg -> 4pi[(2J-6)E/3+E-pc].
 y=1+a x^2+O(x^4), a=[Qreg_c-w^2/F0^2-k*4pi(pc-E/3)]/[2(2k+1)].
The basis has one free normalization. Integrate in x using the
regularized state without division by Z; log derivative P/Z is only
a chart, and Z=0 is returned as CHART_POLE, not a physical pole.

At a sheet-free static density discontinuity, r,m,p,Phi,Lambda and
Phi' are continuous. V may jump finitely but contains no delta source,
so Z and P are continuous. h0,h1 and h0' are continuous by the above
reconstruction and the TOV identity. The odd tA extrinsic-curvature
combination exp(-Lambda)(h0' - partial_{ct} h1) is continuous.
h1' need not be continuous because Lambda' jumps. The angular
extrinsic perturbation also follows from the common h1 and background
normal. The master state is passed through exact one-sided G03 geometry
segments, never interpolated across a jump. G09 owns general fluid
interfaces, conversion kinetics and surface layers. Numerical probes
test smooth bulk on both sides (not the tensor distribution at a jump).

For real nonzero omega, Im(conj(Z)P) is conserved from the wave equation;
the returned flux is dimensionless Wronskian current, not calibrated
gravitational luminosity. A complex frequency does not have this
conserved current. Exterior r_* difference equals
r-R+2M log[(r-2M)/(R-2M)] in geometric lengths.

## R7–R8. Compactness diagnostics, not root claims

Let C=M/R in geometric units. Exterior RW peak in units M is
[3(J+3)+sqrt(9(J+3)^2-96J)]/(2J); Wolfram and SymPy independently
differentiate V. For ell=2 this is about 3.280776 (the exact expression
controls the calculation). Thus R<3M is not even the exact finite-ell
peak criterion. A well diagnostic requires an exterior peak outside
the surface and a smaller inner or outer-surface value; a sampled
cavity is neither sufficient for nor a count of trapped roots.
Ordinary analytic G03 EOS C=0.110197... has no exterior peak beyond R;
nonzero-frequency propagation remains valid. Constant-density C=.42
and .32 diagnostic geometries are acausal, excluded from astrophysical
validity. At C=.42 all tested ell=2,3,4 exhibit potential cavities;
C=.32 ell=2 has R>3M but an exterior peak beyond R. No w, wII or trapped
root classification is assigned. The finite-frequency ordinary operator
is not restricted by compactness. Barrier diagnostic is a sampled
smooth-geometry diagnostic, not a general phase-jump extremum finder.

## R9–R10. Stationary axial source and handoff

For the stationary axisymmetric toroidal profile use angular velocity
Omega(x)=x^(ell-1) sum a_i x^(2i), km^-1. Let the metric component be
h_tphi=-r^2 varpi S_phi and delta u^phi=e^(-Phi) Omega P_l'.
The angular source has no radial motion or scalar density/pressure
perturbation. The stationary axial constraint, from LAF (3.22) with
h0=-r^2 varpi and U=r^2 Omega in the corresponding normalization, becomes
 varpi''+[4/x-(g+L)]varpi'
 -[(J-2)B/x^2+4(g+L)/x]varpi=-4(g+L)Omega/x.
Here g+L=4pi x B(e+p_hat). The code solves a homogeneous plus a
particular IVP using varpi=x^(ell-1)v, with v regular, and matches to
the static decaying vacuum profile
 varpi=C_l x^(-ell-2) 2F1(ell-1,ell+2;2ell+2;2C/x).
C_l is a chart-dependent exterior coefficient in km^-1, not a
Geroch-Hansen moment. The hypergeometric equation is verified
symbolically. The exterior derivative sets a Robin condition.
The nonzero toroidal current produces a nonzero higher multipole even
though the total J charge is zero for ell>=2 by angular orthogonality:
 integral_-1^1 (1-y^2)P_l'(y)dy=2 integral_-1^1 y P_l(y)dy=0.
The dipole charge belongs to G06. Axisymmetric equilibrium/frozen
closure both admit these currents; preserve closure identity, no global
nullspace rank or r-mode designation. No omega division, no radiative
root promotion. The current solver is scoped to smooth material, not
geometry-only EOS or sharp interfaces.

## C1–C10. Implementation and reproducibility

New axial.py, gr_axial_master.f90 and gr_tortoise_map.f90; Python/SciPy
drives propagation, stationary IVPs, interpolation and reconstruction.
Native point ABI actually runs complex finite-frequency RHS and tortoise
rate; stationary source solver is Python, not native. Existing Cowling,
G04–G07 runtime unchanged. G10/G11/G15 receive finite-frequency surface
master data and tortoise map; G12 receives stationary source metadata.
Independent metric propagation, tensor residual including vacuum and
density jump, actual nonzero flux across interfaces, unit conversion,
four deliberate equation mutations, center order/mesh/interpolation,
and analytic uniform-density 40/80-digit RK4 propagation in log x are
recorded. The high-precision mesh error is measured against binary64
G03 native wave response with same leading center series; not a
precision certificate for arbitrary EOS. Interpolation refinement is
not strictly monotonic at the finest meshes. The audit initially
normalized the input arrays in place when comparing lines; fixed to
copy and added exact raw surface/profile/join equality; reran campaign.
Symbolic verification first lacked B relation and then simplification
of 0*I; both logs retained. C9 fresh native reviewer unavailable;
same-context review plus independent symbolic and tensor checks.
No changes to locked plan or prior evidence. Resource profile S uses
serial 2 GiB allocation because default 8 GiB fails preflight.

Reproduce from repo root in fresh scratch:
    REPO=$PWD
    mkdir -p /tmp/ns_g08_replay
    cd /tmp/ns_g08_replay
    gfortran -O2 -Wall -Wextra -Werror -fcheck=all -fPIC -shared \
      "$REPO/fortran_modes/src/gr_axial_master.f90" \
      "$REPO/fortran_modes/src/gr_tortoise_map.f90" -o libgr_axial.so
    gfortran -O2 -Wall -Wextra -Werror -fcheck=all -fPIC -shared \
      "$REPO/fortran_modes/src/gr_operator_contract.f90" -o libgr_operator.so
    export G08_NATIVE_KERNEL="$PWD/libgr_axial.so" G04_NATIVE_KERNEL="$PWD/libgr_operator.so"
    cd "$REPO"
    export PYTHONPATH=python_frontend:artifacts/full_gr/G08
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    export PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
    python3 artifacts/full_gr/G08/symbolic_audit.py
    python3 -m pytest -q python_frontend/tests/full_gr/test_axial_operator.py
    python3 artifacts/full_gr/G08/finite_audit.py
Audit writes its own local JSON; preserve committed result before replay.
