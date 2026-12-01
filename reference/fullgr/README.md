# G14 finite independent reference oracles

## Model and conventions

These are validation fixtures, not a production replacement and not a claim
of the complete relativistic spectrum. The frozen campaign is
`benchmarks/fullgr/benchmark_matrix.json`, with source-byte identities in
`source_lock.json`. G14 does not change the immutable epoch plan or G05-G13
solvers. The project uses geometric lengths in km, physical frequency in
rad/s, and exp(-i omega t). In the energy-density polytrope
p=K e^(1+1/n), e=G rho/c^2 with rho=total mass-equivalent energy density,
not rest-mass density. K has units km^(2/n). Enthalpy follows from
dh=dp/(e+p): h=(n+1) log(1+K e^(1/n)). Source tables are rounded, with
historical G, c, solar mass conventions not completely specified. Use the
locked project constants, no inferred retuning. The nominal solar
mass length is GM_sun/c^2. Unstable radial entries with stars in KR are
e-folding times, not positive frequencies. Conjugate frequencies in the
opposite Fourier sign convention.

## Reference methods and independence boundary

* KR: independent radial-coordinate TOV in (m,h), using a separate EOS
  evaluator and a surface event. The SL weak form is assembled with
  zeta=x^3 P_j(2x-1), global Gauss quadrature, generalized symmetric
  eigensolution, degrees 8/16/24. Production G05 uses piecewise linear
  conforming finite elements. Shared continuum SL operator and SciPy
  linear algebra; different background implementation and discretization.
* Dipole: G06 COM-fixed gauge quotient with the same local continuum RHS
  and center/surface frames, but independent implicit 3-stage GL6
  propagator rather than adaptive DOP853. CT source PDF inaccessible;
  this is a local G06 model oracle, not a reproduced CT numerical table.
* Polar: separately transcribed LD matrix in radial coordinate, GL6
  propagation of center and surface frames, determinant matching to
  compactified exterior. Production uses native RHS/DOP853/complex
  contour, with all-V chart for stratified candidate. Shared equilibrium,
  endpoint frames (LD for ordinary polar; different G12 V frame for
  stratified), matching/surface master definitions, exterior potential
  and library linear algebra. No independent proof of every continuum
  equation or boundary condition. GL collocation coefficients are
  obtained by integrating Lagrange polynomials at three Legendre nodes.
* Axial: independent radial propagation of metric amplitudes h0,h1;
  production solves axial master ODE. Center map and equilibrium shared.
  Both exterior equations describe the same outgoing solution, but
  complex-contour integration versus compactified collocation differ.
* Interface: one-jump CSS equilibrium, fixed-frequency interior response
  with X=0 at the free surface. Reference propagates center columns in
  each phase, applies explicitly derived slow/rapid shear, and solves
  the surface null constraint directly. Production global block
  matching and native junction are separate. This verifies the selected
  matching response, NOT the interface g-mode eigenfrequency or rapid
  conversion zero-frequency spectrum. Those remain blocked validation.

The GL48 derivative is reused for the GL96/144 local chord corrections.
The GL144 correction residual is evaluated at its corrected candidate.
Finite interior mesh refinements and one fixed-frequency exterior and
combined center/surface-cut pilot are measured. All results are binary64;
no independent arbitrary-precision bound or uniform error estimate.
No root count, mode order, or family identity is inferred from seed
selection. Strong damping alone does not certify a w-mode subtype.
The low-g comparison is real component only; damping is not reassessed.

## Source comparisons and limitations

KR A.18 retains G05 fixed tolerances (0.02 km, 0.005 nominal solar masses,
0.03 kHz, 12% relative e-folding time). A.19 and A.20 use the same
predeclared tolerances. Both methods agree numerically, while published
A.19/A.20 frequency rows fail. Rounding alone cannot explain these
differences. Exact historical input/convention/numerical discrepancy
remains unresolved; no tolerance changes and no claim that the paper
is erroneous. AKS model 4 uses K=100 km^2 and rho_c=10^16 g/cm^3,
giving chi_c=2Ke_c=1.485232... >1; the causal EOS implementation is not
silently extended. AK98 realistic EOS, KHA15 stratified crust/composition,
and TL20 hybrid EOS inputs are incomplete, so their actual table modes
are blocked. CT PDF timeout and LNS PDF access denied; no independent
continued-fraction reproduction. The local polar benchmark roots use
causal KR A.18 input, not the AKS model-4 table. Source locks identify
formulation sources, not external numerical agreement for these roots.
All remaining mandatory overtone/ell/family/window and material-interface
eigenmode claims stay BLOCKED_VALIDATION. The previous Cowling
background-only validation is not a full-GR spectral oracle.

## Replay

Use repo root; prior native library paths and hashes are in the audit
and previous local backup receipts. Obtain exact versioned source PDFs
in G14_SOURCE_DIR (default local G14_source_bytes directory). Verify
source_lock hashes before execution. Run:

    PYTHONPATH=python_frontend:. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 artifacts/full_gr/G14/finite_audit.py
    PYTHONPATH=python_frontend:. PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -m pytest -q python_frontend/tests/full_gr/test_benchmark_oracles.py

Run from a clean environment with the documented prior shared libraries.
The two failed audit attempts are preserved (serialization and evaluation
cap); the final campaign reused coarse derivative estimates without
relaxing the fixed tolerances or eliminating fixture cases. Profile S
final campaign count includes TOV RHS, production operators, reference
matrices/collocation nodes, FE quadrature. Exploratory/debug runs are
not the final finite campaign. Full original source PDFs are retained
locally only; no PDF or full extracted source text committed.
