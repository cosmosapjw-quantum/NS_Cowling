# Inverse crust structure and held-out axial spectrum

SA Tables 1 and 4 provide a test of the reconstructed DH crust that can be
performed without integrating the RNS or APR core. At fixed total mass and
areal radius, the TOV equations determine every lower-pressure shell
uniquely, given its EOS. The surface mass, radius and tabulated compactness
are the only stellar calibration inputs in this calculation. The core
mass/radius and all 18 torsional frequencies are held out. The
reference rows are non-superfluid quadrupole Cowling values. The separate
full-GR Table 4 frequencies remain in the evidence file with their labels.

## Inverse calculation

Use geometric energy density and pressure (km⁻²), r,m in km, x=ln P.
Then dPhi/dx=−p/(ε+p), dr/dx=r(r−2m)(dPhi/dx)/(m+4πr³p),
and dm/dx=4πr²ε dr/dx. At the surface use Phi=ln(1−2M/R)/2.
The low-pressure tail has a constant-density surface completion; the
ten tabulated zero-width pressure jumps remain one-sided. Between distinct
knots mass-energy density and shear modulus interpolate linearly in log P,
log quantity. The governing equations use the 149-row thesis table,
DH Wigner–Seitz radii and isotropic Coulomb shear as in the previous
reconstruction. Surface compactness provides a conversion check:
all six Table 1(b) rounding intervals for beta R/M share
[1.4772928583, 1.4773026011] km per solar mass. Using the midpoint
predicts the held-out boundary more closely than the modern nominal value
1.4766250381 km. No mode frequency enters this choice. We retain
G=6.67430e-8 cgs and c=29979245800 cm/s in the pressure conversion;
the mass-unit inference alone does not determine the authors' G and c.

The radii at the printed base differ by 1.08–4.13 cm. All six mass
differences are below 8.28e-6 solar masses. Independent inversions of the
published core radii give 5.37203–5.37370e32 dyn/cm² against the
5.374e32 printed base. For B1 the core-mass central value falls just
outside the tabulated pressure interval; its pressure inversion is null.
The reported corner ranges vary rounded surface M,R and common mass unit,
and include quoted core rounding. For three radius rows (A1, B1, B2) a
small residual remains throughout those corners. Thus the source
consistency is quantitative and finite. The inverse equations cannot
identify the entire core or certify the original interpolation.

For each inverse crust the program solves the self-adjoint Cowling
torsional eigenproblem with zero traction at both boundaries. A second
implementation propagates displacement and traction using midpoint matrix
exponentials from the surface and roots the terminal traction at the core.
The first three modes have radial node counts 0,1,2. The latter method
uses intervals around computed finite-element roots for its initial
brackets. Both use the same density/shear profile and boundary conditions.

| Model | t0 [Hz] | t1 [Hz] | t2 [Hz] |
|---|---:|---:|---:|
| A1(b) | 31.069319 | 881.120847 | 1449.343298 |
| A2(b) | 27.160458 | 1794.126415 | 2963.204891 |
| B1(b) | 34.525828 | 1031.476726 | 1697.492269 |
| B2(b) | 31.867468 | 2144.748426 | 3542.416214 |
| APR1(b) | 28.841366 | 583.972892 | 955.664354 |
| APR2(b) | 20.730740 | 1649.378443 | 2724.916763 |

Across all 18 frequencies the maximum relative difference against the
published Cowling column is 4.642e-5. The maximum 32→64 finite-element
subdivision change is 1.898e-6; the largest difference from flux shooting
is 7.960e-7 at 64 subdivisions. This isolates the axial crust elasticity
conditional on the published exterior background.

## Paired core check

The (a) and (b) cases have identical printed central densities. If they
shared identical central state and EOS at all pressures above the DH base,
their enclosed mass and radius there would also agree by interior TOV
uniqueness. For each of four A/B pairs, integrate inward separately from
the two observed (M,R) points using their own low-pressure tables. Core
mass differences (a minus published b) are 0.001490, 0.002223, 0.000205
and 0.001275 solar masses for A1, A2, B1 and B2, respectively. Thus
most of the published total mass shift occurs in the inferred core when
using these available low-pressure data and control choices.

Appendix A.1 of SA uses enthalpy as the integration coordinate. We tested
the distinct possibility of holding central enthalpy fixed on switching
crusts. Integrate dh=dp/(ε+p) for each actual piecewise-log EOS,
recompute the corresponding central density with no fit, and compare
both forward model shifts. The A1 mass difference is approximately
recovered but the A2, B1 and B2 results exclude that as a universal
explanation. The table records the *change* in total mass from (a) to (b),
in solar masses.

| Model | SA | Same central density | Same central enthalpy |
|---|---:|---:|---:|
| A1 | −0.001530 | −0.0000341 | −0.001512 |
| A2 | −0.002220 | −0.00000315 | −0.00000475 |
| B1 | −0.000230 | −0.0000215 | −0.001067 |
| B2 | −0.001280 | −0.00000181 | −0.00000786 |

The source leaves the exact joined EOS/central sequence uncertain.
AC-G25-03 still requires the full model, including the metric response
of the core and spacetime w-modes. The earlier independent forward
full-GR axial roots are retained. AC-G25-01 concerns a different
zero-shear limit and does not follow from the present envelope inversion.

## Primary source and reference identification

- [Samuelsson & Andersson 2009](https://arxiv.org/abs/0903.2437), Tables 1–4 and App. A.1. Native PDF SHA-256 65b29f3493e6258f73d5bc92ab2f1fe7052b4e5755865f254471ef565e578a6a.
- [Samuelsson thesis](https://www.diva-portal.org/smash/get/diva2:189817/FULLTEXT01.pdf), Tables 2.1–2.3, and [Douchin & Haensel 2001](https://arxiv.org/abs/astro-ph/0111092), Tables 1–3. Exact table parse and hashes come from the checked predecessor implementation.
- [RNS frozen A/B source](https://github.com/cgca/rns/tree/87ea68246ee990256f94aa91a0506f54d78dd8d0). Both inputs are hash-checked. No numerical core input is consumed by the held-out envelope spectrum.
- An independent physical polar reference is [Krüger & Sotani 2025](https://arxiv.org/abs/2411.03940), v2 PDF SHA-256 10e8359f799a9b7e02f533beb5890183a9f49a8f1f6940564ffb6043448b8fdb. Table I for the 5.36e14 g/cm³ model gives full-GR s1=0.3786 kHz. Table VII gives i1=48.51 Hz and i2=40.91 Hz. These rows require the Oyamatsu–Iida EOS (K0=230 MeV, L=42.59 MeV), nonzero cylindrical-pasta Coulomb energy/volume fractions and phase changes at 0.06238 and 0.07671 fm⁻³. Model-resolved OI thermodynamic and elastic profiles were not recovered. Importing the DH elastic coefficients into that comparison would change the physical problem. No polar reference pass is inferred. The SLy4 points of [Chirenti et al.](https://arxiv.org/abs/1705.04751) use Newtonian oscillation equations on a TOV background and cannot serve as a full-GR polar spectral reference either.

## Replay

Run at the repository root with one BLAS thread. INPUT contains sa.pdf,
thesis.full.pdf, dh.pdf, eosA, eosB with the hashes in the scripts.
The output JSON carries the models, rounding tests, alternate units, all
refinements, status of each inversion and scientific comparison.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=python_frontend
    D=artifacts/full_gr/repair_after_g26/g25_crust
    python3 -B "$D/envelope_probe.py" "$INPUT" --out "$D/envelope_results.json"
    python3 -B "$D/paired_core_probe.py" "$INPUT" --out "$D/paired_results.json"
    python3 -B "$D/traction_check.py" "$INPUT" --out "$D/traction_results.json"
    python3 -B "$D/verify.py"
