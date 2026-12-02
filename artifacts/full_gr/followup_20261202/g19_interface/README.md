# Two sharp phase transitions and outgoing quadrupolar modes

The G19 `css_two_jump` input specifies a self-bound, equilibrated, spherical star with central enthalpy 0.35, surface energy density 200 MeV/fm³, transition enthalpies 0.1 and 0.2, and energy density jumps 60 and 90 MeV/fm³ in increasing enthalpy order. All runs use the complete locked CSS parameter tuple from `specs/full_gr/spherical_release_matrix.json`. We checked the EOS parameters and stellar mass and radius against that record. The EOS implementation fingerprint includes the bytes of `background.py` and changed when the previous endpoint fix landed. The refined radius is 11.4117734553 km and the geometrized mass is 2.88508288662 km.

## Conversion-law result

With time dependence exp(−iωt), define k = ωM_geom/c. Use the same open disk |k−0.047| < 0.022, ℓ=2, and the same physical background for all four ideal junction-law assignments. On the retarded sheet, the sampled determinant winds 2, 1, 1 and 0 times. Independent multiple shooting recovers the following real frequencies. Each law pair lists the deeper transition first (h=0.2).

| Inner | Outer | Numerical count | Real frequencies (Hz) |
|---|---|---:|---:|
| slow | slow | 2 | 620.037286, 941.102587 |
| slow | rapid | 1 | 856.824032 |
| rapid | slow | 1 | 743.873783 |
| rapid | rapid | 0 | — |

Switching just one conversion law changes how many low-frequency modes lie inside this disk. For slow conversion the interface follows the normal material displacement. For rapid conversion it follows the perturbed isobar, allowing material to cross and relax the density contrast. This points to the buoyancy of a displaced, slowly converting interface on this star. Tonetto and Lugones derived the single-interface slow/rapid conditions and the qualitative disappearance of finite-frequency discontinuity buoyancy for rapid conversion. Their models supply a physical interpretation. Frequencies in the table are our calculations on this CSS star. [Primary source](https://arxiv.org/abs/2003.01259)

The root search seeded by the original 2400−12i Hz fixed-frequency probe also finds a separate pole at 2004.768233 Hz (slow/slow) and 2004.385246 Hz (rapid/rapid), each with numerical count one on its own disk of radius 0.001 in k. The lower-frequency disk and these two root-centered disks are different search regions.

## Determinant and checks

1. Propagate the two regular Lindblom–Detweiler columns from the center to the finite-density surface using fourth-order Runge–Kutta in log radius on each open phase. Apply the original G09 analytic transfer at each one-sided jump. Its shear is zero for a slow interface and implements moving-isobar matching for a rapid interface.
2. Form two boundary rows from the surface fluid variable X and the wedge of the surface Moncrief vector with the outgoing Zerilli vector. Differentiate both master solutions in the same dimensionless tortoise coordinate by multiplying the external derivative by R/M. The determinant acts on the two regular center amplitudes. The free-surface condition is exact, even for a finite surface density. No surface traction or massive shell is imposed.
3. At fixed background coordinate, the LD matrix is Laurent-linear in (ωR/c)². A complex off-basis evaluation on every mesh node checks the cached coefficients (maximum relative defect 1.29×10⁻¹⁵). The exact ℓ=2 indicial polynomial λ²(λ+5)² gives det(2I−A₀)=196, so the quadratic center correction introduces no pole in either disk. Other frequency denominators exclude only zero in this chart. The count uses the unnormalized complex determinant, a fixed angular ray, a fixed endpoint, and positive-real finite disks away from zero and the cut. Floating-point adaptive exterior propagation and finite contours support a numerical count.
4. On the low-frequency disk, the three periodic grids (32, 64, 128) agree for each law assignment. Two off-grid phase probes pass in each case. A 1600M upper ray and a 16th-order exterior series cover its lower frequencies. The raw complex contour samples are in `conversion_windows.json`.
5. Independent adaptive multiple shooting propagates phase-local enthalpy IVPs in different directions and solves for explicit interface displacements. It uses the original rectangular G09 block and a compactified collocation exterior. Local projected corrections recover all four low-frequency roots, with maximum real frequency difference 0.009813 Hz and final projective mismatch below 3.60×10⁻¹⁰. These implementations share the equilibrium model and pointwise field equations. For the two ∼2 kHz poles the independent check evaluates the outgoing line at the transfer root (worst mismatch 5.08×10⁻⁸). Combined mesh, center, background and exterior refinements change those complex frequencies by less than 0.00047 Hz.

Closure applies to actual local complex BVP execution for a star with two ideal interfaces, two catalogs of finite spectral windows and explicit conversion comparisons. Individual radial orders, material-profile overlap, integrated physical/numerical error envelopes, and a public installed adapter with these outputs remain open. The tiny imaginary components of the lower poles have no validated damping budget. The all-rapid zero count applies to the selected disk; a global zero-frequency classification requires the stationary system.

## Reproduction

Run from repo root with NumPy, SciPy and SymPy available.

```bash
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
dir=artifacts/full_gr/followup_20261202/g19_interface
python3 "$dir/center_check.py"
python3 "$dir/css_polar.py"
python3 "$dir/conversion_windows.py"
```

The scripts distinguish true zeros, outgoing-line agreement, and constraints. Projective divisions occur only in the independent local corrector with a checked denominator. Search seeds and the low-frequency disk followed an exploratory run. This is a fixed-model research follow-up and uses its own calculation budget.
