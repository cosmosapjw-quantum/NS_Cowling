# Three-level material frequency checks

Use `refine_material_spectrum(problem, sector=..., levels=[a,b,c], rtol=..., atol_hz=0., **controls)` from `compose_modes.material_refinement`. The physical inputs and other controls follow [the sector adapters](MATERIAL_SPECTRUM.md). Each solve starts with the same seed, bracket or physical input. The caller supplies the target for the real part of the signed inertial frequency in Hz. A run compares two consecutive shifts, preserves the three trials and withholds the entire candidate list on a failed check.

## Sampled criteria

The fine shift must satisfy |f₂ − f₁| ≤ atol_hz + rtol |f₂| and must not grow relative to |f₁ − f₀|, allowing a 64-ulp roundoff floor. Static null directions must remain exact zeros. The inertial-frame check uses ω = (m − κ) Ω, with both signs preserved. For discrete spectra each reported rank needs a reciprocal unique nearest neighbour across both transitions, including comparison against one additional positive upper guard. Algebraic residuals where provided must be at most 1e−8. A change greater than 0.1 in shear fraction, relative energy fraction or leading axial harmonic weight vetoes the comparison. These are conservative sensitivity screens. Passing does not establish global mode identity through a crossing. Local complex searches compare only Re ω and keep damping unresolved.

## Solid compression

The original polar discretization exhibited large drift despite small algebraic residuals. The fluid already allowed a cellwise compression projection. The optional `solid_projection=True` replaces the solid bulk quadratic form ∫w d² by (∫w d)²/∫w, with d the enthalpy perturbation and w its existing positive quadrature weight. The difference is the weighted variance, so the projected bulk stiffness is smaller in the positive-semidefinite order. This relieves the stiff volumetric constraint of low-order displacement elements at small shear modulus. Deviatoric terms and the mass matrix retain full quadrature. The regression test checks the generalized eigenvalue ordering, fixed mass and nullity on the same mesh. With fluid projection, each fluid cell contributes one scalar compression constraint. The check requires one numerical null direction per fluid cell.

The optional `split_shell_mesh=True` assigns half the nominal cells to the solid and splits the remainder by fluid interval length with at least two per region. Recorded zone counts include any rounding. Both new controls default to false. Example for a prepared `ElasticMaterial` with a finite ocean:

```python
from compose_modes.material_refinement import refine_material_spectrum
result = refine_material_spectrum(
    shell, sector="elastic_polar", levels=[64,128,256], rtol=3e-4,
    ell=2, count=3, solid_projection=True, split_shell_mesh=True,
)
```

## Measurements

The [saved experiment](material_refinement_20261226.json) used rtol 3e−4 and zero absolute tolerance. The choices were explored on these fixtures, so an independent physical benchmark remains necessary. Different rows use distinct stars and material laws. The numbers are final sampled values unless the row is withheld.

| Sector | Three controls | First signed frequency in Hz | Last fractional shift |
|---|---|---:|---:|
| Torsional | base meshes 24, 48, 96 | 44.070692 | 4.39e−9 |
| Elastic polar, historical controls | 64, 128, 256 | withheld | 2.36e−1 |
| Elastic polar, projected and split | 64, 128, 256 | 22.495284 | 2.06e−4 |
| Elastic axial | 24, 48, 96 | 44.419239 | 1.95e−10 |
| Counterflow | base meshes 24, 48, 96 | 6644.298280 | 6.30e−6 |
| Coupled superfluid polar, compositional slope 0.04 | 48, 96, 192 | 2939.303241 | 1.63e−6 |
| r branch, m = 2 | 6, 8, 10 | 4.396606 | 2.00e−8 |
| Inertial, m = −2 | 6, 8, 10 | −4.396606 | 2.00e−8 |

Torsion and counterflow compare the existing adapters' fine results at twice each base mesh. For elastic axial the control n sets radial points and the mesh, with 4n+1 background points and 2n exterior points. Superfluid levels are steps per region. Rotation uses the indicated radial degrees and increases the angular cutoff by two at a time starting at 4, testing the omitted harmonic residual at 0.002. These scans hold physical models fixed.

For the lowest positive polar value the historical sequence was 43.7663, 30.8499, 24.9608 Hz. The revised calculation yielded 22.4721, 22.4907, 22.4953 Hz with shear fractions 0.97177, 0.97162, 0.97158. A projected form can introduce spurious low modes. Nullity and sampled stability alone provide no continuum error bound or proof of a physical shear family. The public statuses and the historical calculations remain separate.

Recompute with `PYTHONPATH=python_frontend python3 python_frontend/tests/full_gr/test_material_refinement.py`. The corresponding pytest suite checks all seven sectors and the historical polar failure, injects corrupted identities and spectra, verifies signed mirror symmetry, and compares three counterflow roots against the spherical Bessel derivative.
