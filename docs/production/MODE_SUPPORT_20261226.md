# Reproducible finite-window mode calculations

26 December 2026. This record covers new calculations on the research branch.
It leaves historical Cowling-v1, G19 and other release decisions intact.

## Choosing the equations

| Channel | Entry point | What a successful calculation establishes |
|---|---|---|
| Spherical Cowling f and acoustic overtones | `compose_modes.survey_cowling`, `compose-modes cowling` | Local real roots with matched profiles and W/V node counts. Integer 2 ≤ ℓ ≤ 20 and −ℓ ≤ m ≤ ℓ. Spherical symmetry gives a 2ℓ+1 degeneracy. |
| Direct V3 normalized EOS, ℓ = 2 | [compose-research mode](DIRECT_OVERTONES.md) | A single caller-supplied order and bracket checked against the reconstructed profile, reusing the same background across orders. |
| Smooth stable buoyancy and mixed candidates | `compose_modes.survey_stratified`, `--inverse-gap` | Two-sided matching at positive frequencies, with an explicit frozen response. The low-frequency tag is a candidate, with order left open. |
| Maxwell interface, one crossed jump | `survey_cowling` with `conversion="slow"` or `"rapid"` | Separate interface conditions, phasewise signatures and junction diagnostics. A discontinuity mode requires branch continuation for identification. |
| Full-GR radial, ℓ = 0 | [solve_spectrum with radial_interval](RADIAL_EXTENDED.md) | Signed ω² and absolute orders F through H20 in bounded requests, including disjoint high-order subsets. |
| Full-GR polar dipole, ℓ = 1 | `solve_spectrum` with `dipole_bracket` | Smooth center-of-mass-fixed boundary problem. A translation is excluded. |
| Full-GR radiating polar and axial, ℓ ≥ 2 | `solve_spectrum`, `track_branch` | Local complex-frequency regions on the specified retarded sheet. Polar fluid or spacetime and axial w-mode interpretations require additional evidence. A pole alone gives no family or damping certification. |
| Static and forced sectors | `zero_sector`, `compute_response` | Stationary constraint or a specified axial derivative-jump response. Neither is counted as a new oscillatory eigenvalue. |
| Layered full-GR | `solve_spectrum` on supported CSS inputs | Explicit conversion laws and interface brackets under the CSS restrictions. |
| Inertial and r branch | [solve_material_spectrum](MATERIAL_SPECTRUM.md) | First-order uniform rotation, axial-led truncation, signed pattern speeds for 2 ≤ abs(m) ≤ 4. |
| Torsional, polar shear, radiating elastic axial | [material sectors](MATERIAL_SPECTRUM.md) | Finite-element spectra or local exterior matching. The ℓ = 1 rigid-rotation null direction is identified separately. |
| Superfluid relative motion and coupled polar | [material sectors](MATERIAL_SPECTRUM.md) | Counterflow Ritz values or local outgoing quadrupolar candidates on the specified two-component models. |

Use the typed entry points for material models. The legacy v1 selector retains
its f/p1 restriction. Each calculation has its own closure, background, accuracy
and boundary conditions. Never combine these rows into one spectrum of a star
without verifying those inputs. There is no claim of a complete spectrum,
a global mode label through avoided crossings, or a general code for fast or
differential rotation, magnetic fields, dissipative transport and fully coupled
elastic, superfluid and radiative dynamics.

## Reproduction

Use the checkout, Python dependencies and qualified native builder described
in the project README. Set `NS_COWLING_CACHE_ROOT` outside any sync folder.
The following commands use a private output directory.

```sh
export PYTHONPATH="$PWD/python_frontend:$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python3 -m compose_modes.cli cowling --energy-polytrope-hc .1273485333381812 \
  --ell 20 --m -20 --window-hz 8500 9800 --step-hz 125 --output "$out/acoustic.json"
python3 -m compose_modes.cli cowling --energy-polytrope-hc .1273485333381812 \
  --inverse-gap 2 --window-hz 40 200 --step-hz 2 --output "$out/buoyancy.json"
python3 -m compose_modes.cli cowling \
  --source data/core_support_20261117/primary_v1/REPRESENTATION.json \
  --density-fm3 .35 --window-hz 900 3900 --step-hz 130 --output "$out/source.json"
python3 validation/reference/extended_multipoles.py --output "$out/reference.json"
python3 validation/reference/check_survey.py --reference "$out/reference.json" --output "$out/check.json"
python3 validation/reference/frozen_pressure.py > "$out/pressure.json"
```

CLI exit 0 means the finite search was evaluated. Exit 1 preserves an
unresolved receipt, exit 3 reports a contract or environment error, and
argparse exits 2 for syntax errors. Inspect the modes array even on exit 0.
An empty window can miss closely spaced or even-multiplicity roots.
The CLI records the input hash and actual numerical controls, effective
source hashes and Python runtime. Set `--source-sha256` to pin the EOS bytes.
For a sharp source use a `WholeCrustBarotrope` contract, its central baryon
density and `--conversion`. Python callers must use `solve_tov_contract`
for the sharp background to retain the native source receipt.

## Smooth and interface checks

The acoustic scan changes determinant spacing, tolerance and background
interpolation resolution. It checks the same TOV solution at both levels.
Retained modes must match uniquely across levels. For the native profiles the
normalized determinant, join mismatch and free-surface residual must be ≤ 1e-5.
Both junction residuals must be ≤ 1e-9. Signed node counts must agree with
the profile counters at 180, 360 and 720 points by default. A missing or
duplicate acoustic order, a count drift or an unresolved profile withholds
the window's labels. The kinetic form includes the angular factor ℓ(ℓ+1).
Integration is performed separately on either side of a discontinuity.

On the energy polytrope `P = ε²/(10^35 J m⁻³)` with compactness 0.1 and
surface enthalpy 3e-8, the [native survey](cowling_survey_20261226.json)
covered 200–9800 Hz. The [independent Galerkin calculation](multipole_reference_20261226.json)
used its own radial TOV, quadratic elements, a surface mass term, three meshes
and a shifted inertia check. For ℓ = 2, 3, 4, 6, 8, 12 and 20 the 63 f–p8
pairs agreed to a maximum absolute difference of 0.000544721 Hz and a
maximum fractional difference of 6.068e-8. The largest discrepancy occurred
at ℓ = 20, p8. The remaining 32 local orders through p15 lack this independent
comparison. All 95 native matches had normalized join errors below 2.44e-8.
These differences measure sampled sensitivity on one model.

The negative-m CLI example at ℓ = 20 gives p8 at 8977.20024 Hz and p9 at
9680.51093 Hz for the CLI background settings. The smooth tabulated test
at 0.35 fm⁻³ gives 2068.52159 Hz. In the locked M2 test at 0.55 times
0.30385128926615257 fm⁻³ the 2940–3150 Hz window gives 3038.30121 Hz for
rapid conversion and 3071.40865 Hz for slow conversion. Each has W counts
(1,0) and V counts (0,1) across the phases. A guessed p or interface label
would hide this distinction.

## Frozen response and a separate pressure calculation

Use signature (−,+,+,+), areal radius in km, lapse $e^\Phi$ and radial
metric coefficient $e^{2\Lambda}$. Let $g=d\Phi/dr$, $k=2\pi f/c$ with
$c=299792.458$ km/s and cyclic frequency $f$ measured at infinity.
The sound speeds enter as $\chi=c_s^2/c^2$. The frozen closure follows
[Counsell et al., MNRAS 536, 1967, equations 31–32](https://doi.org/10.1093/mnras/stae2721).
The benchmark supplies a synthetic response. A realistic calculation needs
an independent adiabatic derivative at fixed entropy and composition.

Write $a=1/\chi_{\rm ad}$ and $D=1/\chi_{\rm eq}-a$. We restrict to
$D\ge0$ and $a\ge1$. For a tabulated response the Python API accepts
increasing pairs of dimensionless enthalpy and D covering the star.
The solver bounds the sound speed on the common partition of the two
interpolants and inserts response knots into the integration grid. The
separate extrema test may conservatively reject a marginally causal table.

With angular dependence suppressed define $\xi^r=e^{-\Lambda} W/r^2$
and $\delta P/(\varepsilon+P)=-k^2 e^{-2\Phi}V$. From
$\Delta\varepsilon=a\Delta P$ and $P'=-(\varepsilon+P)g$ one obtains
$\delta\varepsilon=a\delta P + D(\varepsilon+P)g\xi^r$. Substituting
in the radial Euler equation and the compression equation gives, in
$w=W/r^{\ell+1}$ and $v=V/r^\ell$,

$$
w'=a(k^2 r e^{\Lambda-2\Phi}v+gw)
-\frac{\ell+1}{r}(\ell e^\Lambda v+w),
$$

$$
v'=(2g-\ell/r)v-e^\Lambda w/r+
Dg\left(v+\frac{g e^{2\Phi-\Lambda}}{k^2r}w\right).
$$

Each coefficient has dimension inverse length. Center regularity gives
$(w,v)=(1,-1/\ell)$ to leading order. At the finite enthalpy surface
$\Delta P=0$ gives $k^2 r e^{\Lambda-2\Phi}v+gw=0$. The zero-frequency
limit needs its own equations. At $D=0$ the ordinary barotropic problem
is recovered. The sampled buoyancy frequency at infinity is
$N/(2\pi)=c e^{\Phi-\Lambda}g\sqrt{D}/(2\pi)$.

The solver integrates both legs using classical RK4 on a grid clustered at
both ends in the square-root enthalpy coordinate. It changes the base count
from 2048 to 4096, the target matching radius from 0.53 R to 0.68 R and
halves the frequency spacing. Each normalized determinant must be ≤ 1e-7 in
magnitude. Each pair must agree within max(0.0001 Hz, 1e-5 f). Changed
counts or ambiguous matches prevent promotion. At most 1024 initial
frequency intervals and 64 brackets per level are accepted. Near zero
frequency even this doubled grid can miss many roots. Reduce the window
and scan step, and check the branch separately.

For ℓ = 2 a [separate pressure implementation](../../validation/reference/frozen_pressure.py)
uses a radial TOV integration, log areal radius, adaptive DOP853, a 0.44 R
match and variables $X=e^\Lambda \xi^r/r$ and
$Y=\delta P/[(\varepsilon+P)(kr)^2]$. With $E=e^\Lambda$ and
$U=e^{2\Phi}$, its equations are

$$
\frac{dX}{d\log r}=(rga-3)X+E(6U-r^2ak^2)Y,\qquad
\frac{dY}{d\log r}=\left(E/U-Dg^2/(Ek^2)\right)X+(Drg-2)Y .
$$

The first cross-check exposed a missing E on the pressure compression
term in the independent calculation, shifting the upper root by 0.244 Hz.
The corrected [seven reference brackets](frozen_pressure_20261226.json)
and the CLI scan at $D=2$ agree within 2.42e-7 Hz. In increasing Hz the
CLI candidates are 41.596129, 47.379447, 55.034156, 65.646017, 81.345584,
106.977188 and 156.615947. The sampled peak is 241.43 Hz. At D = 0.5
the corresponding frequencies in 20–100 Hz are within 0.6% of half the
D = 2 values. The D = 0 run reproduces f, p1 and p2 of the independent
barotrope within 0.001 Hz. This validates numerical limits and consistency
of two formulations of the same equations. It leaves response microphysics
and a global g-mode numbering unresolved.

## Validation record

The workstation ran the full-GR suite with the actual G22 packet directory
and the checked Fortran build (436 passed). A separate pytest run covered
136 cases in `test_direct_overtones`, `test_storage_cache` and the production
tests for `extended_multipoles`, `mode_cli`, `mode_survey`, `stratified_survey`,
`mode_identity`, `root_conditioning` and `native_source_state`. The analytic
buoyancy and high-ℓ CLI examples each reproduced byte-identical receipts on
the same workstation. A narrow acausal spike, a deliberately coarse scan,
a wrong acoustic order, perturbations of the node counts and sampling budget
exhaustion are negative tests. Independent discretization comparisons do
not provide a continuum error bound. General release qualification and
redistribution remain subject to the project claim and licensing decisions.
