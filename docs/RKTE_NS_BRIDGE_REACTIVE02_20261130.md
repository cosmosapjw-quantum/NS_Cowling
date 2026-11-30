# RKTE–NS_Cowling source integration and physical mode diagnostics

Date: 2026-11-30 (Asia/Seoul). Base commit: `863d35f2d1adc9a31b667fbba60962917c1dd08b`. Branch: `research/rkte-reactive02-20261130`. The production branch and its N00–N13 plan are unchanged. This bridge is an additive source-checkout consumer of the C20/N01 native solver.

## What changed

`compose_eos.rkte_bridge` now reads the pinned original M2/M3 archive, runs the native source-exact TOV/Cowling solver, exports named SI density and phase-side profiles, supplies a common gravitational-mass/areal-radius optical input contract, and evaluates the same-background physical kinetic bilinear. The existing `StellarBackground.summary()` and `SharpStellarBackground.summary()` now report the backend stored in the actual background configuration. Previously both could incorrectly report a Python reference backend for a native Fortran background. No physical solver expression, gate, tolerance, EOS or historical admission was changed by this metadata repair.

The public source-exact integration API used here is `solve_sharp_background_native` and `NativeSharpCowlingDVODE(coefficient_backend='native_source_cs2')`, with `root_backend='fortran_source_exact'`. The older `compose_cowling.solve_*` executable wrapper is a separate path. The original immutable input is `data/eos_missing_data_recalc_20261119/artifacts/EOS_ALL_REQUESTED_SOURCE_LOCKED_NESTED_20261119.zip`, SHA256 `299de43bb4f0a87ebfc4f1139ab3c8b51c344937ec3637cdff644e9ca8ab2c04`.

## Physical and unit contract

The metric signature is (-,+,+,+), with `g_tt=-exp(2 Phi)c^2`. Mass is gravitational mass, radius is areal radius, and `epsilon` includes rest energy. Every exported density row distinguishes baryon number density from total mass-energy density epsilon/c^2. Pressure and energy density use Pa and J/m^3, respectively; the native source remains in MeV/fm^3 and the native stellar algebra in geometrized km. `1 MeV/fm^3 = 1.602176634e32 Pa`, `1 fm^-3 = 1e45 m^-3`. Optical inputs explicitly name both `compactness_GM_over_Rc2` and `two_GM_over_Rc2`; the ambiguous historical `compactness` name is not used.

The background is spherical, static and isotropic. The perturbation closure remains `Gamma1=Gamma_eq`, ell=2, in the relativistic Cowling approximation. M2 has an ideal rapid Maxwell interface, and M3 an ideal slow CSS interface. The surface is the original positive enthalpy cutoff `surface_h=3e-8`, with finite positive pressure; no exact-vacuum junction or full-GR mode frequency is claimed. These runs do not supply frozen-composition susceptibilities or finite-rate chemical eigenmodes.

Each density profile keeps two rows at the density jump, with identical radius and explicit phase-side labels. No plotting or quadrature consumer should interpolate through the jump. The exterior optical contract only supplies M and R for a Schwarzschild exterior; rotation, atmosphere, emission law and observational inference belong to a separate receiver.

## Kinetic bilinear implemented

For physical amplitudes W [m^3], V [m^2] and unit-normalized spherical harmonics,

\[
K_{ab}=\sum_p\int_p \frac{\epsilon+P}{c^2}e^{\Lambda-\Phi}
\left(\frac{W_a^*W_b}{r^2}+\ell(\ell+1)V_a^*V_b\right)dr.
\]

This is the already derived physical norm in `docs/COWLING_KINETIC_PRODUCT_MAXWELL_20261123.md`, now evaluated on actual source-locked modes. The implementation is restricted to the same background identity and the same ell/phase topology. It integrates each physical phase separately and treats within-phase matched-shooting duplicate points explicitly. A common positive trapezoid rule is used for Kaa, Kbb and Kab, so the discrete normalized product obeys the Cauchy bound. The largest relative duplicate disagreement is retained as a diagnostic.

Native mode profiles divide both W and V by max|W|; exported W is dimensionless and exported V has units km^-1. Dimensional products below choose max|W_phys|=1 km^3 for each mode, solely as a declared amplitude convention. The normalized overlap and per-phase fractions are independent of that choice. Absolute excitation energy is not inferred.

The analytic flat ell=2 check uses constant H/c^2, W=A r^3 and V=-A r^2/2, for which `K=H A^2 (R^5-r0^5)/(2c^2)`. The independent test checks this integral, amplitude/sign invariance, separate phase integrals, mismatch rejection, duplicate handling and backend metadata.

## Actual native runs

The campaign ran serially after one native prebuild, with BLAS/OMP/MKL threads all 1. Python 3.12.3, NumPy 2.4.2, GNU Fortran 13.3.0. Native shared-library SHA256: `bde5d8b9c04856f9210294203b1df9d927e33660ebae69298866449bd0dfee61`.

Baseline controls match the inherited C17/C20 anchor: TOV rtol=3e-10, atol=3e-11, max_step_h=.004, native_samples=2049; Cowling rtol=1e-9, atol=1e-12, max_step_h=.002; geometry samples=4097, profile_points=360, root_xtol_hz=1e-5. Refined controls use TOV rtol=1e-10, atol=1e-11, max_step_h=.002, native_samples=4097; Cowling rtol=3e-10, atol=3e-13, max_step_h=.001; geometry samples=8193, profile_points=720. EOS, closure, phase law, cutoff and admission thresholds remain fixed.

| Model | Refined M/Msun nominal | Refined R (km) | Refined f (Hz) | Refined p1 (Hz) |
|---|---:|---:|---:|---:|
| M2 rapid | 1.400000014038192 | 14.420419541600848 | 1842.3116675591923 | 5143.719707745038 |
| M3 slow | 0.6999997328105032 | 14.597942581565285 | 1564.2449496591803 | 3736.209150926615 |

Both baseline anchors reproduce the inherited f and p1 frequencies exactly in the printed binary64 results. All eight mode solves (two models, two controls, f/p1) satisfy the unchanged identity gates: f W/V nodes=(0,0), p1=(1,1). The largest refined matching and full-state join residual is approximately 1.459e-6 (M3 p1), below the existing 1e-5 threshold. Surface residuals are zero at the imposed numerical boundary.

| Model | Refined minus baseline f (Hz) | p1 (Hz) | M/Msun nominal | R (m) |
|---|---:|---:|---:|---:|
| M2 | 8.19746e-6 | 3.43978e-5 | 2.83027e-8 | -8.20510e-5 |
| M3 | 5.55829e-5 | -1.53743e-3 | -2.75827e-7 | 7.90872e-4 |

This single joint refinement measures sensitivity to the changed numerical controls. It does not isolate each error source, establish convergence order, or bound absolute error, source-law error, surface-model error or Cowling model discrepancy.

The native campaign additionally evaluates six central-density factors (.55,.70,.85,1,1.10,1.15) per source model, for 12 actual M–R points. These bounded source-supported sequences are not a maximum-mass or radial-stability survey.

## New measured mode diagnostics

| Model | Baseline absolute f/p1 kinetic overlap | Refined overlap | Refined f high-phase fraction | Refined p1 high-phase fraction |
|---|---:|---:|---:|---:|
| M2 | 5.8703139e-4 | 1.4716995e-4 | 0.9956205743 | 0.9798150128 |
| M3 | 7.2996985e-6 | 5.6389453e-6 | 0.7048170427 | 0.0137254027 |

At the M3 anchor the outer/low-density phase carries 98.62746% of the p1 kinetic norm, whereas its f mode has a 29.51830% outer-phase fraction. This is a conditional result of these actual eigenfunctions and the enthalpy/metric weighting. M2 and M3 have different mass, EOS and ideal conversion laws, so the cross-model difference is not an isolated effect of conversion. The small total f/p1 cross-products involve cancellation of phase contributions. The two numerical control levels support an orthogonality diagnostic; they do not prove exact discrete self-adjointness or completeness. Original branch-overlap gates are unchanged.

## Verification and cost

- `python3 -m pytest -q python_frontend/tests/test_rkte_bridge.py`: 7 passed in 0.82 s, exit 0.
- `python3 -m compose_eos.rkte_bridge artifacts/rkte_reactive02/outputs`: exit 0; total subprocess wall 24.276638 s, including cold native prebuild and all outputs. Internal campaign wall 23.779617 s.
- `git diff --check`: successful.
- The 24 output payload SHA256 entries were verified after transfer; compressed transfer archive SHA256 `66c72a9718497138f878f6ddd0c29494679b6c4f8048c5cf642ffe2de238ef2d`.

CSV CRLF record separators from the default Python CSV writer were subsequently canonicalized to LF for Git publication; all numeric field strings are unchanged. The current `SHA256.json` records the published representation. The original transfer archive is retained as transport evidence, not as the final byte identity of the LF CSVs.

These are actual scoped checks. The historical 95-test production suite was not rerun because the numerical kernel is unchanged and the selected tests plus original native anchors directly exercise the changed interfaces.

## Reproduction and outputs

Run from this source checkout with `PYTHONPATH=python_frontend`, a private TMPDIR and `OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=MKL_NUM_THREADS=1`:

```bash
python3 -m pytest -q python_frontend/tests/test_rkte_bridge.py
python3 -m compose_eos.rkte_bridge /absolute/new/output_directory
```

The output directory must not already exist. `campaign.json` retains the full anchor and refinement receipts; `refinement_comparison.json` contains measured differences; `mass_radius_sequences.csv` contains the 12 M–R points; `optical_backgrounds.json` is the common optical consumer input. Each model/control has a background JSON, density CSV, f-profile CSV, p1-profile CSV and result JSON. `SHA256.json` binds all other scientific output files.

Remaining bounded obligation: parent C9 review of the changed bridge, followed by report/plot integration. Finite-rate NS response and comparison to the RKTE smooth-star stability calculation must preserve their distinct operator domains; no one-jump-to-smooth or equilibrium-to-frozen closure substitution is performed here.
