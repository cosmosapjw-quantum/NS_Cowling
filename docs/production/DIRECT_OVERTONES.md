# Direct V3 quadrupole overtones

The staged `mode` command solves one matched, real-frequency Cowling mode
on a static barotropic background with spherical degree 2. The caller supplies
a positive frequency bracket in Hz and an integer radial order. Order 0 requests
the f mode. Every positive order n requests a local p_n candidate. The order
is a hypothesis to test against both computed eigenfunction components.

## Reproduce the DD2 case

Use a normalized CSV and the fixed central pressure for
`GPPVA_DD2__BBB_BHF2__css` from
`data/eos_direct_provider_v3/final_cohort/direct_v3_spectrum_234.csv`.
Set `NS_COWLING_CACHE_ROOT` to a writable non-synchronized directory.
Save the following as `opts.json` outside the cache.

```json
{
  "pc_pa": 1.4943156482225117e34, "target_mass_kg": 0.0,
  "p_cut_pa": 1.4419589833248072e21, "r0_m": 10.0,
  "rtol": 1e-9, "mode_rtol": 1e-9, "mass_rtol": 1e-10,
  "step_cap": 0.05, "match_index": 72,
  "residual_tol": 1e-6, "root_atol_hz": 1e-8
}
```

```sh
table=data/eos_original_normalized/GPPVA_DD2__BBB_BHF2__css.csv
compose-research mode "$table" --order 2 --bracket-hz 9500 10000 --options opts.json
compose-research mode "$table" --order 3 --bracket-hz 11000 11500 --options opts.json
```

The equivalent Python call is
`cell_artifact(table, "mode", opts, order=2, bracket_hz=(9500, 10000))`
in `compose_cowling.solver`. Omit `nmode`, `frequency_hz`, `frequency_lo`
and `frequency_hi` from the options. The native spectrum request uses
`nmode=1` and only its first slot. The CLI receipt and `result.json` expose
the checked label and frequency under `mode`. The two-slot `spectrum`
interface retains its previous f and p1 outputs.

## Checks and limits

The solver bisects the matched determinant. The frontend checks that the
root lies in the bracket and that both native residuals meet the requested
tolerance. The surface residual measures the imposed outer boundary condition.
It supplies a boundary consistency check only. The frontend reads the two
profiles again and checks the common pressure, signed radius and mass
mismatches, and the determinant. For each terminal point, put
`x = (W/r³)(r/R)` and `y = V/r²`. Normalize each pair to unit length and
take the inner vector followed by the outer vector in the determinant.
The common positive factor `(r/R)²` cancels separately on each leg.

Each profile must be finite and ordered in the integration direction. Repeated
cell endpoints must agree in W and V. The sign-bit count skips interior zeros,
rejects endpoint zeros and checks the relative orientation at the match.
For each component the inner and outer crossing counts must sum to the requested
order and agree with the existing product-based count. Rejected labels have
no success manifest. The cache key includes the order and bracket. Moving
between orders reuses coefficients and the background by reference, while each
matched shot still integrates the coupled equations.

| Order | Bracket (Hz) | Frequency (Hz) | Determinant | Surface residual | W, V crossings |
| --- | --- | --- | --- | --- | --- |
| f | 2400–2600 | 2513.182356156 | 2.600e−9 | 0 | 0, 0 |
| p1 | 7000–7200 | 7096.435530897 | 9.679e−11 | 0 | 1, 1 |
| p2 | 9500–10000 | 9654.139261002 | −4.589e−12 | −3.469e−18 | 2, 2 |
| p3 | 11000–11500 | 11374.533240341 | 5.163e−14 | 0 | 3, 3 |

The f and p1 frequencies differ from the V3 archive by +4.06e−9 and
−1.16e−8 Hz respectively. The p2 and p3 values are new regressions for this
stellar model. Changing
`step_cap` to 0.025, `match_index` to 85 and the p2 bracket to 9600–9700 Hz
gave 9654.139260767 Hz, a shift of 2.34e−7 Hz. This joint perturbation is a
sensitivity check. A convergence order or independent accuracy estimate
requires further runs with separately varied controls.

```sh
python3 -m pytest -p no:cacheprovider -q python_frontend/tests/test_direct_overtones.py
```

The test repeats the p2 request and compares file sizes and modification
times, checks the shared p3 background and rejects a p1 claim for the p2
bracket. Higher orders require new bracket and resolution checks. Sampling
can miss crossings and a wide bracket can hide several roots. This local
test cannot certify global completeness, branch continuation across stellar
models, stratified or rotating stars, or complex spacetime modes.
