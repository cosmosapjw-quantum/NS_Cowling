# R18 • Where the 447 pressure-secant decreases enter

**2026-12-12 · diagnostic complete for the R16 cohort only.** The 447 events in 234 cold barotropes separate into 324 crust events and 123 internal to a smooth pressure bridge. The common row-191 decrease appears after recomputing the baryon chemical potential. The bridge decreases are sensitive to quadrature across polynomial joins. These are properties of the stored representations. They establish neither a microscopic instability nor a preferred replacement EOS.

[Event ledger](../data/r18_localization/events.csv) · [Table and parent identities](../data/r18_localization/tables.json) · [Bridge experiments](../data/r18_localization/bridge_replay.json) · [Summary](../data/r18_localization/summary.json)

## What is counted

For a cold, beta-equilibrated barotrope with a single independent conserved baryon number, write $n$ in $\mathrm{fm}^{-3}$, $\mu$ (including rest energy) in MeV, and $P,\epsilon$ in $\mathrm{MeV\,fm}^{-3}$. With $F=\epsilon/n$ the energy per baryon, $d\epsilon=\mu\,dn$ and $\mu=F+P/n$ imply $dP=n\,d\mu$ and $dF=P\,dn/n^2$. Positive compressibility implies convex $P(\mu)$ on a smooth stable segment. For ordered knots let

$$
s_i=\frac{P_{i+1}-P_i}{\mu_{i+1}-\mu_i},\qquad
d_i=100\left(\frac{s_i}{s_{i-1}}-1\right).
$$

Each secant has units of number density. Convexity requires $s_i\ge s_{i-1}$ by the three-point inequality. R16 flags $1+d_i/100<1-10^{-12}$. Thus a flagged triple rules out convex interpolation through all three stored $(\mu,P)$ pairs. Passing this test alone cannot certify continuous stability, causality, composition, or boundary conditions.

The [R16 routine](../scripts/audit_r16_projection_cohort.py) regenerated its 447-row violation CSV in memory and temporary storage. Its SHA-256 was `a4947a82c069bc6eb23bca91f695323bdb08c5e6fef7abb5b3d05f845c308de1`, identical to the [published R16 digest](R16_NORMALIZED_TO_PROJECTED_AUDIT_20261110.md). Pressure increments in the new ledger come directly from the two frozen CSV families. No new solver tables were produced.

The [independent check](../scripts/verify_r18_localization.py) instead cross-multiplies the adjacent positive increments with the integer factors $10^{12}$ and $10^{12}-1$. It works on decimal tokens with 160 significant digits and an inexact-operation trap. It checks matched $nQ_1$ against $Q_3$ (the positive scale and additive offset in $\mu$ cancel), normalized $P$ against $\mu$, and projected $P$ against $\mu$. Across 109,776 cells and 109,542 triples the raw matched and normalized event keys agree exactly. The projected count is zero. Secant decreases of at least 1%, 5% and 10% occur in 125, 25 and 18 cases respectively. Both pressure increments remain positive.

## Mechanism map

**Correction to the [R17 handoff](R17_JOINT_Q_RECONSTRUCTION_PILOT_20261110.md).** The shared event lies at $n=0.000223213$ in all 234 tables. Of 213 additional events, **18 lie below** that density and **195 above** it. The latter comprise 72 inner-crust and 123 bridge events. All three knots of each event lie strictly in the indicated region. No event straddles a matching endpoint or lies in the retained core.

| Crust | Parent row | Central $n$ | Events | $d_i$ with parent $Q_3$ (%) | Matched $d_i$ (%) | Parent record |
|---|---:|---:|---:|---:|---:|---|
| GPPVA_TM1e | 37 | 0.000000827523 | 18 | −0.409099 | −0.926302 | Outer, $A=64,66,66$ at $Z=28$ |
| All 13 | 191 | 0.000223213 | 234 | +0.153124 | −0.070712 to −0.070655 | Outer, $A=124$, $Z=38$ throughout |
| GPPVA_FSU2R | 276 | 0.059999999 | 18 | −6.209181 | −3.751505 | Rod, rod, slab |
| GPPVA_FSU2H | 283 | 0.067000002 | 18 | −0.150375 | −3.637193 | Rod, rod, slab |
| GPPVA_TM1e | 285 | 0.069000013 | 18 | +1.438531 | −0.125682 | Rod throughout |
| GPPVA_TM1e | 290 | 0.074000001 | 18 | −19.940736 | −21.370914 | Rod, rod, slab |

Each parent triple recurs for three cores and six method labels. This gives **18 distinct crust triples** among 324 events. The 72 inner-crust triples counted with repetitions have phase index 7 throughout. The separate geometry field records a rod-to-slab change for 54 of them. See page 2 of the local [FSU2R](../eos_generator/eos_data/GPPVA_FSU2R/eos.pdf), [FSU2H](../eos_generator/eos_data/GPPVA_FSU2H/eos.pdf) and [TM1e](../eos_generator/eos_data/GPPVA_TM1e/eos.pdf) manuals. This association alone cannot identify the thermodynamic cause. An explicit geometry code 0 appears on 162 outer-crust events. The 90 SPG events have no such extra field.

### Crust control at fixed density and pressure

Let $M_c$ and $M_t$ be the parent and target neutron rest energies in MeV and $\delta=M_t-M_c$ the historical shift from the matching metadata. The [matcher](../eos_generator/compose_eos_pkg/compose_eos/matching.py) motivates the following comparison, using the archived shift for each table.

$$
P=n Q_1,\qquad
\mu_{\rm parent}=M_c(1+Q_3),\qquad
\mu_{\rm Euler}=M_c(1+Q_6)+\delta+Q_1 .
$$

The generator encodes $\mu_{\rm Euler}/M_t-1$ into the output $Q_3$. Decoding that value reproduces all three normalized $\mu$ values for each of the 324 events exactly in binary64. The parent $n$ and $P$ also agree at every one of these knots. The constant shift cancels in exact potential differences. The two formulas can still differ through $M_c(Q_6-Q_3)+Q_1$, whose variation matters in a small difference.

At fixed parent pressures, 252 decreases switch from positive to negative under this change of potential (rows 191 and 285). The other 72 already decrease with parent $Q_3$. The independent decimal sign test on the original parent files confirms this partition. The control does not determine which column best represents the microscopic calculation. An origin in rounding or a physical discontinuity remains unproven.

**Why row 37 appears for only one crust.** The original `eos.nb` and `eos.thermo` files give the same $n,Q_1,Q_6$ tokens (as decimal values) at rows 36–38 for all 13 crusts. Write $L,R$ for the adjacent forward differences. At fixed columns, equating the two Euler secants and solving for the parent rest energy gives

$
M_*=\frac{\Delta_L Q_1\,\Delta_R P-\Delta_R Q_1\,\Delta_L P}
{\Delta_L P\,\Delta_R Q_6-\Delta_R P\,\Delta_L Q_6}
=938.8278317813\ {\rm MeV}.
$

Evaluating the differences with 60-digit decimal arithmetic yields $d_i=-0.926302\%$ at 938 MeV (TM1e), $+0.080695\%$ at 938.9 MeV (five crusts), and $+0.192495\%$ at 939 MeV (seven crusts). This is sensitivity to the coefficient of the fixed dimensionless $Q_6$ column. Varying a constant additive energy offset alone cannot produce this result.

### Historical smooth bridge

Each label contributes 54 crust events. The historical `maxwell` label has 177 total because it also contributes all 123 bridge events, 71 from 13 BBB_BHF2 tables and 52 from nine RG_SLY4 tables. None occur inside GM_GM1 bridges. All 39 such tables declare `smooth_near_pressure_plateau_no_phase_jump` and `is_exact_maxwell=false`. These data cannot test a sharp Maxwell interface.

The [diagnostic replay](../scripts/r18_bridge_replay.py) uses v3.2 endpoint metadata and the retained piecewise Hermite formula in the v3.3 Python reference. Numerical agreement provides evidence for this mechanism without establishing the identity of the original executable. Write $D=\ln(n_2/n_1)$ and $u=\ln(n/n_1)/D$. The cubic pieces meet at $u=0.22,0.78$. Thus

$$
F(u)-F_1=D\int_0^u\frac{P(t)}{n_1 e^{Dt}}\,dt,\qquad
\mu(u)=F(u)+\frac{P(u)}{n_1 e^{Du}}.
$$

A 64-point Gauss–Legendre rule (GL64) controls the global pressure fit through $F_2-F_1$. GL16 computes the primitive at the 40 internal knots. A single panel can cross a change of cubic coefficients. Each experiment keeps both stored endpoints and the log-density grid fixed. Splitting means using the same order on each piece.

| GL64 fit | GL16 primitive | Internal decreases |
|---|---|---:|
| Single panel | Single panel | 123 |
| Split | Single panel | 123 |
| Single panel | Split | 0 |
| Split | Split | 0 |

The single-panel replay matches all stored locations with maximum absolute knot differences $2.33\times10^{-14}$ in pressure and $4.55\times10^{-13}$ in potential (rounded up). At fixed fitted pressure, splitting GL16 alone removes every internal decrease. The maximum endpoint closure defect measured with split GL64 remains $1.27051\times10^{-4}$ MeV for the original fit. Splitting the fit too reduces it to $5.33\times10^{-15}$ MeV.

An independent reference for each polynomial piece is

$$
A(u)=-\frac{e^{-Du}}{n_1}
\left(P+\frac{P'}{D}+\frac{P''}{D^2}+\frac{P'''}{D^3}\right).
$$

Differentiation cancels all derivative terms since $P^{(4)}=0$ within the piece. The reference sums endpoint differences using the fitted binary64 coefficients, evaluated at 80 and 60 decimal digits (agreement within $10^{-43}$ MeV). Across 1,560 interior values at fixed original fit, the largest absolute GL16 primitive error is $7.91204\times10^{-3}$ MeV on one panel and $1.50\times10^{-15}$ MeV with splitting. This isolates a quadrature effect in the replay. The experiment leaves the frozen inputs and production generator unchanged.

### Size of the projection changes

For each event take both incident intervals and evaluate $100|\Delta P_{\rm projected}/\Delta P_{\rm normalized}-1|$ using the ledger increments. These descriptive counts include shared intervals twice when both ends are flagged. They do not represent independent measurements or errors relative to a physical truth.

| Ledger mechanism | Interval occurrences | Median (%) | Maximum (%) |
|---|---:|---:|---:|
| `euler_sign_flip` | 504 | 0.1763 | 3.2332 |
| `also_in_parent_q3` | 144 | 2.6465 | 33.2081 |
| `smooth_bridge_quadrature` | 246 | 1.8780 | 9.2947 |

## Identity and missing data

The base checkout was `72a32aff5ec24a1edde10460e5144e4a37b60fdd`. The [historical summary](https://github.com/cosmosapjw-quantum/NS_Cowling/blob/858c5d5639e0140e53c6f27b6e504eb261c05b01/oscillation_release_v1/data/spectrum_summary_234.csv) binds 234 normalized and 234 projected files by SHA-256. Each row also binds the matching metadata and four matched CompOSE files. The audit sorts by name and hashes the compact, key-sorted JSON array of these tuples. The optional history check verifies the original summary bytes and recomputes this pin directly. The normal path checks the pin using the current files and [preparation manifest](../data/prepared_eos_manifest.json), so it works in a shallow checkout.

| Layer | What the join establishes |
|---|---|
| `eos_generator/eos_data/<crust>` | Local supplier copies. The 13 sets of density and thermo bytes agree with the corresponding normalized parent inputs. Separate hashes cover the original composition files and PDF manuals. |
| `eos_generator/eos_data_normalized/<model>` | Every crust and core file listed in the historical matching metadata matches its own hash. Original and normalized composition files have separate identities. Only the phase, $A$ and $Z$ are equated in the crust comparison. |
| `eos_generator/provenance/matched_eos_all_combinations_v3_2.zip` | Pinned archive. Join `matched_eos_v3_2/<eos_id>/MATCHING_METADATA.json` and `eos.*` by hash and indices. The archive digest also binds optional `eos.compo`. A similarly named table in another cohort is insufficient. |
| `data/eos_original_normalized` | Exact R16 normalized source bytes. At every row, temperature, density and charge labels, all seven $Q$ values and the conversions to $n,P,\mu,\epsilon$ were checked against the matched files. |
| `data/eos_cowling_adapter_v1` | Exact R16 projected bytes. Compare pressure increments at the same $\mu$ and indices. No equality of projected and original densities is assumed. Minimal-repair candidates are outside this audit. |

All 78 RG_SLY4 tables have matched composition (160 events). The other 156 tables have none (287 events). Missing matched fields remain empty even when the corresponding crust supplier provides composition. Bridge events have no single parent-crust triple. Their evidence consists of matched rows, bridge metadata and the numerical replay. No fresh download or identity claim about unarchived upstream releases is involved.

### Reading the ledger

- The unique key is `(eos_id, center_index)`, with a zero-based center. `source_row` and `source_row_high` are the one-based endpoints of R16's right interval. The left interval begins one row earlier. `n_mid_fm3` and `density_bin` refer to the geometric mean on the right interval. `offset_from_left` is relative to the left matching endpoint.
- The triplet separator is `|` in left, center, right order. `i_t,i_nb,i_yq` refer to the matched center. Parent labels have their own prefix. The composition row hashes cover the center line without its line terminator. The matched phase code 0 is a value. A blank means absent.
- Both `dp_*` and `projected_dp_*` are successive pressure increments in $\mathrm{MeV\,fm}^{-3}$. `change_pct` refers to the **normalized secants**. `parent_q3_change_pct` is the fixed-pressure crust control. `tables.json` supplies file-level provenance and transition endpoints by `eos_id`, with the parent hash maps keyed by model.
- The independent verifier checks event identity, source and parent indices, matched phase and composition links, parent phase and geometry, parent-$Q_3$ signs and pressure increments. The quadrature attribution is tested by the separate spline replay and analytic integral comparison.

## Reproduction

From the repository root with the `integration` dependencies installed, use a new output path. Omit `--check-history` only if the historical Git object is unavailable.

```bash
python scripts/audit_r18_localization.py --check-history --output build/r18-fresh
python scripts/verify_r18_localization.py data/r18_localization/events.csv
python -m pytest -q python_frontend/tests/test_r1[5-8]_*.py
```

The archived run used Python 3.12.3, NumPy 2.4.2, SciPy 1.17.0 and one numerical thread. A second run with Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0 gave byte-identical `events.csv` and `tables.json` and identical offset lists for every variant in all 39 cases. The floating residuals differ in the last digits across environments (largest absolute difference $1.14\times10^{-13}$ MeV). Regression tests use exact comparison for the ledger, identities and offsets, and an absolute tolerance of $2\times10^{-12}$ in the stated units for replay residuals.

**Decision.** R18 closes the localization question. The mechanism map gives distinct controls for potential reconstruction and quadrature. Neither the parent-$Q_3$ control nor the split-panel replay has been qualified for physical propagation. A comparison of source fidelity and whole-cell admissibility remains necessary before changing production inputs. No new TOV sequence, mode spectrum or claim about a physical surface follows.
