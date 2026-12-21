# Bounded peak, phase identification and stellar response

## Scope and decision

The starting point is [the December 12 matching study](CAUSAL_MOMENT_MATCHING.md) at `fd37d4ec620fa1cc1bdc8cf88ceceb400888844e`. The continuation addresses its three open physical questions. The evidence applies to cold one-charge barotropes in the stated units. The historical release, mode identification and redistribution decisions are independent.

| Question | Result | Evidence and limits |
|---|---|---|
| Can the peak of the squared sound speed be minimized at fixed endpoints? | Sharp infimum and all attainment cases proved. The opt-in native construction targets a relative gap of at most 1%. | [Theorem](MATCHING_PEAK_THEOREM.md), [precision controls](../../data/capped_moment_20261221/oracle.json). Multiple optimizers and unattainable bounds both occur. |
| Is a physical transition density identifiable? | The endpoint inverse problem is non-identifiable. Five unified provider models yield grid brackets when their phase geometry is supplied. | [Two counterexamples](MATCHING_PEAK_THEOREM.md#identifiability-of-the-physical-transition), [provider rows](../../data/capped_moment_20261221/physical_transition.json). No model-independent transition value follows. |
| What changes in stellar calculations? | A paired calculation at fixed mass, joins and surface convention measures changes in radius, Love number, tidal deformability and quadrupolar Cowling frequency. | [Stellar results](../../data/capped_moment_20261221/stars.json). These measure changes between prescriptions in a finite table. Absolute model bias needs a physical reference. |

## Computing the bounded bridge

With $s=c_s^2/c^2=dP/d\epsilon$, define $S_*$ by the sharp work bound in the theorem. All powers are of dimensionless chemical-potential ratios. The algorithm brackets the infimum starting with the larger endpoint speed and the log-density constraint. It bisects the pressure inequalities in binary128 for at most 112 iterations, including a relative bracket check. For the native construction use

$$
S=\min(1.01 S_*,(1+S_*)/2),\qquad a=1/S,\qquad q=n(\mu/\mu_1)^{-a}.
$$

The 1% objective is an engineering choice for a finite precision export. It has no statistical or microscopic interpretation. Positive rates in the transformed measure give $s<S$. On the analytic bridge the exact excess is bounded by $0\leq \max s-S_*\leq 0.01S_*$. In finite arithmetic the result is subject to documented precision guards, sampling of the exported representation, and pointwise tests below. The construction does not claim a formal interval arithmetic certificate.

The public API keeps `quintic_P` as the default. Use `method="capped_moment"` with the same arguments as `causal_moment`. The historical coordinate for `causal_moment` must not be used to decode the transformed rate.

```python
from compose_eos import match_crust_core

table, report = match_crust_core(
    crust, core, method="capped_moment", n_bridge=160,
    density_window_fm3=(0.04, 0.12), require_causal_cells=True,
    drop_composition=True,
)
if report["diagnostic_only"]:
    raise ValueError(report["consistency"]["overall"])
shape = report["native_report"]["moment_profile"]
print(report["i1"], report["i2"], shape["peak_floor"], shape["peak_cap"])
```

The window shown here reproduces a sensitivity experiment. It must be justified independently for a new application. The example explicitly drops abundances. The resulting EOS cannot by itself supply composition-sensitive reaction rates. The cap is local to the analytic bridge. Neither the original source segments nor an arbitrary downstream interpolator inherit it.

The CLI reports the exponent, lower bound, chosen cap and conservative speed enclosure. The Python layer rechecks endpoint thermodynamics and speeds, work, rate moments, bisection result, selected rows, phase transport and audit sizes. Four adversarial receipts previously passed despite an absolute pressure shift, inconsistent endpoint energy, an impossible sampled speed range or a nonfinite first-law residual. The [regression tests](../../python_frontend/tests/test_capped_moment.py) exercise each failure. Exact controls cover a unique constant optimizer, nonattainment at missing endpoint derivatives or a saturated work inequality, and infinitely many optimal shapes. A separate 70-digit replay uses direct powers and a truncated-power primitive, independent SciPy endpoint slopes and CompOSE write/read on four cases at 8, 20, 40, 80 and 160 interior rows. Maximum relative discrepancies are $7.98\times10^{-13}$ in density and $4.88\times10^{-14}$ in pressure. The exact-work control explicitly includes the upper endpoint factor $n_2\mu_2$.

## Fixed-endpoint public comparison

Every available public pair in the pinned full-view catalog is attempted once per domain. The original December 12 ledgers are the comparator. Recovery by changing the joining rows is tracked separately. The coded extremum calculation solves the quadratic on each piece, includes the endpoints and checks against 63 additional interior points. The archived ratio `peak_ratio` is $\max s/S_*$. The paired factor is $\max s_{\rm capped}/\max s_{\rm previous}$. A relative tolerance of $10^{-8}$ separates ties. Different domains contain overlapping sources.

| Quantity | [Unrestricted](../../data/capped_moment_20261221/unrestricted/summary.json) | [Both joins in 0.04–0.12 fm⁻³](../../data/capped_moment_20261221/restricted/summary.json) |
|---|---:|---:|
| Attempts | 2,139 | 2,139 |
| Rejected before search | 483 | 483 |
| Search exhausted | 138 | 443 |
| Constructed | 1,518 | 1,213 |
| Consistency verifier passed | 1,496 | 1,213 |
| Verifier and all cell tests passed | 476 | 387 |
| Also one retained phase label per side | 272 | 254 |
| Largest peak / infimum | 1.009938 | 1.007612 |
| Identical endpoints in both methods | 1,503 | 1,192 |
| Lower / tied / higher peak | 1,403 / 100 / 0 | 1,150 / 42 / 0 |
| Median peak factor | 0.536210 | 0.542745 |
| Same endpoints and both fully checked | 473 | 386 |
| Lower / tied / higher in that subset | 431 / 42 / 0 | 375 / 11 / 0 |
| Median factor in that subset | 0.535635 | 0.542550 |

The counts of fully checked pairs did not rise. The observed improvement concerns the internal peak at matched endpoints. A source rejection is preserved as such. Failure to find a window on the given discrete grid is a statement about the implementation and sources. Neither outcome is a measurement of a nuclear phase.

## Provider-identified transition brackets

The cold, beta-equilibrated XMLSLZ tables include the provider's geometry variable $d$ in the thermodynamic auxiliary columns. The [provider check](../../scripts/check_physical_transition.py) compares it against the composition phase, charge and mass numbers, and the droplet and cell radii on all 5,390 rows. It requires positive cluster entries before the change to $d=0$, zero entries for uniform matter and no re-entry. The data sheets define the interpretation. A generic CompOSE phase number from another source has no such implication.

| Model | Last nonuniform row, one-based | Last nonuniform $n$ | First uniform $n$ | Published grid midpoint |
|---|---:|---:|---:|---:|
| NL3 | 106 | 0.056 | 0.058 | 0.057 |
| PK1 | 108 | 0.060 | 0.062 | 0.061 |
| TM1 | 108 | 0.060 | 0.062 | 0.061 |
| PKDD | 110 | 0.064 | 0.066 | 0.065 |
| DDME-X | 116 | 0.076 | 0.078 | 0.077 |

Densities are in fm$^{-3}$. Assuming one switch between the two consecutive rows, every midpoint agrees with [Xia et al., Table III](https://arxiv.org/pdf/2208.12893#page=6). This checks transcription and interpretation against the same model family. The grid spacing of 0.002 fm$^{-3}$ is a resolution, not a statistical uncertainty. Pressures and chemical potentials at the two rows differ. Neither endpoint pair certifies a common-pressure Maxwell root. PKDD is a raw provider case only. No excluded numerical core was reintroduced into the catalog.

## Observable propagation and numerical controls

[The stellar replay](../../scripts/compare_matching_stars.py) uses all three prespecified public pairs at $1.4 M_\odot$. Each has one label per retained side, fully resolved cells and a separate verifier pass. Both methods must select the original December 12 indices and maintain identical profile parameters across their own grids. The solver input goes through a CompOSE round trip. For each pair and method, runs use 40, 80 and 160 interior rows, a tighter integration at 160, and the tighter settings at a raised surface pressure. Both solvers close their own target mass. The Cowling calculation checks the matched, nodeless $\ell=2$ solution on both stored shots and uses $\Delta P=0$ at the cutoff. The background and Love response use the native layered TOV solver with the smooth table. The stellar interpolators differ, so their radii are tracked separately.

### Units

The older layered TOV routine converts MeV fm$^{-3}$ to km$^{-2}$ with $\kappa_0=1.3243117038949245\times10^{-6}$. With $c=299792458$ m/s, $G=6.67430\times10^{-11}$ in SI and $1$ MeV fm$^{-3}=1.602176634\times10^{32}$ Pa, $\kappa=10^6G(1.602176634\times10^{32})/c^4=1.3238333135663825\times10^{-6}$. Leaving the conventions mixed would affect a comparison at fixed mass.

At fixed tabulated central pressure and pressure coordinate, $r^2\mapsto r^2\kappa_0/\kappa$ leaves $m_{\rm geom}/r$ and the tidal logarithmic derivative invariant. Both geometric mass and radius scale by $\lambda=\sqrt{\kappa_0/\kappa}=1.0001806674272238$. The replay requests $1.4(GM_\odot/c^2)_{\rm km}/(1.47662504\lambda)=1.399747109442281$ in native solar units before solving, then rescales the radius once. It checks compactness and $\Lambda=2k_2/(3C^5)$. The SI Cowling solver uses $GM_\odot=1.3271244\times10^{20}$ m$^3$ s$^{-2}$ directly. The historical TOV kernel and its raw receipts are preserved.

### Paired changes

Changes below are capped minus original, with the tighter integration and 160 interior points. The listed radius is the rescaled TOV radius. The last column measures the absolute change of the frequency difference when the bridge is refined from 80 to 160 at the standard integration settings.

| Crust / core | $n_1,n_2$ in fm$^{-3}$ | $\Delta R$ (m) | $\Delta\Lambda$ | $\Delta f$ (Hz) | Frequency refinement (Hz) |
|---|---|---:|---:|---:|---:|
| GPPVA_FSU2 / GM_GM1 | 0.054000, 0.108293 | +0.70525 | +1.84607 | −1.65578 | 0.002438 |
| SPG_M1 / RG_SLY4 | 0.076539, 0.115352 | +0.004717 | +0.003831 | −0.019187 | 0.00000495 |
| GPPVA_FSU2 / GPPVA_FSU2 | 0.054000, 0.059913 | +0.001105 | +0.002150 | −0.002179 | 0.0000219 |

The largest 80-to-160 change in the radius difference was 0.01593 m. Tightening integration at fixed resolution changed each frequency difference by less than $2\times10^{-8}$ Hz. These are sensitivity diagnostics. They cannot replace an error estimate against a complete reference star. The retained low-density cutoffs are 0.003 fm$^{-3}$ for FSU2 and about 0.00023317 fm$^{-3}$ for SPG_M1. Shifting the cutoff to the first retained density at least 1.5 times the original changed the first pair's $\Delta\Lambda$ by about −0.0401. The models have no extension to vacuum or finite-surface density-jump correction. The f-mode uses relativistic Cowling. Results provide no full-GR oscillation error estimate.

### Failure preserved and repaired

At the raised SPG_M1 cutoff (original index 9, zero-based), the composed pressure was $9.068763602058643\times10^{28}$ Pa. The binary64 log round trip returned a value 35 representable steps below the first input pressure on the tested host. The strict domain guard rejected that query. The [native cell integrator](../../oscillation_source/solutions/src/modes/ns_cell_shooting.f90) now uses the original endpoint values at local coordinates 0 and 1. It bounds the interpolation roundoff of valid interior coordinates to their own cell, rejects invalid coordinates and propagates a terminal lookup failure. The domain guard of the tabulated EOS is unchanged. A dedicated regression repeats that mass and mode solve. The final run includes all 30 configurations.

## Reproduction

From the repository root use a fresh directory and the integration dependencies. The [validation record](../../data/capped_moment_20261221/validation.json) pins the checkout, source hashes, native artifacts, versions, targeted test list, input staging and evidence hashes. The December 12 catalogs and ledgers are read directly. The comparisons use [Fortin et al.](https://arxiv.org/abs/1604.01944) for the underlying cold thermodynamic constraints and [Canullán-Pascual et al.](https://arxiv.org/abs/2502.02373) for context on non-radial oscillations. The peak theorem and numerical comparisons here concern this repository's own construction.

```bash
set -euo pipefail
export PYTHONPATH=python_frontend:.:scripts:python_frontend/tests/full_gr
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
OUT=$(mktemp -d)
python scripts/check_physical_transition.py --output "$OUT/physical_transition.json"
python scripts/verify_capped_profiles.py --output "$OUT/oracle.json"
python scripts/check_capped_moment.py --output "$OUT/pairs" --workers 6
python scripts/compare_matching_stars.py --output "$OUT/stellar"
```

For three historical end-to-end tests only, stage the checked-in APR_APR and BBB_BHF2 raw inputs under `inputs/raw_compose` in an isolated checkout. The test receipt records the exact source files. Never substitute a different EOS to obtain a pass.
