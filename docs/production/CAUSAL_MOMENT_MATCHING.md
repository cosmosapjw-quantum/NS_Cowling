# Cold crust–core matching with two integral constraints

## R1–R3. Question, evidence and assumptions

**R1.** Given two cold single-charge barotropes with compatible composition conventions, can a smooth interpolating interval match $(n,P,\mu,s)$ on both retained sides, satisfy the first law and remain strictly subluminal everywhere? Can the retained rows support the same claim? Treat these as separate questions.

**R2.** [Fortin et al. (2016), Eqs. 12–17](https://arxiv.org/pdf/1604.01944) give the thermodynamic and causal endpoint constraints. [Canullán-Pascual et al.](https://arxiv.org/abs/2502.02373) discuss a different construction with a density jump and constant sound speed. The [R18 control](../R18_SOURCE_MATCHING_LOCALIZATION_20261212.md) isolates a historical unsplit quadrature error. Native `compose_eos_matching.f90` at `287141e2` already integrates the Hermite pressure spline piecewise. Its source-retention checks cover ordering and pressure-energy slopes, while its causal integral constraint is applied to the bridge span.

**R3.** Use $T=0$, one effective chemical potential including rest energy, $n$ in fm$^{-3}$, $P,\epsilon$ in MeV fm$^{-3}$ and $F=\epsilon/n,\mu$ in MeV. Use each source's own CompOSE normalization. The constructor uses $\mu=F+P/n$ and restores the `Il=0` charge term on output as in the [API contract](../FORTRAN_EOS_CRUST_CORE_MATCHING_V1.md). No mass offset, cross-phase derivative, reconstructed abundance or two-charge Gibbs EOS is assumed. The target sound speeds $s_i=c_{s,i}^2/c^2$ are one-sided source estimates, not independent microscopic measurements.

## R4–R5. Construction and proof

**R4.** A pressure spline with a first-law quadrature, a free-energy polynomial and a density spline in $\mu$ all require separate shape checks. A constant sound speed can require a jump. Instead integrate the monotone ratio $q=n/\mu$ in an axis that turns the pressure integral into a mean. This $q$ differs from CompOSE $Q_1$.

**R5.** For $dP=n\,d\mu$ and $d\epsilon=\mu\,dn$, set
$$
L=(\mu_2-\mu_1)(\mu_2+\mu_1)/2,\quad
u=(\mu^2-\mu_1^2)/(2L),\quad q_i=n_i/\mu_i,\quad D=q_2-q_1.
$$
Then $dP/du=Lq$ and $s=q/(q+\mu^2 q'/L)$, with primes in $u$. For $\mu_2>\mu_1>0$, $q_2>q_1>0$, strict causal area $0<f=(\Delta P/L-q_1)/D<1$ and $0<s_i<1$, write $q=q_1+D y$, $g=y'$. It suffices to construct continuous positive $g$ with
$$
g(0)=l=r_1,\quad g(1)=r=r_2,\quad r_i=\frac{Lq_i(1-s_i)}{D\mu_i^2 s_i},\quad
\int_0^1 g=1,\qquad \int_0^1 (1-u)g(u)\,du=f .
$$
The weighted integral follows by exchanging the order of integration in $\int y$. Define $y(0)=Y(0)=0,\ Y'=y$. The physical reconstruction is
$$
\mu=\sqrt{\mu_1^2+2Lu},\quad n=\mu q,\quad P=P_1+L(q_1u+D Y),\quad
F=\mu-P/n,\quad \epsilon=\mu n-P .
$$
The two integrals enforce $n_2,P_2$ and hence $F_2$. The endpoint slopes enforce $s_1,s_2$. Positivity gives $0<s<1$ and $d\epsilon/d\mu>0$. Also $dF=P\,dn/n^2$, so positive $P_1,F_1$ suffice. The pressure is $C^2$ inside the bridge. Endpoint smoothness is relative to the supplied derivatives.

1. **Three equal pieces.** Linear interpolation of $g$ at thirds has the two required integrals when its inner ordinates are $(-18+54f-5l+2r)/6$ and $(36-54f+2l-5r)/6$. Use this branch only for safely positive ordinates.
2. **Adaptive positive profile.** Put $m=\min(f,1-f)$, $b=m$, $h=m/[4(1+l+r)]$. Start from floor $b$ with two linear ramps of width $h$ reaching $l,r$ at the endpoints. Their signed excess areas are $a_L=h(l-b)/2$, $a_R=h(r-b)/2$. The base area $A=b+a_L+a_R\le9m/8$ and weighted moment $J=b/2+a_L(1-h/3)+a_R h/3$ leave mass $B=1-A$. Add a triangular tent of area $B$ centered at $z=1-(f-J)/B$, half-width $w=\min(z,1-z)-h$ in the outer thirds ($z\le1/3$ or $z\ge2/3$) and $0.9[\min(z,1-z)-h]$ otherwise and height $B/w$. Its moment is $B(1-z)$. The positive base has $0<A\le9m/8<1$. Both $J$ and $A-J$ are bounded above by $m/2+h(l+r)/2\le5m/8$, so both $z$ and $1-z$ are at least $3m/8>h$. The tent meets at most one ramp at a shared knot and $g\ge\min(b,l,r)>0$. In the central third the reduced width prevents a vanishing gap near $z=1/2$. The branch boundaries can change the profile discontinuously as input data change. This is a deterministic shape choice. Neither the formula nor the two moments imply microscopic uniqueness.

## R6–R10. Checks, limits and computational contract

**R6.** For $D=0$ only the luminal constant-$q$ limit is possible under non-strict causality. With $D>0$ an endpoint mean on the boundary would require an instantaneous change. These cases are outside this strict smooth family. Physical first-order transitions remain separate. Sampling cannot prove the sign of the continuous margin. For example with $n=.05\exp(.2t)$, $P=.1+9.995t+2t^2$ and $\epsilon(0)=49.8750006$, integrate $\epsilon'=.2(\epsilon+P)$. All 401 uniform samples give $s<1$ but $s(.00125)>1.00000011$.

**R7.** Independent symbolic integration of the equal-thirds profile and tent moments recovers the coefficients above. Exact rational checks span six means and five slopes per end, including very narrow ramps. Numerical conditioning must be checked separately.

**R8.** The theorem is a sufficient construction for specified endpoints. It provides neither a unique transition density nor a blanket certificate for source data, pressure interpolants selected downstream, or stellar observables. A strong check on *any* retained cell follows from $q$ nondecreasing, which requires $Lq_1\le\Delta P\le Lq_2$. Positivity and $\Delta P/\Delta\epsilon\le1$ alone do not enforce it.

**R9.** Over any partial linear piece of length $t$ with rates $g_a,g_b$, propagate $Y\gets Y+t y+t^2(2g_a+g_b)/6$ then $y\gets y+t(g_a+g_b)/2$. Use extended precision for near-cancelling moments. Pin every structural breakpoint in the exported grid. Bounds on $s$ follow by replacing $\mu^2,g,q$ in $1/(1+\mu^2Dg/(Lq))$ by their independent extrema. Such enclosures can be conservative.

**R10.** Freeze the two branches and deterministic search policy for implementation. Require analytic integral closure, a resolved binary64 export, independent checks of endpoint sound speeds, and an explicit retained-cell disposition. Keep the existing default and jump methods. Compare against native baselines on identical sources, with failure rows preserved.

## C1–C10. Implementation and experiments

| Stage | Executed check or change | Disposition |
|---|---|---|
| C1 | Freeze the baseline at `287141e2`. Identify the production constructor, phase stencils, mass normalization and C1–C11 verifier. | Keep the sharp transition solver and the default method. |
| C2 | Exercise the new method, charge term, proof data, retained violations and old methods before implementation. | 13 initial failures. An exception-signature test alone could not establish support. |
| C3 | Build the positive rate in [native Fortran](../../fortran_eos/src/compose_eos_matching.f90) and integrate each piece in binary128. | Reject unresolved spans, slopes, moments or enclosures. |
| C4 | Add dispatch, phase-only assembly, grid allocation and join checks. | Each rate knot is exported. Extra cells go to the largest ratio of $(\Delta u+\Delta y)$ to the current cell count. |
| C5 | Apply the independent necessary pressure-area check to all encoded cells. | Count violations, unresolved intervals and the first affected row separately by region. |
| C6 | Carry the profile, search counts and cell disposition through [native CLI](../../fortran_eos/app/compose_eos_fortran.f90) and [Python](../../python_frontend/compose_eos/api.py). | Check the integral and endpoint constraints again when decoding. |
| C7 | Compare the recurrence with rational algebra, a truncated-power antiderivative in 70-digit Decimal and SciPy endpoint slopes. | 150 rational profiles and three cases at five resolutions in [oracle.json](../../data/causal_moment_20261212/oracle.json). |
| C8 | Exercise six smooth methods on all public, available, full selected source views. | Preserve pre-search and search failures, the chosen joins, verification result and output hashes. |
| C9 | Challenge profile decoding, physical scope, branch selection and narrow segments. | Three revisions below. Retain the rejected cases as regression inputs. |
| C10 | Repeat the campaigns and regression tests, compute within-piece extrema and round-trip the fully resolved and verifier-passing moment tables. | [Validation record](../../data/causal_moment_20261212/validation.json) and [paired counts](../../data/causal_moment_20261212/paired.json). |

### Numerical admission and usage

The integration coordinate and rates are dimensionless. $L$ has units MeV$^2$, $Lq$ has units of pressure. The strict work and separation tests use a scale of $128\,\epsilon_{64}$, including the width test on each piece scaled by $\Delta\mu/\mu_2$. The equal-thirds branch requires both inner ordinates above this guard. The exact-rational oracle exercises positivity in exact arithmetic. In the native recurrence both moment residuals must be at most $10^{-23}$ in binary128. The conservative speed bounds are padded by one binary64 neighbor. The separate 401-point diagnostic is sampled. CompOSE exports retain numeric knots and phase labels. Save the native receipt too when an exact description of the fitted shape is needed.

The cell check first reconstructs $P=n Q_1$ and $\mu=(1+Q_3)m_n$ plus $Y_q Q_4 m_n$ when `Il=0`, using the header rest energy $m_n$. The audit forms differences in binary128. For example it uses $e_\mu=16\epsilon_{64}\max(m_n,\mu,|Y_q\mu_q|)$ on each charged row and propagates those scales to the work margins. These are numerical guards, not estimates of provider uncertainty. A resolved result requires strict ordering and interior pressure area beyond the guards. Near-equalities are unresolved. A declared valid CSS coexistence pair is excluded from the continuous test. No phase label is silently treated as a physical transition.

```python
from compose_eos import match_crust_core

# Illustrative density prior. Supply justified bounds for each physical study.
table, info = match_crust_core(
    crust, core, method="causal_moment", n_bridge=40,
    density_window_fm3=(0.04, 0.12), require_causal_cells=True,
    drop_composition=True,  # explicit consent to discard abundances
)
if info["diagnostic_only"]:
    raise ValueError(info["consistency"]["overall"])
profile = info["native_report"]["moment_profile"]
```

Omitting the window preserves the historical preference and fallback order. No empirical bound is selected automatically. If no candidate qualifies, the Python API raises an exception. The strict cell veto is separate from the consistency result. Source support, the validity of the one-sided derivative estimates, the allowed transition region and downstream phase treatment remain study-specific. CLI usage and failure semantics are in the [matching contract](../FORTRAN_EOS_CRUST_CORE_MATCHING_V1.md).

### Adversarial review and three corrections

1. **Shape and decoding** (`85838953` → `b63a7933`). The first profile left narrow constant-rate segments and overly stiff flanks. Five unrestricted tables had unresolved bridge cells. The larger baseline, coincident knots in the outer thirds and grid allocation above removed this failure on the five test cases. The ratio of the largest breakpoint $s$ to the larger endpoint $s$ fell from 6.42 to 2.03 on GPPVA_FSU2 / GM_GM1. Compare [the earlier profile](../../data/causal_moment_20261212/prior_oracle.json) with the final one. This pair informed tuning and is a control, not independent evidence of generalization. Tests also exposed accepted missing or negative profile data. The decoder now checks profile length, order, positivity, integrals, endpoint speeds, bounds and region counts.
2. **Window support** (`d6d8b01c`). Numerical admissibility allowed a fallback crust endpoint at $1.20158\times10^{-10}$ fm$^{-3}$. Optional closed bounds now apply to both passes. The second campaign uses $[0.04,0.12]$ fm$^{-3}$ as a sensitivity experiment chosen after seeing the unrestricted result. It carries no inference of a physical transition density.
3. **Finite export** (`24b7afb4`). Four more first choices in the restricted campaign had unresolved encoded cells. The matcher now tries the next candidate using the same packing, charge correction and guard as the final assembly. All four recovered inside the window. All nine failure cases passed bridge checks at 8, 20, 40, 80 and 160 interior rows with fixed final endpoint indices for each pair. The [paired failure record](../../data/causal_moment_20261212/corrections.json) labels the initial binary as 1 and the window-only revision as 3. Final is binary 4. An unresolved retained chain still cannot be certified by a bridge retry.

Stop after revision 3. All exposed implementation failures have regression checks, the nine controls recovered without relaxing tolerances and the final campaigns contain zero post-selection moment export failures. Finite-grid exhaustion and source rejections remain explicit. This stopping rule concerns the tested engineering contract. It does not establish that the interpolating family is optimal. Resolution convergence requires unchanged indices **and** shape. For the three oracle cases these are held fixed over all five grids. The two normalized sampling errors (midpoint linear interpolation and absolute trapezoid pressure work) each drop by more than a factor of ten from 8 to 160. The analytic conformal control uses $n=K\mu^3$, $P=K\mu^4/4$, $s=1/3$. Both real-source oracle pairs remain diagnostic at the whole-table level.

### Public pair comparison

The [frozen catalog](../../data/eos_matching_reaudit_20261123/SOURCE_CATALOG_EXPANDED.json) provides 69 public crust and 31 public core entries. Each method sees the same 2,139 source pairs with 40 interior points. The two runs comprise 25,668 attempts. Full selected inputs are used without phase cropping or private data. The units of replication are catalog pairs. Provider variants can be related. Do not treat the entries as independent astrophysical draws or combine the two runs as distinct sources.

| Continuous method | Unrestricted built | Verified + resolved | Restricted built | Verified + resolved | Restricted, also one label per retained side |
|---|---:|---:|---:|---:|---:|
| causal_moment | 1,518 | 476 | 1,213 | 387 | 254 |
| quintic_P | 1,518 | 476 | 1,196 | 381 | 248 |
| cubic_P | 1,518 | 476 | 1,187 | 381 | 248 |
| quintic_F | 1,518 | 476 | 1,071 | 327 | 200 |
| cubic_F | 1,518 | 476 | 1,039 | 312 | 186 |
| first_law_constrained_hermite_pressure_bridge | 1,467 | 474 | 1,092 | 328 | 200 |

The [unrestricted](../../data/causal_moment_20261212/unrestricted/summary.json) and [restricted](../../data/causal_moment_20261212/restricted/summary.json) event ledgers preserve individual failure messages and output identities. All six methods encounter 483 pre-search rejections per run. For the moment method 138 and 443 respectively exhaust the grid. Its largest reported endpoint first-law residual is $7.92\times10^{-14}$ rounded up. There are no violations or unresolved cells in any constructed bridge in either run. The 22 unrestricted moment failures at verification are C11 failures. The 902 crust and 345 core tables with pressure-area violations can overlap. In the restricted run all 1,213 constructed moment tables pass the native verifier, yet 694 have crust and 310 have core cell violations. Passing the verifier alone is insufficient.

Relative to `quintic_P`, the unrestricted verified and resolved pair sets coincide. In the restricted run the new method adds six such pairs and loses none. Of 1,196 pairs constructed by both, only 973 have the same endpoints. Counts therefore compare **search plus construction**. They cannot assign the difference to interpolation at fixed endpoints. One retained phase label per side is a stricter reporting subset, still insufficient to establish equilibrium. A dominant phase ID, a successful file round trip, or local causal feasibility cannot supply missing microscopic information.

[Unrestricted](../../data/causal_moment_20261212/unrestricted/replay.json) and [restricted](../../data/causal_moment_20261212/restricted/replay.json) replays use the public Python API with the strict cell option. All 476 and 387 qualifying moment tables, respectively, passed CompOSE write/read, numeric equality of density, Q1–Q7, phase labels and selected physical metadata, repeated native verification and an independent pressure-area test over 176,448 and 155,103 cells. Output files have separate byte hashes. Equal numeric values across formats do not imply equal bytes.

### How much stiffness is required?

For a putative peak limit $S$ on $s$, $d\ln n/d\ln\mu=1/s\ge1/S$. Integrating from each end bounds the density between $n_1(\mu/\mu_1)^{1/S}$ and $n_2(\mu/\mu_2)^{1/S}$. With $\ell=\ln(\mu_2/\mu_1)$ and $r=1+1/S$ this requires
$$
S\ge\max(s_1,s_2,\ell/\ln(n_2/n_1)),\qquad
n_1\mu_1\frac{\exp(r\ell)-1}{r}\le\Delta P\le n_2\mu_2\frac{1-\exp(-r\ell)}{r}.
$$
Increasing $S$ relaxes both constraints. Bisection using `log1p` and `expm1` yields a necessary lower bound. An excess above the bound need not be removable by a smooth EOS. Endpoint rounding in 28 manufactured constant-speed controls changed the inferred bound by up to $2.10\times10^{-12}$ in absolute units compared with the generating value. With identical rounded inputs, a 64-digit Decimal bisection gives agreement within $2\times10^{-12}$ in the regression tests.

To locate the fitted peak, on each piece set $q(t)=q_a+dt+et^2/2$, $\mu^2=x+2kt$ with local $0\le t\le1$. The stationary points of $\mu^2 q_t/q$ are the real interior roots of
$$
e(kd-xe/2)t^2+e(4kq_a-xd)t+(2kd+xe)q_a-xd^2=0.
$$
Evaluate both endpoints as well. This floating-point diagnostic checks against a 32-subinterval mesh on each piece and the conservative native bounds. It also reproduces the native CSV and namelist hashes before evaluating the profile. It is independent of the breakpoint-only statistic in the initial ledger.

| Cohort | Constructed | Peak above larger endpoint | Lower bound above larger endpoint | Median peak / lower bound | Largest $s$ |
|---|---:|---:|---:|---:|---:|
| [Unrestricted](../../data/causal_moment_20261212/unrestricted/shape/statistics.json) | 1,518 | 1,418 | 1,025 | 1.875 | 0.95044 |
| [Restricted](../../data/causal_moment_20261212/restricted/shape/statistics.json) | 1,213 | 1,171 | 971 | 1.850 | 0.99828 |
| Restricted, verified and resolved | 387 | 376 | 280 | 1.851 | 0.97744 |

The two endpoint comparisons use a relative excess of $10^{-8}$. For 200 restricted constructions, a peak is observed without being forced by this necessary test. Even in the resolved restricted subset 143 peaks exceed twice the lower bound. Do not identify a fitted peak with nuclear stiffening. The method supplies a conditional bridge and reference diagnostics. It does not select the microscopic phase, infer a density window, restore composition, minimize the sound-speed peak, or quantify a stellar radius, tidal or mode-frequency bias. No temperature-dependent, two-charge or stellar accuracy claim is made.

### Reproduction

Use a source checkout with the integration dependencies, GNU Fortran with binary128 support, and a fresh output directory. The [validation record](../../data/causal_moment_20261212/validation.json) specifies the source commit, versions, exact targeted pytest list, native counterexample commands, build flags, hashes and thread limits. A different build path or toolchain may change executable bytes. Ledger timings include process startup and concurrent load and are unsuitable for speed rankings.

```bash
export PYTHONPATH=python_frontend:.:scripts:python_frontend/tests/full_gr
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
OUT=$(mktemp -d)
python scripts/check_causal_moment.py --output "$OUT/oracle.json"
methods=(causal_moment quintic_P first_law_constrained_hermite_pressure_bridge quintic_F cubic_P cubic_F)
for run in unrestricted restricted
do
    flags=()
    if [[ $run == restricted ]]; then flags=(--density-window 0.04 0.12); fi
    python scripts/benchmark_causal_moment.py --output "$OUT/$run" --workers 6 --n-bridge 40 --methods "${methods[@]}" "${flags[@]}"
    python scripts/replay_causal_moment.py "$OUT/$run" --output "$OUT/$run/replay.json"
    python scripts/analyze_causal_moment_shape.py "$OUT/$run" --output "$OUT/$run/shape"
done
```
