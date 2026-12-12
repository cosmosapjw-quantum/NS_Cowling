# Cold generator and interpolation contract

## R1. Scientific target

Reference commit [ae1378fc](https://github.com/cosmosapjw-quantum/NS_Cowling/commit/ae1378fc096cdcdb7ef2f8d3b4b25383b4758bf5).
The public native generator returns finite samples. Here the production target is
a callable, bounded, phase-aware cold interpolator with a decision for every
interval, a separate test against withheld direct states, and reproducible
transport from generation to use. The other targets are a consistent density
integral and inverse for the existing direct provider, and faithful selection
of materialized CompOSE cells. These are different representations.

## R2. Thermodynamic path and conventions

Use local rest-frame quantities with signature $(-,+,+,+)$, $n=n_B$ in
fm$^{-3}$, total energy density $\epsilon$ (including rest energy) and $P$
in MeV fm$^{-3}$, $\mu=\mu_B$ in MeV. Keep the dimensionless response
$\chi=c_s^2/c^2$. The cold path has a single independent conserved density,
charge neutrality and relaxed beta equilibrium. Its response differs from
frozen-composition and finite-rate responses. For each smooth phase,

$$d\epsilon=\mu\,dn,\quad P=\mu n-\epsilon,\quad
dP=n\,d\mu,\quad \chi=\frac{n}{\mu\,dn/d\mu}.$$

These identities follow from extensivity and the first law along the chosen
path. CompOSE quantities give $P=nQ_1$, $\epsilon=n m_n c^2(1+Q_7)$,
$\mu=m_n c^2(1+Q_3)$ on this path. The file's mass value already denotes
rest energy in MeV. A nonzero conjugate to an independent composition
coordinate changes the path differential. See the [CompOSE manual, §§3, 7
and Appendix A](https://doi.org/10.1140/epja/s10050-022-00847-y) and
[Haensel & Potekhin (2004)](https://arxiv.org/abs/astro-ph/0408324).

## R3. Discriminating evidence

The [prior holdouts](../native_dense_interpolation_20261118/TECHNICAL_REPORT_EN.md)
favor cubic pressure Hermite on the five core models after coverage is counted.
The [endpoint study](../../data/eos_native_upgrade_20261124/causal_endpoint/README.md)
excludes some literal tables despite acceptable secants. Historical rates are
not forecasts for new inputs. The archived 2026-11-18 direct states are
same-functional numerical references, with their original fits and limitations.

## R4. Select one generating potential

Independent splines for $n,\epsilon,P$ need not satisfy the identities between
knots. A causal integral construction in $x=\mu^2/2$ has $P_x=n/\mu$.
Monotonicity of $n/\mu$ gives the necessary bounds
$n_0\Delta x/\mu_0\le\Delta P\le n_1\Delta x/\mu_1$.
See [Komoltsev & Kurkela (2022)](https://arxiv.org/abs/2111.05350).
Use the unique cubic matching the two pressures and their density slopes.
It admits an analytic decision without root finding or a mesh scan.

Let $a=n_0>0$, $b=n_1>a$, $m=\mu_0>0$, $h=\mu_1-m>0$,
$t=(\mu-m)/h\in[0,1]$, $D=b-a$, $z=6(\Delta P/h-(a+b)/2)$.
The unique quadratic density with the required endpoints and mean is

$$n=a+t[D+z(1-t)],\quad
P=P_0+h\,t[a+t((D+z)/2-zt/3)],\quad \epsilon=\mu n-P.$$

## R5. Decide the entire cell

The susceptibility $n'=[D+z(1-2t)]/h$ is affine in $t$. The causal
margin $M=\mu n'-n$ has derivative $dM/dt=-2\mu z/h$ of constant sign.
Thus it suffices to check both endpoint susceptibilities and margins.
Positive susceptibility implies $n\ge a$, then $P$ and $\epsilon$ increase
by $dP/dt=hn$ and $d\epsilon/dt=h\mu n'$. With positive starting states
and $M\ge0$ the entire polynomial satisfies $0<\chi\le1$. Marginal or
ill-conditioned decisions require explicit numerical disposition.
For a density query solve $(D+z)t-zt^2=n-a$ with the cancellation-free
small root or a bounded monotone search. Knot derivatives are one-sided.
No response is inferred across a density jump.

## R6. Symbolic check and falsifying examples

A Wolfram Language differentiation and integration check returned zero for
$P_t/h-n$ and $\epsilon_t-\mu n_t$, and $-2(m+ht)z/h$ for $M_t$.
A rational counterexample in scaled units has $m=h=a=1$, $b=3$,
$P_0=1/5$, $\Delta P=9/5$. It passes the pressure-area bounds
$[3/2,9/4]$ and the secant test, but $z=-6/5$, $M_0=-1/5$ and
$\chi_0=5/4$. This rejects the cubic on that cell. It does not exclude
other causal interpolants. A smooth exact control is $P=A\mu^2-B$
with $A,B>0$ and $P>0$, which gives $\chi=1$.

## R7. Probe real obstructions

A preliminary direct CSV screen of the five archived core tables gave 59
noncausal same-phase APR cells, two APR phase edges, four muon onsets
and seven BBB source breaks. A source break is a knot of the underlying
piecewise energy fit. The fit's second derivative need not be continuous.
Do not let a valid polynomial hide an excluded edge. Treat the BBB
microscopic limit $n=0.8$ fm$^{-3}$ separately from its computational
extension. Source accuracy must be measured on held-out states, including
the derivative. The algebraic Euler residual alone is tautological.

## R8. Independent integral for pressure tables

For the existing direct provider write $u=\ln(P/P_*)$, $g=\epsilon-P$,
$W=2P+g$. Then $\chi=P/(P+g_u)$, $d\ln\mu/du=P/W$ and
$\Delta\ln n=\Delta\ln W-\int(P/W)\,du$. With $g_u\ge0$,
$0<P/W<1/2$ and $\Delta\ln n\ge\Delta\ln\mu$. This gives an independent
quadrature check. A single 16-point panel over $P=[10^{-12},1]$,
$g=[1,2]$ gives about $5.65\,10^{-7}$ relative density drift despite
algebraic closure. An inverse should bracket locally and preserve endpoints.

## R9. Acceptance and failure semantics

Keep generation success as row/readback evidence. Bind the request, inputs
and outputs, and authorize continuous queries only on admitted intervals.
Return the physical fields and a one-sided derivative, or a specific failure.
Test malformed rows, gaps, source edits, phase topology, representable
neighbors, analytic cases and real held-out states. Preserve the reference
provider's anchor, measure both integration error and source drift. For multi-axis cells, local indices select tensor entries while source labels
and physical coordinates identify the selected state. Composition data
belong to their original materialized cell. The cold first law is inapplicable
to arbitrary warm slices. A warm fixed-charge EOS would require a potential
such as free energy per baryon $F(\theta,x,Y)$, $\theta=k_B T$,
$x=\ln(n/n_*)$, with $P=nF_x$, $s/k_B=-F_\theta$ and
$\epsilon=n(F-\theta F_\theta)$. Slice integrity is the thermal scope here.

## R10. Decision and error budget

Adopt the cubic only for native cold cores with explicit node provenance.
Keep the direct provider on its existing pressure and energy knots. The
representations answer different questions. A pressure plateau or two
phases at a common chemical potential needs branch data and a jump law.
No single-valued inverse across that interface is authorized here.

For a smooth pressure with bounded fourth derivative and nonsingular
susceptibility, the Hermite remainder at fixed $\mu$ scales as
$(\mu-m)^2(\mu-m-h)^2$. With $H$ a characteristic cell width, errors in
$P,n,dn/d\mu$ scale as $O(H^4),O(H^3),O(H^2)$ respectively. At fixed $n$
the inversion transfers the $O(H^3)$ error into $\mu$ and $P$.
Stationarity of $\mu n-P$ cancels the leading displacement in $\epsilon$.
This predicts fourth order for energy and second order for $\chi$ on
smooth pieces. It gives no common accuracy guarantee at a threshold.
At a midpoint the leading derivative of the remainder vanishes, so an
aligned test alone could greatly understate the pressure error.

## Implementation and replay

### C1. Reproduce failures

Run the tests from the repository root with the integration dependencies,
a Fortran compiler supporting real128, and BLAS/LAPACK. The new tests
exercise public Python, the Fortran executable and compiled native probes.
The baseline omitted the core API. The original generator transport failed
31 checks, the slice selector 12 and the direct provider nine in their
initial focused runs. These counts describe separate pre-change probes.

### C2. Bound requests and verify generated evidence

The dispatcher copies the nested model catalog and validates shapes,
types, supports and ordered grids before invoking the native generator.
Spatial TF uses $0<n<0.3$ fm$^{-3}$. For $N$ mesh points the SLSQP
workspace has $34N^2+95N+64$ entries. The signed 32-bit index limit gives
$N\le7946$ and still requires the actual memory to be available. The
executable checks the bound before constructing meshes.

The v2 dispatch record binds the namelist, build inputs, physical inputs,
result and output inventory. Temp-file replacement publishes a complete
record. Only a successful final record authorizes a query. For pre-v2
archives, verify the original seals and typed embedded result. A missing
historical result byte digest cannot be reconstructed as historical
evidence. Hashes detect drift relative to a trusted record. They do not
authenticate an operator with write access to every record and file.

### C3. Check the domain before interpolation

The native reader reconstructs the CompOSE columns. Require the model
rest energies, cold singleton axes, leptons included, zero entropy and
$Q_5$, equal $Q_6,Q_7$, finite inputs, nucleon and lepton inventory,
neutrality and Euler consistency. Fraction residuals must be at most
$10^{-10}$, and $\max|\epsilon+P-n\mu|/\epsilon\le10^{-11}$.
Recompute free lepton densities from $-Q_4 m_n c^2$. Resolve the two
APR coexistence endpoints using the generator's multistart solution and
require their exact in-window knots and the original phase labels.
A table generated with different rounding of a phase edge may require
regeneration. Treat the same-phase, fixed-species intervals individually.
BBB excludes crossing its source-energy knots and the extension above
0.8 fm$^{-3}$. Sampled topology cannot rule out a hidden pair of transitions
between nodes.

### C4. Evaluate and invert the pressure polynomial

The native implementation constructs coefficients in binary128 from
binary64 samples. Relative spans in density, potential and pressure below
128 binary64 epsilons are unresolved. Test the area condition, both
susceptibilities and the minimum causal margin. The decision applies to
the supplied rounded data and the chosen polynomial. No uncertainty
propagation for the model parameters is implied. The inverse uses

$$t=\frac{2(n-a)}{D+z+\sqrt{(D+z)^2-4z(n-a)}}.$$

The fields returned are density, pressure, total energy density, chemical
potential and equilibrium $\chi$. The interpolated energy uses the Euler
identity even at a knot. Its source discrepancy is reported separately.
This polynomial is $C^1$ in pressure across adjacent admitted cells.
The response can have a one-sided jump.

### C5. Public batch API

Run the following from a source checkout after installing the package.

    compose-eos generate GM_GM1 build/gm1_demo --points 161
    compose-eos interpolate-core build/gm1_demo
    compose-eos interpolate-core build/gm1_demo --density 0.16 0.32 --side left
    compose-eos interpolate-core build/gm1_demo --mu 1010 1100

The run directory contains DISPATCH.json and its generated subdirectory.
Cell indices start at zero. Coverage FULL, PARTIAL or NONE counts the
admitted polynomial cells on this particular grid. The default right side
at an interior knot selects the higher density cell. At the outer ends
only the inward cell exists. A rejected cell never falls back to its
neighbor. The entire batch fails on an invalid query or ambiguous global
$\mu$ axis. A no-query audit still describes holes. Inspect the separate
native consistency report, including any failures. Never infer permission
to integrate a stellar profile across a gap from a successful local query.

For $N$ rows and $Q$ queries the interpolation stage uses
$O(N+Q\log N)$ time and $O(N+Q)$ output space, plus file validation,
native build lookup and readback. Batch points together to amortize
these costs. The low-level executable mode is internal transport.
Use the public wrapper to enforce the receipt contract.

### C6. Direct pressure tables

The direct Python provider and the native stellar solver now integrate
$d\ln\mu$ from the lower anchor. Bisect until every panel has
$\Delta\ln P\le1$ and $W_R/W_L\le2$, then integrate with a 16-point
Gauss–Legendre rule. Recover $n=W/\mu$. Both implementations reject
unresolved logarithmic cells with
$\Delta u\le\sqrt{\epsilon_{\rm mach}}\max(1,|u_L|,|u_R|)$.
Here $u$ uses the numerical pressure in the provider's own units.
The native SI input exponent guard is 183 in absolute binary exponent
for binary64. This reserves headroom for products and inverse derivatives.
An unresolved reconstructed chemical potential invalidates admission.
Inverse evaluations bracket local increments and preserve exact knots.

The [direct benchmark](direct_integral.json) replays 234 normalized tables,
109,776 intervals, against a separate GL48 integral of
$(P+g_u)/W$ on the same PCHIP. The largest absolute cell error in
$\Delta\ln n$ fell from $5.61\times10^{-12}$ to $1.15\times10^{-14}$.
The maximum relative error of the native midpoint density against this
reference was $2.26\times10^{-13}$. Knot inversion was exact for the three
sampled knots per table. The largest relative change from the supplied
density column remains $9.88\times10^{-4}$. That discrepancy measures
the choice of thermodynamic reconstruction on the fixed pressure and
energy knots. It cannot be removed by improving quadrature alone.

### C7. Thermodynamic slice identity

Python and Fortran take one-based local tensor indices. Update the
materialized columns, grid labels, physical temperature, charge coordinate
and the $Q_5$ classification together, only after validation. Single-cell
composition and masks cannot be moved to another cell. A missing coordinate
on a declared multi-valued axis prevents a move. Historical synthetic
index-only tensors carry an unknown changed coordinate as NaN.
Tests include a native failure path that verifies the original state was
preserved. No finite-temperature interpolation or derivative closure was
introduced.

### C8. Resolution test against withheld states

[Full machine-readable results](core_interpolation.json) include counts,
absolute maxima, relative maxima, relative RMS errors, raw file digests and
a linear pressure comparison. The benchmark regenerates four logarithmic
training grids per model with 65, 129, 257 and 513 requested points.
The first validation set consists of odd-indexed points on the archived
1025-point grid. A second set uses the interiors of five newly generated
384-point grids. The latter have 383 intervals, coprime to all four training
interval counts. Neither set uses inserted Gibbs endpoints. Training matches
within $5\times10^{-13}$ relative density trigger a failure. All errors use
the intersection of permitted points across resolutions, at fixed $n$.
The direct solves use the same model as the generating code. This estimates
interpolation error conditional on the model. It does not test nuclear
calibration or numerical bias shared by the solver and the reference.

For each field the statistic is the unweighted RMS of pointwise relative
differences. The primary results below use the nonaligned set, 382 candidate
points per model, with 513 training points. The last column gives the
linear pressure comparison on those same admitted points.

| Model | Common / eligible at 513 | $P$ | $\epsilon$ | $\mu$ | $\chi$ | Linear $P$ |
|---|---:|---:|---:|---:|---:|---:|
| APR_APR | 348 / 359 | 1.005e-8 | 2.151e-12 | 1.271e-9 | 4.125e-6 | 1.500e-5 |
| BBB_BHF2 | 334 / 378 | 8.739e-9 | 1.282e-12 | 8.092e-10 | 4.491e-6 | 6.436e-6 |
| GM_GM1 | 382 / 382 | 3.629e-8 | 3.240e-12 | 1.215e-9 | 9.841e-6 | 3.221e-5 |
| RG_KDE0v1 | 376 / 381 | 1.333e-8 | 3.515e-12 | 1.284e-9 | 4.045e-6 | 2.245e-5 |
| RG_SLY4 | 376 / 381 | 1.790e-8 | 4.673e-12 | 1.675e-9 | 5.223e-6 | 2.502e-5 |

The nonaligned comparison retained 1816 of 1910 candidates. The aligned
set retained 2433 of 2560. Analytic response references are used for APR
and the two Skyrme models. GM1 and BBB use finite differences, subject to
stencil and roundoff errors. GM1 nonaligned pressure errors were 1.841e-5,
2.287e-6, 2.987e-7 and 3.629e-8. Its aligned-grid error at 513 points was
3.62e-10. The difference illustrates the midpoint bias. The largest 513-point
nonaligned pointwise relative response error was 3.32e-5 (rounded upward).
The regression gates require at least 70% common coverage per model, full
control coverage and improvement from 65 to 513 points on GM1 with final
RMS below 1e-4 for thermodynamic fields and 1e-2 for the response.
These are engineering thresholds for this cohort.

### C9. Adversarial review and bounded corrections

The initial tests exercised query boundaries, typed values, input changes,
atomic publication and readback. Independent probes then exposed failures
outside those tests. Corrections were grouped into two rounds.

1. A rehashed APR composition could erase a phase boundary. Recompute
   coexistence and lepton populations and exercise rehashed inputs. Require
   ordered query batches and typed legacy evidence. An inverse lost accuracy
   for large potential ratios, the terminal PCHIP derivative suffered
   cancellation, and a near-collapsed log cell could incur a large interior
   error despite distinct endpoints. Use local ratio-dependent inversion,
   the endpoint limiter and representability checks. Guard TF mesh sizes.
2. A receipt could assert contradictory held nodes, meshes or crust flags.
   Require typed metadata and a versioned current receipt, including its
   result digest. Apply finite-input and preallocation guards in the native
   command as well. Rebuild and rerun the evidence, including the deliberately
   nonaligned control. Stop when the counterexamples are blocked, the
   independent numerical tests and regression gates pass, and no unsupported
   cell is counted as successful.

The [Decimal check](hermite_decimal.json) evaluates a different Hermite
basis with 64 decimal digits and 125 bisections for density inversion.
It checks each midpoint and the nearest inward representable points on
both coordinates. The five fields agreed after rounding to binary64 in
30,300 queries. This is a finite sample of arithmetic agreement. It does
not prove correct rounding for all possible inputs.

The five archival tables contain 5122 intervals. Of these 5050 are admitted.
Four muon onsets, seven BBB breaks, two APR phase boundaries and 59 APR
pressure-area failures are excluded. One APR counterexample, zero-based
cell 967, has endpoints 0.8675931801342409 and 0.8696842775859037 fm$^{-3}$.
Its $P$ versus $\epsilon$ secant is 0.9995583. It still fails the integral
constraint. The 513-point APR training run also fails the global C10 check
with 30 acausal samples and a maximum response of 1.1685. No points were
clipped or replaced. APR is usable here only on its admitted pieces.

### C10. Reproduction and limits

The [local verification record](eos_verification.json) contains test file
lists, toolchain details, native diagnostics and hashes. From a checkout
with history for the optional baseline comparison, use a new work directory.

    python -m pip install -e '.[integration]'
    export PYTHONPATH=python_frontend:.:scripts
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    mkdir -p build/eos-check
    export COMPOSE_EOS_FORTRAN_EXE="$(python -c 'from compose_eos.native import executable; print(executable())')"
    python scripts/benchmark_core_interpolation.py build/eos-check/runs build/eos-check/core.json
    python scripts/check_core_hermite.py > build/eos-check/decimal.json
    python scripts/benchmark_direct_integral.py --compare-baseline > build/eos-check/direct.json
    python -m pytest -q python_frontend/tests/test_{certified_core_interpolation,generator_integrity,direct_thermodynamic_integral,slice_integrity}.py

Run these commands in Bash. Reusing an existing benchmark directory
rechecks its saved runs. Use a fresh directory after changing the generator.
Executable hashes and timings can vary by build and environment.
The new path is opt-in. Existing stellar runs keep their explicit provider
selection. Global crust completeness, original SPG calibration, thermal
closure, composition dynamics, interpolation across a Maxwell jump and
publication of a new stellar observable remain outside these tests.
