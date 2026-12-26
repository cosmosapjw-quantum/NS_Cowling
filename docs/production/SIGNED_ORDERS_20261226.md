# Signed Cowling orders and continuation across stellar models

## What the public functions return

`identify_stratified` takes a smooth native TOV solution and an explicit
inverse sound-speed gap. `track_stratified` takes an odd, monotone sequence
of 3 to 65 (parameter, star, response) triples. The parameter has the
semantics supplied by the caller. The generic path checks for repeated
states, and the SFHo wrapper additionally verifies the requested central
density against the constructed star. Keep a common constitutive model,
angular sector and boundary condition throughout a path.

`survey_sfho` accepts a list containing one central density or an odd
monotone path. `refine_sfho` measures single-star sensitivity to three
equilibrium and response resolutions. The [SFHo closure](FROZEN_EOS.md)
uses the locked cold beta slice, a quadratic npe extension and a crust
taper. Muons, finite-rate reactions, temperature gradients and coupling to
other sectors are absent. No additional astrophysical accuracy is implied
by specifying many frequency digits.

## Counting and classification

Adopt the variables, time convention, units and finite surface cutoff in
[the earlier calculation](MODE_SUPPORT_20261226.md). The oriented-node
convention is the generalized Cowling classification, discussed in
[Three approaches for the classification of protoneutron star oscillation modes](https://academic.oup.com/mnras/article/523/2/2236/7163228).
Here we derive a finite-window check for this particular smooth problem.

Let $\lambda=(2\pi f/c)^2>0$ and write the first-order system for $(w,v)$
as $w'=Aw+Bv$, $v'=Cw+Fv$. At fixed radius the frequency-dependent entries are

$$
B=a\lambda U-\ell(\ell+1)e^\Lambda/r,\quad
C=-e^\Lambda/r+Dg^2/(\lambda U),\qquad U=r e^{\Lambda-2\Phi}.
$$

With $a=1/\chi_{\rm ad}$, $D=1/\chi_{\rm eq}-a$, the model restricts $a\ge1$
and $D\ge0$. For the orientation $\theta=\arg(w-i v)$, the partial derivative
of its angular velocity at fixed angle is

$$
\partial_\lambda\theta' =
 \frac{a U v^2+Dg^2 w^2/(\lambda^2 U)}{w^2+v^2}\ge 0.
$$

Indeed $\theta'=(w'v-wv')/(w^2+v^2)$. The sensitivity obeys a scalar
linear inhomogeneous equation with this source and a positive integrating
factor. The regular central angle is fixed. The surface angle
$\arctan(g/(\lambda U))$ decreases with λ. Thus the outward inner phase
minus the inward outer phase at a fixed match radius increases with λ.
Collinear lines match at an integer multiple of π. The signed orders
inside a window are the integers strictly between its unwrapped endpoint
differences in units of π. For numerical conditioning the implementation
rescales the second axis by a common positive factor on both legs at
each frequency. This preserves integer crossings and the interval between
adjacent integers containing each endpoint. The derivative above is taken
in the original coordinates.

At a transverse radial node the orientation is the sign of $w'v$.
A positive crossing adds one acoustic node, a negative one adds one
buoyancy node. The index $n=n_p-n_g$ gives p for positive, g for negative
and f for zero. Mixed node content is separately retained. No root is
named by sorting frequencies in a cropped interval. Two sets of endpoint
counts, both node counts and both root searches must agree. Phase increments
of π/2 or larger, an endpoint within 1e-7 of an integer in units of π,
or a competing zero with unresolved orientation withhold the result.
The argument concerns the continuous finite-cutoff problem. Sampled
unwrapping can still alias a fast rotation. No interval-arithmetic
certificate or infinite-spectrum completeness follows.

## Profiles and identity

In the real spherical problem the positive kinetic form is proportional to

$$
\int(\varepsilon+P)e^{\Lambda-\Phi}
  [W_iW_j/r^2+\ell(\ell+1)V_iV_j]\,dr.
$$

Hydrostatic balance gives $d\log(\varepsilon+P)/dr=-(1+1/\chi_{\rm eq})g$.
The code accumulates the log weight by Simpson quadrature on each radial
cell. After pulling back to $x=r/R$, the two components include the common
factor $x^\ell$ and the square root of the weight. Overall normalization
cancels. The 2049 cosine-spaced nodes carry trapezoid masses. This is a
chosen comparison coordinate across stars. Conservation of a norm across
different equilibria is not assumed.

At each resolution the maximum Gram matrix defect must be below 0.002.
Refined eigenfunctions require an absolute normalized overlap of at least
0.999. For stellar sequences the default edge gates require overlap at
least 0.9, a margin of 0.06 over admissible competitors and relative
frequency step at most 0.2. The comparison uses one-to-one assignments
in both directions, then checks every other density with the intermediate
samples omitted. These operational thresholds were exercised on these
fixtures. They have no universal physical significance. An order/profile
conflict, a missing root or a near-degenerate subspace prevents whole-path
promotion. A true avoided crossing needs a separate character analysis.

## Measured SFHo sequence

The [compact evidence](sfho_modes_20261226.json) records two 49-point
density sequences and four single-star refinements. Central number density
runs from 0.35 to 0.55 fm⁻³. There are 48 adjacent and 24 longer edges per
angular degree. Retained frequencies are cyclic Hz at infinity.

| ℓ | Signed branch | Initial Hz | Final Hz | Minimum overlap including longer edges |
|---|---|---:|---:|---:|
| 2 | g2 | 45.62749 | 36.62170 | 0.95045 |
| 2 | g1 | 123.73334 | 104.16473 | 0.99116 |
| 3 | g2 | 62.75139 | 50.99686 | 0.94781 |
| 3 | g1 | 164.68035 | 143.36968 | 0.99046 |

All four frequencies decrease along this sampled sequence. At ℓ = 2 the
g2 root moves from 40.03465 Hz at 0.4458333333 fm⁻³ to 39.85580 Hz at
0.45 fm⁻³. An earlier window restricted to 40–400 Hz lost that branch.
A 0.015 fm⁻³ density step also failed the overlap gate near the light star.
The final study used 30–185 Hz for ℓ = 2 and 40–185 Hz for ℓ = 3. Finer
density steps recovered the four paths with the same gates. These are
local paths over the sampled densities and the specified model.

For each of two endpoints the response and TOV sample counts were varied
together over (513,8193), (1025,16385), (2049,32769). Each mesh also used
two propagation resolutions and match points. The separate acoustic
window 1000–8500 Hz used 8192 and 16384 base intervals. The two endpoint
g-mode refinements used 30–400 Hz and 2048 and 4096 base intervals.
The sum of the full three-mesh spread and the largest shooting shift had
to be at most max(0.001 Hz, 1e-5 f). This is an empirical sensitivity
test. Different sources of error can cancel.

The initial low-density p2 calculation failed with a spread of 0.08503 Hz
against a 0.06322 Hz target. Resampling the equilibrium sound speed through
successive background meshes smeared subnuclear structure. The revised
calculation evaluates the original pressure derivative at each integration
stage, inverts the enthalpy with a safeguarded Newton step inside the
source interval, verifies the chemical potential residual and inserts
source knots and both sides of the tail transition. The three-mesh p2 spread
fell to 0.00002432 Hz with a largest shooting shift of 0.001204 Hz. All
ten endpoint modes passed their unchanged targets. On the finest background
the log-radius pressure-variable DOP853 calculation found opposite signs
within ±0.01 Hz at all ten roots. This is an independent perturbation
discretization with a shared equilibrium. The physical uncertainty from
the response model and surface prescription is still open.

## Surface cutoff sensitivity

Repeat the ℓ = 2 call with a 30–185 Hz window, step 1 Hz, 4096 base
intervals, 8193 native TOV samples and 1025 response points. At each
density reconstruct the star separately for every h at the surface.

| n_c (fm⁻³) | Surface h | g2 (Hz) | g1 (Hz) |
|---:|---:|---:|---:|
| 0.35 | 3e−7 | 45.627259802 | 123.733812716 |
| 0.35 | 3e−8 | 45.627259847 | 123.733812798 |
| 0.35 | 3e−9 | 45.627259762 | 123.733812435 |
| 0.55 | 3e−7 | 36.621351954 | 104.165307399 |
| 0.55 | 3e−8 | 36.621351910 | 104.165307170 |
| 0.55 | 3e−9 | 36.621351813 | 104.165306601 |

The largest sampled spread is below 8.0e−7 Hz. A change in the crust law,
composition taper or vacuum boundary equations would require a fresh check.

## Reproduction

Use an empty directory outside synchronized storage and the checkout's
native builder. The first two commands run individual cases. The final
command regenerates the six receipts and their pressure comparisons.

```sh
export PYTHONPATH="$PWD/python_frontend:$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python3 -m compose_modes.cli sfho --density-fm3 .35 .354 .358 \
  --window-hz 32 160 --step-hz 1 --output "$out/path.json"
python3 -m compose_modes.cli sfho --density-fm3 .35 --refine \
  --window-hz 1000 8500 --step-hz 110 --base-intervals 8192 \
  --output "$out/pressure.json"
python3 validation/reference/check_sfho_sequence.py --generate \
  --directory "$out/receipts" --output "$out/comparison.json"
```

CLI exit 0 indicates success in the recorded scope. Exit 1 preserves
an unresolved calculation and 3 reports invalid input or an environment
failure. A syntax error exits 2. The SFHo command requires a fresh output
filename. The condensation script also accepts the original six local
receipts without `--generate` in the same runtime. Runtime fingerprints
cover source and tool bytes, so refer to the individual numerical checks
when comparing different builds.

## Verification on the research workstation

Two fresh runs of the six CLI cases agreed exactly in their scientific
fields, including all profile checksums and independent pressure brackets.
The recorded source fingerprints differed after removal of an extra
trailing newline. The compact evidence points to the final runtime.
The checked Fortran full-GR suite ran against the actual G22 packets
(458 passed). The Cowling, EOS, storage and mode selection subset of
pytest passed 164 cases. These runs do not exercise every project or
qualify an installed distribution.
