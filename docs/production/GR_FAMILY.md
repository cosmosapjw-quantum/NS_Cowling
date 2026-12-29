# Can one radial reaction law hide from the lower modes of several stars?

**The same pair of laws that passed the one-part-per-million test at
one central density fails at two others.** Redesigning the pair for
the two endpoints still leaves a 72.86 ppm lower-mode discrepancy at
the intermediate density. A third fit gives a common pair for which
all three stars pass. Their g5 decay rates differ by 124 to 523 ppm.
These are local solutions of the outgoing polar equations for three
joined SFHo backgrounds.

![Lower-mode leakage and signed g5 decay contrast](gr_family_20261229/transfer.svg)

The figure uses the 2049-point material grids. Each row compares the
same two multipliers within the indicated star. The original fit used
only A. The second used A and B. The third also used C. The middle
density C is withheld from the two-star objective but the study is
exploratory and was not blinded.

## Model and finite tests

Follow the [two-current material](JOINED_RESPONSE.md) and the
[discrete GR adjoint](GR_CONDITIONAL.md). The background is static and
spherical, with entropy $0.08\,k_B$ per baryon. For polar
$\ell=2, m=0$ use $\exp(-i\omega t)$, $\omega=2\pi f_R-i\Gamma$ at
infinity, $f_R$ in Hz and $\Gamma>0$ in inverse seconds. Regular central
and surface expansions are matched to an outgoing exterior. A common
factor multiplies both proper mobilities at each knot. The equilibrium
state, thermodynamic susceptibility, redshift, and the two spectral
weights stay fixed for each star. Each interpolated measure retains
the two atoms from each parent knot.

| Star | Central density (fm⁻³) | Mass ($M_\odot$) | Radius (km) | Active columns |
| --- | ---: | ---: | ---: | ---: |
| A | 0.550 | 1.50605944 | 11.802677 | 16 |
| C | 0.525 | 1.43576297 | 11.844948 | 15 |
| B | 0.500 | 1.35978393 | 11.881436 | 14 |

The 16 equal intervals always cover $[0.16,0.55]$ fm$^{-3}$. As in the
[original experiment](MODAL_KERNEL.md), $\phi_i(n)$ is $\sin^2(\pi x)$
for local interval coordinate $0<x<1$, zero elsewhere. For
$\|u\|_\infty\le 1$ the multipliers are

$$
m_\pm(n) = 1\pm 0.05\sum_{i=1}^{16}\phi_i(n)u_i.
$$

The same $u$ and physical density boundaries apply in every star.
There is no rescaling with central density and no individual rate
renormalization. At B, columns 15 and 16 vanish and the centre cuts
through interval 14. At C, column 16 vanishes. The budget is the
normalized first moment with proper-volume weight
$(\epsilon+P)e^{2\Phi}\sum_j D_j b_j$, where $b_j$ are the proper
relaxation rates and $D_j$ the inverse-response residues. Its finite
difference relative to the undeformed model is exactly linear in
these multipliers at fixed quadrature.

For a positive observable $X$ we report
$10^6[\exp(\ln(X_+/X_-))-1]$ ppm. The lower-mode test takes the
largest absolute fractional change over **both** $f_R$ and $\Gamma$
of g1 through g4. We also require the relative first-moment difference
to be below 1 ppm for each star included in a fit. In the historical
endpoint generator the standalone decay check allowed a log difference
of $10^{-5}$ while the regression test used $10^{-6}$. The generator
now uses the same fractional test on both observables. The historical
JSON is pinned by its original digest and reproduced with the new test.

### Nonlinear results on the refined grids

All entries are in ppm. Frequency and decay columns give separate
absolute maxima over g1–g4. The last two columns retain the sign of the
plus-minus comparison.

| Fit | Star | Lower frequency | Lower decay | Budget | g5 decay |
| --- | --- | ---: | ---: | ---: | ---: |
| Original | A | 0.98067 | 0.72991 | −0.69004 | +20467.90 |
| Original | C | 0.17251 | 11074.79 | +2015.897 | +8810.61 |
| Original | B | 0.68148 | 19706.71 | −161.767 | −18271.34 |
| A+B | A | 0.00914 | 0.50066 | −0.01729 | +345.58 |
| A+B | C | 0.00945 | 72.85914 | −20.06351 | +471.04 |
| A+B | B | 0.01328 | 0.43078 | +0.26061 | +571.09 |
| A+B+C | A | 0.00409 | 0.49976 | +0.13511 | +124.36 |
| A+B+C | C | 0.00891 | 0.49928 | +0.05834 | +302.84 |
| A+B+C | B | 0.01452 | 0.49999 | +0.16904 | +523.34 |

The original pair passes the lower **real frequency** test on all three
stars. Its lower decay rates break the degeneracy at C and B. The sign
change at B concerns the difference between two positive damping rates.
All five modes decay in both profiles.

## The shared inverse problem

Write $Tu$ for the first-order g5 log decay differences, with one row
per star and material grid. Every derivative row includes the factor
$2\times0.05$. The equality matrix $E$ fixes one budget on the 1025
grid of each fitted star. The matrix $B$ stacks the lower log-frequency
and log-decay rows on **both** 1025 and 2049 grids and the refined budget
rows. The second grid is therefore part of the shared optimization. The
outgoing ray, different integration settings and contour repeats are
additional numerical controls.

For a chosen assignment of g5 signs across stars, use the corresponding
signed target matrix $T$. The greatest guaranteed linear contrast is

$$
L(\tau)=\max_{\|u\|_\infty\le1,\ Eu=0,\ |Bu|\le\tau}
             \min_i (Tu)_i.
$$

For any simplex vector $\alpha$ and real multipliers $y,z$,

$$
\min_i(Tu)_i \le \alpha^\mathsf{T}Tu
\le \|\alpha^\mathsf{T}T-y^\mathsf{T}E-z^\mathsf{T}B\|_1+
\tau\|z\|_1.
$$

The last step uses $Eu=0$, the box bound and the bilateral tolerances.
Minimizing the last expression gives equality by linear programming
duality. The code normalizes rows in the solver and checks both
witnesses in the original units. It enumerates all sign assignments
modulo the global interchange of plus and minus, keeping the same sign
on both grids of each star. For all fitted sets the equal-sign sector
reaches the largest value. The three-star sign sectors in A, B, C order
give 141.819, 7.912, 117.233, and 66.911 linear ppm for +++, ++−, +−+,
and +−−, respectively, at $\tau=10^{-6}$.

### Which data constrain the pair?

Each entry below is a separate linear optimum in ppm. The same
budget conditions apply to all columns. The first four columns use
$\tau=10^{-6}$. The last uses half that tolerance as a numerical
margin for the subsequent nonlinear test.

| Fitted stars | Budget only | Add lower frequencies | Add lower decays | Both | Both at 0.5 ppm |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 41542.25 | 25558.20 | 20259.66 | 20259.66 | 11570.62 |
| B | 41796.18 | 37605.77 | 18331.48 | 18331.48 | 15989.11 |
| C | 41731.58 | 30674.39 | 19241.27 | 19241.27 | 14862.22 |
| A+B | 24517.16 | 22735.70 | 358.20 | 358.20 | 345.52 |
| A+B+C | 18857.92 | 16442.12 | 141.82 | 141.82 | 124.35 |

For this shell family at 1 ppm, the lower decay rows alone reproduce
the joint optimum to numerical precision. Adding both other stars to
A reduces the maximum worst-star linear contrast by a factor of 142.86.
The three-star compromise differs from the single-star optimum in
[the previous study](GR_CONDITIONAL.md), which kept the lower decay
derivatives exactly zero and calibrated on one grid. The finite A+B
and A+B+C pairs above always use the half-tolerance design. Neither
table supplies a nonlinear optimality theorem.

## Numerical checks and limits

* For B and C, two signed Cowling surveys cover 29–45 and 46–185 Hz.
  The zero-rate GR displacement is compared with all five profiles.
  The smallest assigned kinetic overlap is 0.99623 and the largest
  competing overlap is 0.07875 or less. The reactive calculation checks
  the same local disks at zero, half and full rates, with count, stage,
  projected residual, outgoing mismatch and curvature checks. A uses the
  [existing mode identifications](gr_conditional_20261228/high.json).
* The same 1025-point material is also solved on the alternate outgoing
  ray with different interior controls. Full finite pairs are solved
  for both signs, all five modes and all three settings. Changes under
  the alternate controls and the material refinement sum to less than
  1% of each reported g5 split. This is an empirical sensitivity test.
* The original endpoint at A now has 32-node checks for every mode
  and both signs on all three settings. The common fits have the
  corresponding 32-node checks on the ray for every star. Fresh
  geometry and 32 nodes also reproduce the failed transfers of the
  original pair at B and A+B at C on the 2049 grid. Across these
  110 comparisons the largest changes from 16 contour nodes are
  $2.92\times10^{-11}$ Hz and $4.19\times10^{-10}$ in log decay.
  This checks extraction on the same differential equations. The
  geometry reuse control additionally compares independently rebuilt
  stages with shifted parent rates.
* The archived classification requires the observed failures as well
  as the passes. A changed profile, swapped signed order, failed stage
  bound, missing repeat, infeasible witness, or changed result invalidates
  the audit. Raw data and the derived audit are separate.

These examples do not certify all central densities between B and A.
The three-star direction was fitted to all three. Changing density also
changes the support of the fixed functions, the composition and mode
kernels. The study does not separate those physical effects. The kinetic
perturbations are an effective family with a chosen amplitude. No
reaction-rate posterior, detection forecast or absolute calibration of
weak-interaction rates is assumed. Independent solvers, other equations
of state, variable thermodynamic susceptibilities, superfluidity,
rotation, spectral completeness and frozen radiative damping remain open.

For the reaction physics see
[Counsell, Gittins and Andersson](https://arxiv.org/abs/2310.13586)
and [Zhao et al.](https://arxiv.org/abs/2504.12230).
The multi-star inverse experiment here is a numerical construction.

## Reproduction and records

Use the qualified Python, SFHo inputs and native Fortran environment
from the [parent experiment](GR_CONDITIONAL.md). Keep the build cache
and run directory outside the synced tree. The source-checkout driver
has two actions. Verification rebuilds the material and checks all
recorded comparisons and linear witnesses without new pole searches.
A run writes 27 JSON records to a private directory. Reuse that directory
to resume after an interruption.

~~~sh
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 scripts/run_gr_family.py verify docs/production/gr_family_20261229
out=$(mktemp -d)
python3 scripts/run_gr_family.py run "$out"
python3 scripts/run_gr_family.py verify "$out"
python3 docs/production/plot_gr_family.py "$out/audit.json" "$out/transfer.svg"
~~~

The driver takes an exclusive lock per output, checks the source,
runtime, qualified library and preceding record hashes, stages a strict
JSON round trip and publishes by linking the validated file on the
same filesystem. A receipt alone never counts as a result. A stale
or modified file stops reuse. Preserve it for diagnosis and start a
new directory for different inputs. The archived files are verification
inputs. They intentionally omit local locks and run receipts.

The [audit](gr_family_20261229/audit.json) indexes all 26 input records.
In the [record directory](gr_family_20261229), A, B and C denote stars.
The design, fine and ray suffixes denote integration settings. The
unsuffixed fit names contain both primal and dual witnesses. See
[the joint fit](gr_family_20261229/fit_ABC.json),
[constraint and sign controls](gr_family_20261229/variants.json),
[the intermediate-density replay](gr_family_20261229/shared_C_fine.json)
and [its independent geometry check](gr_family_20261229/direct_C.json).
