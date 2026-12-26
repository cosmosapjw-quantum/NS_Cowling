# Finite-disk cross-check for radiating poles

`compose_modes.radiative_check.check_radiative_pole` accepts the four
`solve_spectrum` inputs and an optional `relative_target`, default 0.001.
It is scoped to smooth KR index-one polytropes, an equilibrated axial or
polar perturbation with outgoing radiation, the LD chart for polar modes,
and a compactified-collocation Python reference baseline. Each pass has
its own input work limits. A nonpositive target or an unsupported model is
an input error. A missed numerical check gives `UNRESOLVED` and a null
estimate. The baseline result and historical release decisions stay intact.

## What is checked

The public baseline counts zeros of the analytic-frame matching determinant
in an off-cut disk of $k=GM\omega/c^3$ with the time factor $\exp(-i\omega t)$.
For an occupied disk the usual alternate exterior check evaluates a residual
at the baseline frequency. This allows both paths to share a locator error.

Here the second and third passes locate the pole independently of the
supplied seed. One integrates the exterior on a complex ray. The other uses
32 extra compactified collocation points, a refined equilibrium, tighter
interior tolerance, changed center and surface cutoffs, and a changed polar
matching point. The regular axial solution propagates directly to the surface.
Each pass must reproduce a count of one on the original disk. A successful
baseline must also recover that root in a smaller counted tile.

For disk center $k_c$, radius $r$, and $z=(k-k_c)/r$, write $A$ for the
matching matrix with a single constant column rescaling across one contour.
Use periodic trapezoids to estimate

$$
S_j=\frac{1}{2\pi i}\oint z^j A(k_c+rz)^{-1}\,dz,\qquad j=0,1 .
$$

For a single simple pole $S_0$ has rank one and $S_1=z_*S_0$. With leading
left and right singular vectors $u,v$ of $S_0$, the locator is
$k_c+r\,u^*S_1v/\sigma_1$. The two finest count grids reuse the complex
matrices. Both must have a second-to-first singular-value ratio and a
relative first-moment defect below $10^{-4}$. Further checks include the
pole's distance to the disk boundary, inter-grid movement, an independent
projected derivative stencil, a local correction, and outgoing-line and
matrix residuals. The three calculations share the interior field equations.
This check cannot exclude a shared physical modeling error.

The empirical sensitivity for each real or imaginary component sums its
absolute changes relative to the baseline plus each pass's moment drift,
projected correction and roundoff indicator in rad/s. The baseline must
have negative imaginary part with magnitude larger than five times its
imaginary sensitivity. Both component sensitivities must meet the requested
relative target. The amplitude time is $-1/\mathrm{Im}(\omega)$ and its
reported range propagates five times that sensitivity. The range has no
statistical or rigorous continuum interpretation. Correlated shifts, angular
or material modeling errors and undetected winding aliases remain possible.

## Measured KR3 examples

Use $K=100$ km², index 1, central rest-mass density $3\times10^{15}$ g/cm³,
$\ell=2$ and $m=0$. The disks come from the repository G17 campaign and
the G14 spacetime-polar audit. The baseline initial guess differs from the
disk center by $0.000025-0.000012i$. Each independent pass samples 8 and
16 points for the inverse moments plus winding and derivative checks.
The background and controls are recorded in the [measured results](radiative_check_20261226.json).

| Disk | Frequency (Hz) | Im ω (rad/s) | Imaginary sensitivity (rad/s) | Amplitude time (s) |
|---|---:|---:|---:|---:|
| G17 axial | 10501.35435 | −33859.56712 | 1.57e−6 | 2.953375e−5 |
| G14 spacetime polar | 12830.79484 | −42397.45015 | 1.31e−2 | 2.358632e−5 |
| G17 polar | 2869.79259 | −9.23165628 | 8.68e−8 | 0.10832292 |

The largest pass used 124141 of 200000 operator evaluations. These examples
support local poles consistent with the named disks. No w-mode family,
overtone, completeness or integrated damping qualification follows from
a disk name or a sensitivity check alone.

## Reproduction

From the repository root with the Python dependencies installed, direct
the JSON to a fresh file outside the checkout.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$PWD/python_frontend:$PWD"
out=$(mktemp -d)
python3 python_frontend/tests/full_gr/test_radiative_check.py > "$out/results.json"
python3 -m pytest -q -p no:cacheprovider --basetemp="$out/tests" \
    python_frontend/tests/full_gr/test_radiative_check.py
```

The script recomputes all three disks. Pytest checks the three receipts,
replays the axial calculation, and injects clusters, duplicate methods,
trust-region drift, sign ambiguity, nonfinite data and an exhausted budget.
