# Signed radial F through H20 on KR3

The full-GR `solve_spectrum` radial interval accepts integer orders
`0 <= n_min <= n_max <= 20`. Omitting `n_min` starts at 0. Use signed
`rad2/s2` bounds and request only orders inside them. Each mode keeps the
identifier `radial-n`, absolute overtone index and signed squared frequency.
The evidence adds `radial_label` (F at 0, H1 through H20 otherwise).
`ORDERED_RADIAL_SUBSET` covers the requested orders. It gives no count of
other roots in the frequency interval.

## Scope and computation

The [reference run](radial_extended_20261226.json) uses the smooth, equilibrated
KR polytrope with K = 100 km², index 1, central density 3 in units of
10¹⁵ g/cm³, free surface and ell = m = 0. For the time convention
exp(−iωt), λ = ω²R²/c² is signed. The integration matches the unwrapped
Prüfer phase at 0.45 of central enthalpy to nπ, starting at r/R = 0.001
and h/h_c = 10⁻⁵. A separate Rayleigh–Ritz matrix for y = ζ/x³ with x = r/R
retains orders 0 through n_max even for a one-mode request. Thus H20 must
agree with the matrix eigenvector having 20 sampled nodes. Both schemes use
the same equilibrium. This checks discretization and indexing, with no
independent EOS or equilibrium verification.

At n_max = 8 the public comparison retains uniform P2 elements. At n_max > 8
the vanishing surface sound speed motivates edges x_j = 1 − (1 − j/N)².
Shape functions and derivatives remain quadratic and linear in physical x.
This preserves the variational boundary conditions and the eight Gauss
samples per element. N = floor(mesh/2). If N < max(12, n_max + 3), P1
uses mesh elements and four samples per element, subject to its own bounds.
Orders below 8 retain P1 when requested as a separate prefix.

## Reproduction and checks

From the repository root, with the Python test dependencies installed, run

```bash
export PYTHONPATH="$PWD/python_frontend:$PWD:$PWD/scripts:$PWD/python_frontend/tests/full_gr"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -m pytest -p no:cacheprovider -q python_frontend/tests/full_gr/test_radial_extended.py
python3 python_frontend/tests/full_gr/test_radial_extended.py > /tmp/kr3-radial-$$.json
```

The first command checks the saved grid, recomputes H20 and tests invalid
windows, missed roots and budget exhaustion. The second recomputes all 21
modes and refinement matrices, checking them before printing JSON. Numerical
comparisons should allow for changes in integrator and linear algebra versions.

The 200,000 operator limit applies to each independent request. A single
F–H20 prefix exceeded it. Nine requests (0–8, 9–11, 12–13, 14–15 and
16 through 20 individually) used 977,991 operators in total, at most 158,221
per request. The 193 uncached phase evaluations count against the respective
frequency budgets. A budget failure returns an unresolved result without
partial modes. The matrix refinement below is separate from the nine solves.

| P2 mesh | Elements | Maximum absolute relative λ difference from shooting |
|---|---:|---:|
| Uniform | 256 | 1.30716e-3 |
| Graded | 128 | 9.96252e-5 |
| Graded | 256 | 5.99497e-6 |
| Graded | 512 | 1.29007e-6 |

All 21 signed frequencies squared are positive on this model. F is
2.13731042 kHz and H20 is 65.49330235 kHz. Across the public requests,
the largest absolute phase mismatch was 5.58e-7 rad, the largest matrix
residual was 9.27e-11, and the largest relative λ difference was 6.50e-6
at H8. The table measures discretization differences, without a rigorous
error bound. These checks leave the public accuracy status unchanged.
The measurements apply to this smooth model and the recorded controls.
Interface conditions, other stellar models, nonradial branches, and orders
above H20 require separate validation.
