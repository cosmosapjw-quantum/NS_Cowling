# A+DH crust reconstruction and axial mode comparison

**AC-G25-03 remains PARTIAL_SCOPED.** The tabulated constituents, their elastic response and new full-GR comparisons are recovered for two non-superfluid stars. Their historical joined EOS is still underdetermined. The disagreement is measurable both at the join and in the background mass.

## Input reconstruction

Samuelsson & Andersson (2009), footnote 2, cites Samuelsson's 2003 thesis for the outer crust. Its §2.4 Tables 2.1–2.3 contain 149 rows of density, pressure, baryon density, nuclear A, Z and adiabatic index, including 40 DH inner-crust rows. We retain all ten equal-pressure interfaces as one-sided states. All distinct printed pressures remain intact. Douchin & Haensel (2001) Tables 1–2 give the Wigner–Seitz radius and dripped-neutron fraction. For each common inner row the maximum discrepancy between the independently reconstructed ion densities from cell volume and bound baryon fraction is 0.047%. The nuclear A excludes unbound neutrons. The non-superfluid SA benchmark retains the whole fluid enthalpy in the inertial term. We use the isotropic Ogata–Ichimaru Coulomb lattice convention `mu=0.1194*n_i*(Z e)^2/a`, with `a=(3/4pi n_i)^(1/3)` and Gaussian cgs charge. Thesis Eq. 2.14 is an older crystal coefficient. Only the composition and thermodynamic tables come from that thesis.

The core is the previously pinned 102-row RNS A. At fixed published central density the primary reconstruction uses straight segments in log pressure and log mass-equivalent density. The join occurs at the last solid pressure, with its own density on each side. The TOV integration terminates at the first tabulated iron state and adds a constant-density surface completion of thickness below 2e-11 km. Frequencies use time at infinity. Sources are [SA2009](https://arxiv.org/abs/0903.2437), [Samuelsson thesis](https://www.diva-portal.org/smash/get/diva2:189817/FULLTEXT01.pdf), [DH2001](https://arxiv.org/pdf/astro-ph/0111092), [RNS source](https://github.com/cgca/rns/tree/87ea68246ee990256f94aa91a0506f54d78dd8d0).

## Discriminating tests

| Model | Full GR quadrupole t0, t1, t2 (Hz) | SA Table 4 (Hz) | Cowling fundamental, computed / SA (Hz) |
|---|---|---|---|
| A1(b) | 31.087872, 882.011285, 1450.813403 | 31.097, 881.15, 1449.2 | 31.059158 / 31.069 |
| A2(b) | 27.138273, 1797.695955, 2969.111628 | 27.169, 1794.2, 2962.9 | 27.128819 / 27.160 |

The competing Cowling estimator uses conforming P1 finite elements in log P and a self-adjoint real three-eigenpair solve. All meshes return radial node counts 0, 1 and 2. The full-GR estimator uses source Eqs. 49–52 with coupled metric and shear, a central regular RW line, an exterior outgoing RW line, and zero tangential traction at both shell boundaries. Metric line and traction matching give the two-by-two local determinant. Three interior resolutions, compactified exterior collocation and independent exterior complex ray give 32 local solutions. The first adaptive core integrator introduced frequency-dependent solve noise at the w root. A fixed geometrically graded RK4 core mesh made the finite residual differentiable at that numerical scale; coarse-to-fine and two-exterior results appear in the recorded data. No complex t-mode lifetime is inferred. The external reference does not provide global mode counts.

Table 3 A2(b) gives 9119.13825 / 9119.13834 Hz for fluid / solid and 71.5778249 / 71.5778266 µs. Our matching results are 9104.781506 / 9104.781593 Hz and 72.2195762 / 72.2195778 µs. The computed solid minus fluid frequency change is +0.00008665 Hz, compared with the published +0.000090 Hz; this difference shares the same background and discretization and is not an accuracy estimate for the absolute result. SA Table 2 rounds the A2(b) fluid row to 9119.139 Hz and 71.577816 µs. The 0.1574% frequency and 0.8966% damping-time errors relative to Table 3 exceed the numerical method differences. Changing from straight log segments to monotonic cubic or cubic splines in the core increases the total mass offsets in both models. No parameter was adjusted to any mode.

At the reported DH pressure, the high-density RNS-A side actually has about 6.9% *lower* baryon and mass density than the crust side. Against SA Table 1 the reconstructed total mass is high by 0.153% in A1(b) and 0.207% in A2(b); radius differences are -0.0055% and -0.0274%. For A2 the earlier A-only experiment gave M=1.653613 solar masses; this fixed-pressure substitution gives M=1.653610, while the published a/b masses are 1.65241/1.65019. This difference localizes a background problem before oscillation fitting.

At a common pressure the chemical diagnostic uses `mu_B=(rho*c^2+p)/n_B` and the original RNS baryon column. At the published base the chemical difference (core minus crust) is -0.280 MeV with the thesis's four significant digits, +0.077 MeV with the finer DH Table 3. The density inversion persists. Across the inner crust the reference probe checks each joint knot interval, where the chemical difference is a four-term real exponential polynomial. Dividing out the lowest exponential and recursively bracketing its derivative partitions each interval into monotonic pieces. There are 13 / 4 equalities for the two printed sources; only 3 / 1 have positive density jumps and favor crust below, core above. The higher-precision candidate pressure is 1.509e31 dyn/cm², far below the quoted DH base of 5.374e32. These are diagnostics of two separately interpolated data sets. The primary spectrum uses the printed pressure join throughout. A pressure- and chemical-potential-matched historical join at the published base is unsupported. SA identifies a DH transition pressure and logarithmic interpolation but does not provide an authenticated joined table or an interpolation order. Reconstructing the specific historical transition prescription and central-model data remains necessary for exact validation.

## Reproduce

Run from this directory, with `PYTHONPATH` set to the repository's `python_frontend`. The three original source files are identified by SHA-256 in `reference_probe.py`. The local source archive contains `thesis.full.pdf`, `dh.pdf` and `eosA`. The remote publication carries parsers, numerical results and commands. The RNS source table also exists as `tables/rns_source_eos_eosA` in the previous verified REPAIR archive.

```bash
export OPENBLAS_NUM_THREADS=1
inputs=(--thesis "$INPUTS/thesis.full.pdf" --dh "$INPUTS/dh.pdf" --rns "$INPUTS/eosA")
python3 -B reference_probe.py "${inputs[@]}" > cowling_results.json
python3 -B reference_gr.py "${inputs[@]}" --output full_gr_results.json
python3 -B splice_probe.py "${inputs[@]}" > splice_results.json
```

Local versions: Python 3.12.3, NumPy 2.4.2, SciPy 1.17.0, pdftotext 24.02.0. Calculations use c=299792458 m/s, G=6.67430e-11 SI, nominal solar GM=1.3271244e20 m³/s². Published tables, weak form, convention, core interpolation sensitivity and splice assessments have distinct roles in this comparison.
