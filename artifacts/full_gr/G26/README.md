# G26 execution — two-current neutron-star modes

**PARTIAL_SCOPED.** The locked/decoupled limits, interface conditions and eigenfield continuation passed for the specified experiments. The published model-A frequency comparison misses its numerical screen on eight of nine rows. G28 still depends on a passed G26. No new node is ready under the frozen dependency graph.

| Criterion | Result | Measured scope |
|---|---|---|
| AC-G26-01 | PASS_SCOPED | Two decoupled polar roots, separately locked one-current control, G03 one-fluid EOS/characteristic on 97 points, independent relative-mode variational calculation. |
| AC-G26-02 | PARTIAL_SCOPED | All 3 temperatures × 3 counter-modes computed from Fig. 3 profiles and HHJ/TOV reconstruction. One nominal row inside the mesh + ordinate + rounding diagnostic; zero within table rounding alone. |
| AC-G26-03 | PASS_SCOPED | Hard coupled contact with metric and outgoing conditions; thermal core/shell contacts and rank loss in a separated model. The thermal-shell ordinary outgoing residual at the reused frequency missed its target. |
| AC-G26-04 | PASS_SCOPED | Genuine outgoing polar pairs, current-kinetic partitions, sampled overlap assignment refined at the ambiguous crossing interval; independent conservative radial branch exchange with a discrete positive gap. |

In the synthetic stratified KR3 core, the two local polar poles at relative sound speed 0.2c have dimensionless frequencies (GMω/c³) of 0.112434159 − 0.0000566338i and 0.115197185 − 0.0000009614i. Relative motion carries 1.188% and 97.745% of their fluid kinetic diagnostics. Under relative sound-speed continuation, the lower branch changes from 98.76% to 0.84% relative motion. The midpoint at 1.015 times the uncoupled crossing speed resolves the ambiguous discrete overlap assignment. A local pole test does not establish the full complex spectrum or a precision bound for weak damping.

The largest model-A mismatch occurs for sf2 at 31.6 MK. With R=12.17 km, the calculated cyclic frequency in c/(2πR) is 2.14074 and the published value is 2.2203. An independently motivated radius/crust choice gives 2.18441. The original entrainment and crust tables, including their interpolation rules, remain the material input needed to distinguish production-model error from a reconstruction shift. A finite mesh comparison cannot bound that systematic.

## Reproduction

The [theory](../../../docs/full_gr/theory/superfluid_modes.md) defines the current, units and field conventions. Follow [reference](reference/README.md) for generating model-A coefficients and [radial](radial/RESULT.md) for the benchmark matrix. [Coupled](coupled/README.md), [thermal regions](interface/README.md) and [tracking](tracking/README.md) contain the stellar equations, measured runs, limitations and local replay commands. The cold analytic material audit is in material/audit.py. Installable modules and both native Fortran sources are checked by verification/check_install.py outside the source checkout.

Run the current execution validator from a Git checkout using the command below. It verifies the frozen DAG, predecessor evidence and this node's recorded source/evidence hashes. The pytest suite checks software behavior. Scientific comparisons and their failures are stored separately in the results above.

    python3 scripts/validate_full_gr_epoch.py
    PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_superfluid_modes.py

## Work and coverage

The S proposal specifies 64 cases, 200,000 operator evaluations, at most two processes and 8 GiB per campaign. The coupled solver records 95,538 block-stage/build/exterior/background units in its initial campaign. The targeted null normalization replay, six profile reconstructions and two midpoint roots bring the subtotal to 131,286 on that convention. Radial FEM meshes and shooting use 38,868 sites/RHS calls. The source reconstructions record 10,131 TOV RHS calls and 7,200 scalar beta-equilibrium solves. The thermal run records 4,723 operations before retries are included; the radial tracking and cold-material audits have separate counters. Matrix stages propagate several columns. These heterogeneous counters, development retries and unmetered process memory do not certify an aggregate S resource pass. No benchmark row was removed from the scientific assessment for exceeding its error screen.

| Frozen research/implementation stages | Evidence and limits |
|---|---|
| R1–R3, C1–C2 | Material currents, entrainment, G03 bridge, temperature convention, immutable literature source and prerequisite records. |
| R4–R6, C3, C5–C7 | Master-function derivatives, kinetic-to-mobility construction in the synthetic core, two-fluid polar BVP and decoupled FEM/shooting controls, local flux and invalid-input tests. Original finite-temperature microscopic matrix remains unavailable. |
| R7–R8, C8–C9 | Actual polar and radial eigenfields, matching, energy partitions, ordered/swapped overlap scores, resolution and source-geometry alternatives. |
| R9–R10, C4, C10 | Thermal-domain and material identities, benchmark units and variants, evidence packet and source/result SHA-256. No thermal transport or elastic composition run in this node. |
