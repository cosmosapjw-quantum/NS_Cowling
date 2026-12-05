# G18: fixed installed-candidate validation and performance campaign

## Scientific and measurement contract

For a finite workload the question is which declared physical problems
are supported at the requested accuracy, and what work is needed to
return an admissible result. The 32 B00-B31 obligations in the original
immutable benchmark matrix are retained. The new campaign matrix maps
each to concrete representative fresh jobs, prior-only evidence, or
NOT_RUN. It is not a Cartesian sweep of EOS, ell, overtone and frequency
domains. A public rejection of a rotating or sharp-interface request is
not a verification of that physical model. For this epoch, radial mode
identity uses the signed Sturm-Liouville coordinate, while a local
radiative root uses a finite off-cut numerical contour count, recovered
multiplicity, and two outgoing paths. Global mode family, spectrum
completeness and G16 full candidate error budget are separate.

The physical identity comprises the actual EOS parameters, closure,
central state, boundary, sector, ell/m and time convention. Numerical
inputs include precision, mesh, integration and exterior controls,
frequency disk, budget, and build identity. At fixed physical identity
use the immutable SPEC section 5 Re/Im targets and a fixed reference:
comparison is to max(target, reference indicator); a lower-resolution
reference cannot be upgraded to target accuracy. For stable radial
modes the absent radiation rate is exact only in the declared ideal
spherical model. In the growing branch compare the positive imaginary
rate. The radial phase/FE discrepancy is mapped from the signed omega^2
coordinate before judging its rate or frequency. G14 independent
radius-TOV/Ritz values and G16 empirical multi-control estimates are
reference inputs, not new certified bounds. G16 axial uses partially
shared equations/implementation and is not a fresh independent
continuum oracle. G15 time-domain scatter remains a lower-resolution
independent comparison. No old Cowling speedup is transferred to GR.

Each attempt records its own result, expected and actual disposition,
source/build/config/physics hashes, solver work, wall and CPU costs,
and reference score. Failure, unsupported, missing, neutral and
diagnostic-only outcomes stay in the planned denominator. Let N be all
planned jobs, N_a attempted jobs, N_r jobs meeting the finite reference
target; report N_r/N and the number of distinct physical cases
separately. Time per matched job uses ALL job walls, including failed
jobs and validation. Never infer general throughput from parser timing,
a cache hit or an incomplete solver. For fixed repeated workloads
S_2=median(T_1)/median(T_2), not average per-job speedup. With one
short job and one long job and no interference, the ideal upper bound
on speedup is (t_short+t_long)/max(t_short,t_long), not 2.
Two repeats per schedule are descriptive, not a statistical confidence
interval or performance generalization.

Hoefler & Belli, *Scientific benchmarking of parallel computing
systems*, SC15, DOI 10.1145/2807591.2807644 (publisher abstract checked
via Exa; SciSpace record and Parallel excerpts), motivate same-workload
repetition, measured variability and reproducibility. The radial
reference uses the prior byte-locked Kokkotas-Ruoff A.18 and G14's
independent numerical reproduction. The old Cowling research guide
and native DVODE source are architecture references only; G18 uses
separate exec-process workers, not threaded calls into shared COMMON.
Wolfram context lookup timed out; direct evaluator verified the
measured median ratio and paired dispersion.

## Frozen execution

Matrix SHA256:
6474545cfefb08d334b1b9600989c12843f0007f451846d2eb9ff1792441d445.
Generated before any campaign run. Eighteen distinct case specifications,
24 scheduled jobs, 199878 reserved operator evaluations, at most two
workers. The serial0 workload also provides the pilot before allowing
two-worker execution. The 4.5 GiB allocation preflight is checked
against half the actual MemAvailable; default 8 GiB would fail.
Worker RLIMIT_AS is 2 GiB per process, not a strict aggregate resident
memory bound; actual concurrent PSS is sampled. One BLAS/OpenMP/MKL
thread per solver, separate process and output directory per job,
bounded per-case timeout, total wall/CPU checks before launches,
checkpoint after each completed job. No broadening after failure.
The serial and two-worker batches use the same prebuilt native binary
and actual inputs; no result reuse in the performance pair. The
original G17 runtime and numerical methods are not modified. G18 adds
a campaign accounting module and external driver only. Native backend
means native point kernels with Python integration/collocation.

Actual local clean sdist -> wheel -> new offline venv install using
the existing hash-locked wheelhouse; 125 runtime source/schema files
verified against checkout. Actual GNU Fortran 13.3.0 -O2; Python
3.12.3; numerical dependency versions are in the raw environment
receipt. Fortran source and binary bytes checked. Actual host AMD
Ryzen 9 5900X, 24 logical CPUs; other workloads were not suspended
or controlled. Cold build wall 1.267 s, separated from repeat timing.
The G17 public requests in the matrix derive from
examples/full_gr/mixed_request.json: radial_F from radial_stable,
axial_local from axial_pole, zero_resume from zero, dipole_public from
axial_incomplete, jump_public from radial_stable, invalid_EOS from
rejected, rotation_public from unsupported, worker_timeout from
timeout. The frozen matrix's G17 source locators name the new G18
cases, rather than exact old result IDs; this mapping disambiguates.
The matrix includes source bytes/hash and explicit copied controls.
For diagnostic direct routes default max_step_h=.01 unless specified,
native background, no silent public adapter.

## Results, limits and failures

All 24 planned jobs attempted. Final dispositions: reference matched
9 (3 distinct physical cases), diagnostic-only 5, unsupported 3,
numerically unresolved 3, neutral unresolved 1, target missed 1,
rejected input 1, deliberate worker timeout 1. Thus 9/24 reference-
matched jobs (37.5%); this is not a success rate for all physics.
20/32 obligations have a fresh representative attempt; 12 are NOT_RUN.
Four have a scoped reference-match row (B03, B04, B07, B31), eight
diagnostic-only, six attempted unresolved/missed, two rejection/
failure-only. None is a complete family verification.

Stable KR3 radial Re rate reference discrepancy 2.89154e-5 rad/s;
phase/FE screen 0.0426138 rad/s versus target 1.34291 rad/s.
Unstable radial growth rate discrepancy 3.61767e-4 s^-1;
phase/FE screen 0.473299 s^-1 versus target 16.8061 s^-1.
Neutral retains signed omega^2, no artificial zero-Hz eigenmode.
Axial local Re/Im differences from G16 are 6.48870e-8 and
3.44444e-8 rad/s, compared with 65.98196 and 33.85957 rad/s targets.
Both contour counts equal one, all root records and constraint/
residual evidence reproduced. Its new G17 API accuracy remains
unresolved; the reference-target comparison does not supply a new
complete G16 budget. All six anchored comparisons across the 1/2
worker batches have identical semantics and evidence.

Initial runner had a postprocessing defect: background summary's
vacuum_matched lives under surface, not the top-level record.
Nine valid, completed, committed public solves were incorrectly
reported as WORKER_FAILED. The original runner, original report,
log and nonzero exit are preserved. Behavioral red reproduced using
the real G17 summary; green verifies correct field and mutation.
The corrected analyzer re-read the raw commit markers and all
hashes, verified actual process exit=0 and source/build/request
identity, then recomputed the scores from the same physical data.
No physical solver was rerun and no cohort/accuracy changed.
Reconciliation succeeded and is separately timed (0.138 s).
Actual timeout remains WORKER_FAILED with evaluation count null.
The initial analysis failure must not be concealed as a clean
end-to-end run.

Raw serial group walls 14.1762, 13.9445 s; parallel group walls
14.0445, 13.2271 s. Medians 14.06035 and 13.63578 s; raw ratio
1.03114. Adding measured per-group readback/repair costs separately
gives ratio 1.03112. No clean end-to-end speedup is certified:
the raw campaign had a scorer failure. The raw two-job workload
is imbalanced (serial0 axial 11.9107 s, radial 2.21084 s);
parallel0 axial was slower at 13.978 s. Limited headroom and
observed contention/host variability make the small ratio
unsuitable for a general scaling claim. CPU totals by schedule
13.34, 14.04, 14.24, 12.98 s, and coverage 22.12 s; original
campaign wall 83.6543 s and per-job CPU sum 76.72 s.
GNU time per-job max RSS is a process-family maximum, not an
aggregate. The highest sampled concurrent tree PSS is 217175 KiB
(two workers), versus 115944 KiB for serial repeat groups.
PSS samples exclude the scheduler and are not exact maxima or
a hard physical memory limit. The raw wrapper aggregate resource
receipt includes additional orchestration/build; do not add it
to per-job costs. All-job wall sum 87.1356 s; with repair, per
matched job 9.69706 s (including failure costs).

Low-g and high-p fixed-frequency probes returned finite matching
residuals (relative SVD 8.14e-15 and 2.57e-12). Neither is a new
root, global count or damping validation. The n=8 FE512 frequency
29071.702243 Hz differs from phase reference by 16.450382 Hz,
exceeding the 2.907170 Hz goal. Keep TARGET_MISSED. Dipole COM
including gauge RHS and polar local refinement exhausted their
fixed 5000 and 6000 evaluation allowances. No frequency/label
claim for these attempts. Native CSS two-jump TOV failed with
NUMERICAL_UNRESOLVED: nonmonotone radius before any junction
trace; this is a real background-path numerical failure, not
evidence against the G09 junction theory. Root cause not localized.
Prior Python-background G09/G14/G16 evidence is not erased and
not silently substituted. Dipole/jump remain unimplemented public
adapters. No new rotating/multifluid science. G19 must distinguish
public rejection, prior scoped lower-level evidence and this
native path failure rather than claim universal readiness.

The completed zero-sector run reported 1046 operator evaluations,
verified identical reuse 0, deliberate marker interruption (original
marker preserved under a different name) forced an additional 1046
evaluations and exact result equality. This is a marker interruption
test, not an OS power-loss test. G17 stale-cache and corrupted result
tests remain regression evidence. Branch comparison reads the actual
G13 samples, without re-solving them or filling null multiplicity.
The 24 job denominator includes the resume job's three subattempts
as explicitly recorded nested actions; no counted cache hit as new
science. Known reported evaluations 174217, unknown work charged
its full reservation; raw failed counters reached 5001 and 6002
(attempted guard/column counts), so charge 188220 including three
reported overshoot counts. This is bounded accounting, not a
claim of exact total scalar work for failed processes.

## Reproduction and handoff

Run the fixed matrix from an installed local wheel with the exact
source receipt, using scripts/full_gr/run_campaign.py and a fresh
output directory, --matrix, --sha256, --output. The corrected
runner is the future replay path. The original failed scorer
run is reproduced from artifacts/full_gr/G18/attempt1_runner.py;
scripts/full_gr/reconcile_campaign.py reads its unchanged raw
campaign output and writes a corrected report without any solver
call. No hidden rerun or replacement of the original timing.
Both reports, executable scripts, matrix and actual local raw
receipts/build/distributions are preserved. G02/G03 full suites
and fresh-context independent reviewer not run; same-context
audit and targeted real counterexample tests performed.
Release and redistribution status unchanged.
