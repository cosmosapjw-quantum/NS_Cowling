# N12 performance and bounded batch qualification

Scope: same physical problem, same N11 execution, fixed N09 accuracy evidence. No solver kernel change, no new mode identity rule, no new DAG node. The frozen 40-star historical replay remains N13 work.

## Research R1-R10

R1. Work-to-accuracy is the complete N11 request, not the number of accepted modes. Fixed cohort B03/B04/B05/B06/B09/B10/B11/B13; B03/B04 are the matching finite-cutoff siblings. B11/B13 unresolved p1 retained, with all numerical candidates and profiles.

R2. C17/C20 historical receipts record a separate 40-star workload, 4440 shots, 287 candidates. C19 serial 65.015313 s, C20 serial 48.677465 s and 2-process 24.820273 s were single observations, not this cohort's performance baseline. Use repeated measurements instead. Nowak and Gebauer, A New Test Frame for Ordinary Differential Equation Solvers (1997), emphasizes work at prescribed accuracy. Dolan and More, Benchmarking Optimization Software with Performance Profiles (2002), distinguishes failure from a short successful solve; this node uses paired finite samples rather than a population performance-profile claim. GNU time and Python resource documentation define individual resident-set and process accounting measures.

R3. Three different comparisons: raw scientific byte/semantic identity across configurations, finite independent reference agreement at fixed physical model, and timing. Source/binary identity kept separate. A candidate cannot be faster by omitting unresolved roots, reducing profile resolution or changing a frequency window.

R4. Three bounded candidates: exact same-state native source evaluation reuse, same-phase batch evaluation, and independent case process scheduling. Only process scheduling is integrated here; state reuse and batching are diagnostic microprobes, not a new production candidate. No changes to N11 dispatch, numerical methods, or accuracy gates.

R5. For independent cases with per-case costs t_i, ideal work W=sum(t_i); for p workers, a lower bound on compute-only makespan is max(max(t_i),W/p). Actual elapsed includes process setup, cache validation, source/geometry, numerical search/profile/identity, synchronization, logging and receipt validation. Ratio of medians is a wall-time comparison; CPU time and RSS separately constrain economy. The same phase (h, side), source state and binary are necessary for exact query reuse; the two Maxwell traces cannot share a cache key. Wolfram algebra cross-check returned p(a+T)/(ap+T) for (a+T)/(a+T/p), with undefined-symbol warning; not a fitted performance model.

R6. Review counterexamples: workload drops, nonzero science exit 4 parsed as environment error, simultaneous DVODE threads, stale receipts, missing data. No native independent reviewer dispatch exposed; same-context review only.

R7. Actual pilots B05 and B09 in 1/2 processes; exact raw scientific results. Separate cProfile and source query microprobe of real profile coordinates; diagnostic times excluded from official repeated samples.

R8. Retain original native scientific algorithm. Evaluate 1/2-process configurations with 7 paired repetitions, alternating order (1 then 2, 2 then 1). Conditional scaling support criterion: every paired serial wall exceeds parallel, IQRs do not overlap, ratio of median walls at least 1.10, and exact science. This criterion is descriptive, not a significance test. No separate numerical algorithm candidate selected, so 14 prebuilt rather than 28 samples.

R9. Source-lock, actual N11 runtime code digest, actual native binary and cache key, request and input archive hashes recorded. Stage wall from receipt: build check and worker execution; residual outside those stages contains imports, orchestration, receipt validation, I/O and other overhead and must not be labeled pure I/O. Profile reports instrumented cumulative and exclusive function times. Record per-case GNU time user/system and max RSS, aggregate child CPU delta, sampled sum of process-tree RSS (100 ms; shared pages can be double-counted; not exact physical memory peak), host load/CPU/PSI/available RAM and swap. The cumulative RUSAGE_CHILDREN max RSS field is a high-water mark, not a per-repeat memory measurement.

R10. Evidence complete only if the exact cohort, 14 samples, cold build/run, raw candidate disposition, reference checks and restart receipts are present. N13 still owns release decision and full historical replay.

## Coding C1-C10

C1. Checked local and remote N11 head, prior backup hashes, isolated worktree. Fixed cases and original scientific lock.

C2. Inspected C17/C20 scripts and N09/N11 receipts. New campaign wrapper uses existing N11 run/resume per case in independent OS process; no historical source edits.

C3. Implemented scripts/benchmark_production_solver.py, fixed request file, raw timing and process tree monitor, deterministic per-case accounting.

C4. One numerical worker per case; two concurrent independent cases maximum. BLAS/OMP/MKL threads all 1; no simultaneous calls into a single DVODE instance. No host service or other researcher workload changed.

C5. Initial red missing-runner test. One bounded repair episode: scripts/compose_cowling.py shadowed installed package; corrected explicit import path. GNU time included a diagnostic line for expected science exit 4; used quiet numeric timing format. B10 N09 middle sampling (geometry=2049,source=4097) failed N11 p1 root polishing at bracket [3725,3750] Hz. Reused exact previously admitted N11 B10 sampling (geometry=4097,source=2049); unchanged central, law, surface, scan range, integration tolerances and gates. Initial run archived, not counted in final timing series. Remaining 7 cases use N09 middle controls.

C6. Focused campaign tests: duplicate/missing request/case, status/exit contradiction, changed raw candidate/build, incomplete timing, actual compiler failure/recovery, interrupted marker, exact identical resume, actual injected child exit 17. Original N11 code and historical source unchanged.

C7. Every actual N12 observable compared to fixed independent reference, with the corresponding N09 finite native sampled estimate retained where available, plus actual local root estimate. For the six N09 accuracy cases, transfer diagnostic adds absolute departure from the prior refined result to its sampled estimate and current local estimate; compare against N09 native target. Reference comparison adds current gap, reference uncertainty, prior sampled estimate where available, current local root estimate. The prior envelope is not a rigorous bound or a fresh 16-control sweep. B06/B11 are outside N09 control cohort: direct reference agreement only; unmeasured native budget stays null. B11/B13 p1 stay null with reason.

C8. Cold native build and full cold serial campaign, pilot pair, 14 prebuilt samples, actual same-identity resume, all raw timings retained. Descriptive IQR via inclusive quartiles; no chosen fastest run.

C9. Same-context review checks full per-case worker scientific payload hash, N11 marker hashes and request/build/source binding; test suite and separate profile run verify. No independent native subagent claim.

C10. Report, timing samples, equal-error comparison, complete case manifest, source identity and original evidence; exact content-addressed full archive in local backup. Git retains one actual scientific payload per case and compact complete index/timings, without repeating all input snapshots. Cleanup only task-owned worktree/caches after push and byte verification.

## Reproduce

From matching checkout with N10-qualified environment:

    export PYTHONPATH=python_frontend
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python3 scripts/benchmark_production_solver.py --output /absolute/new/N12-run

Default full mode builds privately, executes cold and pilot, then all 14 samples and resumes one measured parallel batch. Use --mode once --workers 2 for a separate new campaign and --mode resume --workers 2 with its existing directory. N11 per-case directories keep generation records; wrapper-level resume logs are latest-resume convenience files, not the authoritative history. Do not reuse an output directory for a new campaign.

Primary references: https://optimization-online.org/2001/03/300/ ; https://www.gnu.org/software/time/manual/html_node/Memory-Resources.html ; https://docs.python.org/3/library/resource.html ; https://scispace.com/papers/a-new-test-frame-for-ordinary-differential-equation-solvers-3amm46mts4 .

## Measured results

See the generated N12 timing, comparison and manifest JSON files. Values in the final result table are read from actual samples, not historical projections.

| Metric | Prebuilt 1-process | Prebuilt 2-process |
|---|---:|---:|
| Wall median (s) | 47.687212 | 23.872594 |
| CPU median (s) | 46.170120 | 43.833542 |
| Sampled aggregate peak RSS median (MiB) | 294.085938 | 477.628906 |
| Wall min / max (s) | 46.231646 / 49.693421 | 22.402362 / 25.615073 |
| Wall IQR (s) | 1.943941 | 1.763496 |

Median-wall ratio 1.997571415; paired median ratio 2.024678302; seven paired comparisons and nonoverlapping IQR support conditional scaling. CPU variation is not evidence of a new numerical algorithm. Cold build 4.632747 s, cold prebuilt-run component 43.428713 s, sum 48.061460 s. No host settings or other workloads changed. Host was not idle; actual load and memory pressure are recorded.

Every one of 14 full prebuilt samples retained all eight cases, exact science payloads, 6 accepted cases and 2 unresolved cases (B11/B13 p1). Per campaign: 2152 sampled frequencies, 44 candidate dispositions, 43 locally admitted candidates; these are not total determinant evaluations. Six N09 cohort cases contribute 23 previously budgeted observables; B06/B11 contribute 7 direct-reference-only comparisons and do not receive new N09 integrated uncertainty certificates. Maximum observed frequency comparison fraction 0.09206455 (B10 p1); maximum over all quantities 0.83263205 (B10 mass). All measured accepted observables meet their numerical comparison targets, with the distinct uncertainty scope retained.

Actual profile diagnostics: B09 instrumented execute 8.151585 s, EOS preparation 6.4228 s inclusive, profile construction 0.8648 s inclusive, sharp-window search 0.6406 s inclusive. Inclusive times overlap. 2520 native source-state queries, 1247 distinct phase-local keys, 1273 duplicates; scalar/reuse/batch medians scalar: 0.485682830 s, same_state_reuse: 0.213437133 s, phase_local_batch: 0.001332974 s; all arrays exact. These microprobe timings are not whole-solver speedups. Keep baseline scientific kernels; use measured two-process case scheduler.

Identical resume: 5.009152 s, 0 executed / 8 reused, including unresolved results. Six focused N12 tests passed. N11's earlier 351-test suite was not rerun because scientific/public API source is unchanged; actual N12 full runs and focused tests are fresh evidence. Complete raw evidence archive has 3640 logical files and 1081 unique blobs, plus independent accounting-test archive.
