# Research solver user guide (production-v1, scoped candidate)

## What is computed

Static spherical nonrotating isotropic perfect-fluid TOV, cold equilibrium barotrope, Gamma1=Gamma_eq, metric signature (-,+,+,+). Relativistic polar Cowling perturbations hold the metric fixed, ell=2, positive real f/p1 candidates. A declared smooth representation or at most one sharp Maxwell jump is supported; zero crossed jumps are routed as smooth. No surface layer; choose ideal slow (material displacement and Lagrangian pressure continuous) or rapid (equilibrium moving interface, traction continuous) explicitly. These are endpoint models, not finite-rate conversions. No full GR oscillations, gravitational damping/QNM, rotation, magnetism, crust elasticity, superfluid, frozen composition, finite temperature, arbitrary multi-jump or EOS generation certification.

Pressure and total energy density are SI Pa/J m^-3 or explicitly converted internal MeV fm^-3. Central baryon density in fm^-3, central enthalpy dimensionless, pressure Pa or energy J/m^3. h=integral dP/(epsilon+P); one-sided state at Maxwell coexistence must be explicit. Positive finite cutoff (h or P) is part of the physical model, not exact vacuum surface: Phi(R)=0.5 log(1-2GM/(Rc^2)) sets truncated-model time normalization, Delta P=0 imposed there. Frequency Hz is omega/(2 pi); mass nominal solar units based on GM_sun=1.3271244e20 m^3/s^2; radius km. Compactness GM/(Rc^2) differs by a factor of two from 2GM/(Rc^2). Profile W/max(abs(W)), V/max(abs(W)) in km^-1. No damping inference.

## Install and execute

Use the local candidate archive and REPRODUCE_RELEASE.md. The qualified platform is Linux x86_64 CPython 3.12.3, NumPy 2.4.2, SciPy 1.17.0, GNU Fortran 13.3.0 with system BLAS/LAPACK. Installed sources and compiler/library identities are validated; no fallback if missing. Native shared image pinned per interpreter; spawn/exec for independent jobs. Use an explicit unused run directory. Example request schema and supplied source identity receipt are in packet. The receipt is byte-checked, not a signed attestation.

```sh
compose-cowling run --config examples/production/smooth_request.json --output-dir /absolute/new/smooth --source-receipt source_identity.json
compose-cowling run --config examples/production/sharp_request.json --output-dir /absolute/new/rapid --source-receipt source_identity.json
compose-cowling run --config examples/production/slow_request.json --output-dir /absolute/new/slow --source-receipt source_identity.json
compose-cowling resume --run-dir /absolute/new/rapid
```

A request contains the actual EOS representation SHA256 (not ZIP hash), outer file path and exact nested member chain, central quantity, ell, closure, source and crossed jump counts, conversion, cutoff/time normalization, frequency interval and controls. Relative source paths resolve from config directory. The included N08 analytic fixture is test-only and does not qualify arbitrary EOS.

Python callers: from compose_cowling import run_request, run_file, resume_run, export_source_identity. Use run_file(path, output_dir=..., source_receipt=...) or run_request(config, output_dir=..., base_dir=..., source_receipt=...). The N11 semantic validator and exact source/build/config identity are authoritative, not JSON Schema alone.

## Interpret output

Read latest.json; each case points to its immutable attempt directory. result.json includes background mass/radius/compactness, modes.f and modes.p1, root and identity states, execution, receipt SHA. worker_result.json contains finite scan and raw candidates, 180/360/720 profiles, physical residuals and identity evidence. Only accepted modes receive positive frequencies; unresolved/rejected values are null with a reason. Neither a determinant sign change nor an independent eigenvalue alone proves branch identity. Known same-model seeds only. Generic new EOS or central state may produce unresolved labels even if a root exists. No global spectrum completeness or global stability theorem.

Exit 0 accepted; 2 invalid request/schema/input; 3 compiler/runtime failure; 4 unresolved or rejected science. Mixed precedence 2 > 3 > 4 > 0. Example mixed_request returns 4 (B13 p1 is unresolved); invalid unit returns 2; missing compiler returns 3. These are expected dispositions, not successful physical observables. Identical resume verifies the 13 member hashes in commit.json, actual binary/source/config/input/environment/physics identities and completed status. Interrupted or stale attempt is recomputed, original history retained. N12 batch runner offers two process-isolated independent cases; same-process native calls serialized, no raw ctypes thread-safe promise.

## Accuracy and scope

Use N09 sampled numerical error budgets for the fixed six-case cohort, not an error bar for every new star. For identified modes the target is max(0.1 Hz,1e-4 |f|), independent comparison max(0.3 Hz,3e-4 |f_ref|). Analytic smooth background target 1e-6 relative. These are finite observed estimates, not rigorous error bounds. N11 results evaluate local root estimate only; UNKNOWN/NOT_EVALUATED not zero. Separate source/model representation, surface-cutoff dependence, Cowling/full-GR discrepancy and closure error; no physical observational precision claim. N12 repeats 8 cases (six complete, two unresolved p1), 14 samples exact science, approximately 1.998x observed wall scaling, not a new ODE algorithm. B06/B11 have direct reference checks but not the full N09 16-control certificate.

Historical 40-star replay is a distinct compatibility experiment. It completed 4440 scans, 287 candidates and 80 branch decisions, with 40 candidate status changes and two branch disposition changes. Strict old migration comparator failed; M3 factor .9 p1 rejected at fixed controls, and .85 inherits missing predecessor. Diagnostic tighter mode tolerance recovers a local 3171.187749 Hz candidate but does not replace the historical result or certify the branch. See RELEASE_CLAIMS_AND_LIMITS.md. Do not interpret a missing p1 as a vanished physical mode.

Local/internal research candidate only. No project-wide or third-party redistribution clearance is asserted; preserved vendor notices and provenance are included. No public package or tag is part of this handoff.
