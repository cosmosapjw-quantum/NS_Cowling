# RKTE NS_COWLING — installable research code

One installable stellar package: latest committed NS_Cowling EOS/TOV/Cowling/full-GR APIs, Internal15 thermochemical/neutrino/moving-cell additions, AngularNC extension, and independently qualified legacy NS_URCA analytic model.

Version: `2026.12.5`. Application section: `30`.

## Install and run

Use Python >=3.11 on Linux/WSL. The package contains the recovered numerical sources and inputs. Native programs are compiled in a writable experiment directory. The original numerical engine language is preserved.

```bash
python -m venv .venv
. .venv/bin/activate
python -m pip install .
rkte-ns-cowling doctor
rkte-ns-cowling init experiment
rkte-ns-cowling build --workdir experiment
rkte-ns-cowling check --workdir experiment
```

The equivalent module entry point is `python -m rkte_ns_cowling`. `init` refuses to overwrite an existing experiment. Checks and program output are saved under `experiment/logs/package/`. `info` lists the precise source configuration and available programs.

### Available programs

- `main`: `python package_driver.py eos`; run with `rkte-ns-cowling run --workdir experiment main -- <arguments>`.

- `eos`: `python package_driver.py eos`; run with `rkte-ns-cowling run --workdir experiment eos -- <arguments>`.

- `cowling`: `python package_driver.py cowling`; run with `rkte-ns-cowling run --workdir experiment cowling -- <arguments>`.

- `modes`: `python package_driver.py modes`; run with `rkte-ns-cowling run --workdir experiment modes -- <arguments>`.

- `rkte-bridge`: `python package_driver.py rkte-bridge`; run with `rkte-ns-cowling run --workdir experiment rkte-bridge -- <arguments>`.

- `rkte-internal-validation`: `python package_driver.py rkte-internal-validation`; run with `rkte-ns-cowling run --workdir experiment rkte-internal-validation -- <arguments>`.

- `rkte-check`: `python package_driver.py check rkte`; run with `rkte-ns-cowling run --workdir experiment rkte-check -- <arguments>`.

- `stellar-check`: `python package_driver.py check stellar`; run with `rkte-ns-cowling run --workdir experiment stellar-check -- <arguments>`.

- `full-gr-check`: `python package_driver.py check full-gr`; run with `rkte-ns-cowling run --workdir experiment full-gr-check -- <arguments>`.

- `integration-identity`: `python package_driver.py integration-identity`; run with `rkte-ns-cowling run --workdir experiment integration-identity -- <arguments>`.

- `legacy-solver`: `build/legacy_ns_urca_solver`; run with `rkte-ns-cowling run --workdir experiment legacy-solver -- <arguments>`.


## Prerequisites

Python requirements: mpmath>=1.3, numpy>=2.0, pytest>=7, scipy>=1.15.

Native/system requirements: Linux x86_64 qualified native profile, gfortran, C++17 compiler, BLAS/LAPACK development libraries, bash, flock, nm, ldd.

Optional analysis requirements: install with `python -m pip install '.[analysis]'`. Some historical campaigns require additional external data or upstream software; their original README files and explicit limits are retained.

## Integration and optimization

The application is installed as an independent distribution with its own source/input payload. Source and compiler keyed incremental builds reuse an unchanged executable; modified dependencies trigger a rebuild. No fast-math flags or tolerance changes are introduced by the launcher. Thread defaults avoid nested overthreading and respect explicit environment settings.

- See NS_COWLING_GUIDE.md, INTEGRATION_SOURCE_MANIFEST.json, PORTABLE_CHANGES.json and source_validation receipts.

- No original working repository, branch or source archive was modified.


## Physical conventions and qualification

Metric (-,+,+,+). Preserve each original module's dimensional constants and source units. FullGR uses the original canonical exp(-i omega t) convention; legacy_ns_urca uses its original exp(+i omega t) convention. No frequency/damping conversion is inferred across these interfaces.

- This is a composite export of three real Git commits, not a pre-existing merged Git HEAD; parent and file identities are explicit.

- Co-installation, successful original unit tests and API sharing do not validate a new fullGR-RKTE dynamical closure or full finite-rate stellar eigenproblem.

- Original production Cowling source-receipt and N10 runtime-profile qualification gates are retained; generic Python installation does not qualify every platform.

- Full 390-EOS/large raw SFHo input corpus and generated historical trajectories are not embedded. Original source-dependent campaigns can require additional exact inputs.

- Original source-comparison JSON, NPZ and archived outputs are labelled inputs or historical evidence. Only recorded fresh executions are counted as fresh checks.

- Cold EOS C7-C9 derivative checks are diagnostics, even when the independent C1-C6/C10/C11 hard gates pass.

- Default native builds re-enter the upstream source/library/ABI verification cache; no formula change or new native speedup is claimed.

- Original compound packages compose_eos/compose_cowling/compose_modes are installed explicitly; installing another distribution owning the same package names can conflict.


The bundled reference CSVs/logs are historical outputs. A fresh `check` receipt states exactly what was executed now. Successful installation or a finite check does not promote unresolved scientific claims. Observed package validation and any measured speed change are reported in the separate release report.


## Source and licensing

`SOURCE_PROVENANCE.json` records recovered file identities and original source locations. Original source notices/licenses are retained. Packaging does not grant a new license to third-party inputs or source code; sources lacking a license statement remain subject to the original owner's terms.
