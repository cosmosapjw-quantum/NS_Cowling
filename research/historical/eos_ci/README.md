# Historical EOS CI and explicit campaign replay

`fortran-eos-ci.pre_unification_20261205.yml` preserves the exact workflow bytes
before the main-branch CI integration on 2026-12-05.

SHA-256: `78d0a1d253ef03878b01a54c6fd319ce35ce3682cd7c2a7fd7dfa4ee7f39e20b`

The active `.github/workflows/fortran-eos-ci.yml` now complements
`unified-main.yml` with direct native EOS regression tests and the isolated
legacy EOS generator suite. Both original SHA-256 manifests remain enforced.
The existing research-branch triggers are retained. Manual workflow dispatch
runs these same bounded regressions and additionally packages the source commit.

The historical workflow also ran five-core EOS regeneration, the configured
core-crust census and E390 cohort/grid generation automatically. Those are
research campaigns, so replay requires a separate explicit research request or
a deliberate manual replay of the relevant original command and exact inputs.
They are not enabled by dispatching the active regression workflow. The commands
and original environment settings remain in the snapshot:

- `python scripts/generate_core_eos.py build/independent_core_generation`
- `python scripts/match_core_crust.py` with its original output-root environment
- `python scripts/build_e390_03a_core_only.py build/e390_03a/core_only`
- `python scripts/build_e390_03b_crust_only.py build/e390_03b/crust_only`
- `python scripts/build_e390_03_ddrmf.py build/e390_03/ddrmf`

The old full frontend collection is covered by `unified-main.yml`. The active
EOS workflow does not install the legacy distribution over the main
`compose_eos` package: its tests select the legacy source explicitly through
`PYTHONPATH` and assert the imported package location. Installation failures are
fatal. The historical snapshot is an archival record, not an executable current
workflow or an endorsement of its previous soft-failing installation step.

This CI change does not change research epoch statuses or scientific claim gates.

## Historical source checksum manifest

`SHA256SUMS_v4.pre_unification_20261205.txt` preserves the exact manifest from
merged-history commit `f6d390af783c763f85fec682c2f60daa321c8bdd`, before the
final integration checksum refresh. It contains 16863 entries and 2681527 bytes.

SHA-256: `7274f38f73dbe111ef908d1ecb02b91282bd49fb29aadb50b32f576a37c9da9d`

The final integration refresh of the active root `SHA256SUMS_v4.txt` must retain
this same path set and update the hashes to the integrated bytes. The original
manifest above remains historical evidence; it must not be rewritten to claim
that current integrated sources reproduce the old checksums. The final check of
the active manifest is recorded separately in
`artifacts/integration/20261205/VERIFICATION.json`.
