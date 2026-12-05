# Attached RKTE NS_Cowling export: original evidence

The attachment `RKTE_NS_COWLING_2026.12.5.zip` has SHA-256
`fd2258bfd38f99e82b81d03bb6196d6d8555ee434c5fe1fc9b35d6bd45eedf3f`
and contains 18,498,094 bytes. This directory preserves its original manifests,
package wrapper, source-validation records and alternative upstream sources.
These are historical records from the earlier composite export, not fresh tests
of the merged main branch and not the current execution commit identity.

`IMPORT_MAP.json` maps each imported archive member to its repository path,
original hash and adopted hash. Exact source copies are distinguished from the
small source-resolution/provenance adaptations. `comparison.json` records the
initial comparison against commit `3cfb384abdb9f285be1dad2546e0ce940f9370da`;
that comparison predates the remaining branch merges. The import map records the
later integration parent explicitly.

The active APIs remain under `python_frontend/compose_eos`, `compose_cowling`,
and `compose_modes`. The duplicated outer `src/compose_*` package tree was not
imported. `payload/upstream_variants` contains historical alternatives only.
The `package/` wrapper is retained as original packaging evidence; it is not a
second active distribution in this repository.

The newly imported `campaigns/RKTE_*` snapshots retain their original paths and
bytes. Their copied source files and inputs document historical executions;
changes to active APIs belong in the canonical directories above. The 35
campaign files whose blobs already existed elsewhere are recorded in
`archive_only_existing_blob_matches.json`.

`legacy_ns_urca` is the original independent C++ analytic benchmark, and
`package_inputs` holds source-locked SFHo/Internal11 fixtures. The full-GR
`exp(-i omega t)` and legacy NS_URCA `exp(+i omega t)` conventions remain separate.
Repository integration does not add a full-GR/RKTE dynamical closure or promote
unresolved physical claims. No new scientific campaign was run as part of this
attachment-import step.
