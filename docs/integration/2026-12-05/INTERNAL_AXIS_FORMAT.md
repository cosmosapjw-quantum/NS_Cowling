# M10 shared internal-axis fidelity repair

This is a serialization and representation repair for branch integration. It introduces no EOS equations, approximation changes, new physics admission, or numerical tolerances.

## Authority and representation

- `read_compose` and `write_compose` are unchanged. Mandatory CompOSE grid files remain authoritative when importing CompOSE.
- The existing `&metadata` group retains axis lengths, source-label bounds, selected row labels, and selected scalar temperature/charge fraction.
- An optional `&axis_values` group in the same `eos_data.nml` carries explicit multi-point coordinates. Its version is 1; fields are `axis_values_version`, `t_count`, `yq_count`, and indexed `t_values(i)`/`yq_values(i)`.
- Canonical group grammar uses one assignment per line and positive decimal indices without leading zeroes. Unknown fields, duplicate keys, duplicate index aliases, missing declared entries, unsupported versions, nonfinite values, and inconsistent counts are rejected.
- Counts are zero for absent coordinates or equal to the metadata axis length. Nonempty multi-point coordinates must increase strictly, match declared bounds, and agree exactly with both selected row label and scalar value. No interpolation or grid inference occurs.
- Singleton coordinates are represented by their existing scalar metadata. The writer does not duplicate those values in the optional group.
- Source-label bounds are distinct from local storage indices. For an explicit multi-point axis, local selection is `selected_label - first_label + 1`. Cold singleton conventions such as a grid labelled 0 and thermo rows labelled 1 remain valid.

## Tensor claims

- A CSV without local-axis columns represents one selected slice. Full coordinate metadata does not turn this into a full thermodynamic tensor.
- Full tensor CSV requires local columns for every non-singleton axis, exactly one ordered block per cell, complete row counts, and an identical density grid for every block.
- A full tensor writer requires the declared `q_full` shape. It does not repeat selected-slice values to create missing cells.
- Q1–Q7, slot-1 extras, Iphase, composition values and masks use the same selected cell. Full thermodynamic/extra tensors remain separately available.
- A partial multi-axis slice with Nadd 0 or 1 carries its selected 1D extra surface only. It does not allocate a zero-filled full extra tensor. Partial multi-axis Nadd>1 cannot be represented by the current 1D model and is rejected explicitly.
- Existing cold singleton Nadd=1 auxiliary extra views remain supported. The presence of the mandatory `q_extra` CSV column alone no longer invents Nadd=1 for an Nadd=0 table.

## Compatibility and limits

Old internal files without the optional group remain readable. Their singleton values come from scalar metadata; absent multi-point coordinates remain absent. Complete historical tensor CSVs may still carry known cell values with unknown physical axis coordinates. Historical synthetic tensors with undeclared bounds preserve their local-index convention (the old zero selection default means unspecified/first cell).

The fix does not add general-purpose Fortran namelist syntax support to the Python reader. Both writers emit the documented canonical indexed group. Older executables can read the first metadata group but cannot preserve the new optional coordinates; the new qualified source/build identity is required for the new fidelity claim.

Malformed representation produces Python ValueError or a non-ok native I/O status. These are input-contract/implementation errors, not evidence of physical inadmissibility.

## Validation evidence

- Initial unchanged-copy red tests: 12 failed, 0 skipped, including actual native false-tensor materialization and Python coordinate loss.
- Same-value duplicate alias red test: native accepted `yq_values(02)` as an alias for (2); Python rejected it. The isolated regression preserves that failure before the canonical-index correction.
- A complete EOS build and seven M10/E390 modules are run for the final source snapshot. Exact commands, compiler identity, source hashes and results are indexed in [the integration verification](../../../artifacts/integration/20261205/VERIFICATION.json). The candidate was additionally replayed after application in the qualified integration environment.
- Three existing tests depend on unstaged historical `inputs/raw_compose` RG_SLY4/RG_KDE0v1 data. Those skips are recorded explicitly and are not counted as passes.
