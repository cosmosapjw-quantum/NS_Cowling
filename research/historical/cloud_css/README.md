# Historical cloud CSS tail assembly

Preserved exactly from `09d27937b63727a9e6f354b4770fdffb06b24ebf` during the 2026-12-05 integration.
The source, original tests, receipts and Git history remain available. These tests
target that historical checkout; they are not the current production regression suite.

The implementation appends samples above the existing table endpoint, but does not
bind the caller's transition state to that endpoint or retain both one-sided
transition rows. Its `jump_verified` checks the analytic segment's jump identity,
not the assembled sharp interface. Its secant sound-speed check spans the join.
These are implementation observations, not a new physical validation.

Current production retains the later `match_crust_core(method="css")` contract
and explicit transition indices, phase states, source and thermodynamic checks.
The old CSS CLI/API is preserved in `source_delta.patch` and the original commit,
rather than silently replacing that contract. The separate M10 round-trip regression
is retained against the current shared native representation.

To reproduce the historical implementation, check out the pinned upstream commit
in a separate worktree and use its original tests and inputs. Original reports
remain historical evidence; this merge does not promote their acceptance labels.
