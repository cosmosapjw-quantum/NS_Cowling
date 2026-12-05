# Historical native frozen parity

Pinned upstream: `1b574c72d9508a9b4a117ff3f22e4ac52436adaa`. The original tests and their source delta are retained here; complete original recipes and receipts are in Git history and `data/receipts/ns_cowling/`. Replay these tests on that pinned checkout.

The current `first_law_constrained_hermite_pressure_bridge` uses interval-aware quadrature, source Euler checks and whole-interval stability certification. The historical `legacy_npphb` kernel uses the older mixed quadrature convention. Aliasing the current algorithm to the old name would not reproduce the frozen numerical contract. Current production keeps the corrected algorithm and its existing adversarial tests; this merge does not reinstate a deprecated numerical method or promote old frozen parity to current validation.
