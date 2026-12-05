# Native vs Python closure comparison (LA1/LA7)

Status: **PARTIAL — source-level equivalence only; native numerical comparison NOT_RUN** (no compiled native fixture integration, no one-sided profile export).

## Source modules read
- `oscillation_source/solutions/src/modes/ns_maxwell_cowling.f90` (module `ns_maxwell_cowling`, blob ce4fac8…, matches DAG pin)
- `oscillation_source/solutions/src/modes/ns_cowling.f90` (`cowling_rhs_point`)
- `python_frontend/compose_cowling/maxwell.py` (`_cowling_rhs`, `_interface_transfer`)

## RHS (both implementations, state order [W,V], ell=2 hard-coded L=6)
qterm = A·V + ν'·W, A=(ωr/c)²e^{λ-2ν}
dW/dr = qterm/χ − 6 e^λ V ; dV/dr = 2ν' V − e^λ W/r²
⇒ M = [[ν'/χ, A/χ−6e^λ],[−e^λ/r², 2ν']], **tr M = ν'(2+1/χ)** — matches the DAG's assumed ODE. Single χ; no composition variable; square 2×2 system. No mismatch found.

## q-to-r (native, from `phase_rhs`)
dr/dq = P / ((ε+P)·ν') ⇒ dy/dq = (dy/dr)·dr/dq (requires >0). Explicit definition of q inside `background_at_q` was **not** inspected; only the chain rule as coded is verified.

## Interface (Python)
q_o = (h_i/h_o) q_i; slow: W_o=W_i; rapid: W_o=W_i+(q_o−q_i)/ν'. Consistent with det T = h_i/h_o. Native interface transfer code in `ns_maxwell_cowling.f90` lines ~66–91 was not compared line by line.

## Chi usage
Source uses one χ in the matrix. χ_eq (in h'/h) is not an input of the implemented system, so the chi_ad/chi_eq reduction is **verified only as a synthetic identity**; whether the actual background satisfies h'/h=−(1+1/χ)ν' with the same χ is a barotropic-closure hypothesis, not tested on source data.

## Numerics
- Transcribed Fortran formulas vs Python matrix: max relative difference 0.0 at 5 random points (cross_validation_results.json).
- Native vs Python profile/step/tolerance refinement: NOT_RUN.
