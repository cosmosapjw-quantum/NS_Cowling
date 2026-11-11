# LA11 local validation report (synthetic + source audit)

Base: PR #10 branch `research/maxwell-analytic-matching-la11-v1` @ `c53755de3bf65516e1d750fc68236717cbe12475` (fetched live; unchanged). Child: `research/maxwell-analytic-matching-la11-local`. CI not queried; **no CI PASS claimed.** No source-backed result.

## Node states
| Node | State |
|---|---|
| LA0 | PASS (clean isolated worktree; original checkout dirty by 3 untracked zips, user-approved) |
| LA1 | PASS at source level: RHS, chain rule, center, surface, interface re-read from Fortran; native binary not run; `background_at_q` not read |
| LA3/LA4 | REPLAYED: 92 collected = 90 passed + 2 skipped (`--run-slow` not run). Baseline 14 failed (NumPy 2.4 `np.trapz`, missing import) preserved; fixed |
| LA9/LA10 | REPLAYED via test suite; theta stays an algebraic, non-physical parameter |
| LA11 | **PARTIAL / CONDITIONAL**: synthetic identities PASS; actual-source holomorphy contract NOT satisfied (see below) |
| argument principle | BLOCKED (argument_principle_gate.json) |
| multiplicity | NOT_ESTABLISHED |
| LA8 | closed with BLOCKED/NOT_ESTABLISHED items |

## Symbolic identities (sympy, residual 0)
Co·T+Ci=0; det Ci=−κAν'; det Co=−Aν'; det T=κ; E_imp=Aν'·det[Tu,v]; tr M_z=tr M_y−∂_r log det G; at A=0 (generic θ<1,κ≠1) rank Co=1, stacked [Ci Co] rank 2, both det=0.

## Numerical (complex ζ, synthetic regular-center fixture)
- Basis covariance D̃/D=det A_c det A_s: error 1.0e-12.
- State-gauge: trace cocycle 1.4e-19; D_y=det G(r_m) D_z 2.8e-14; T_z=G_o⁻¹TG_i 1.1e-16.
- Match radius: D(r2)/D(r1)=exp∫trM, rel err 4.8e-14; interface factor D_o/D_i=det T, 2.9e-15.
- E_imp vs Aν'·det[Tu,v] at complex A: ≤2.2e-12 (θ=0,0.3,0.7).
- Cauchy–Riemann residual: raw D 1.6e-9 (finite-difference/ODE noise); norm-normalized D (negative control) 0.165 ⇒ non-holomorphic.
- Slow chart pole: |D_graph|·ζ ≈ 2.0487e6 constant as ζ→0.01 while E_imp stays finite (2.878e-9); at ζ=0 graph refused, E_imp evaluates. Native has no implicit fallback.
- cond₂(T̂): asymptotic log-log slope −2.0000 for x≤1e-3 (cond_2=O(x⁻²)=O(ω⁻⁴)); earlier fit over large x gave −1.45 (pre-asymptotic), preserved in cond_scaling_extended.txt.
- Winding on |ζ|=1.2e8 (360 samples, max phase step not recorded): E_imp=1, D_graph=0 (the ζ=0 pole of D_graph cancels one zero — shows the Aν' prefactor is NOT a unit inside a contour containing ζ=0); multiplying by a zero inside the contour shifts winding by 1 (negative control). Synthetic only.
- Center truncation: D varies ∝r0² (6.5e-5→7.7e-7 for r0=120→15 m).
- Native interface transcription vs research forms: slow=θ0, rapid=θ1, 1.9e-16.

## First failed implications (actual source)
1. Complex-ζ path absent (real ω>0 only).
2. Center vector is truncated Frobenius at r0>0.
3. Background-table regularity/L1 uninspected.
4. Slow T pole at ζ=0; native rejects A≤0 for both conversions.
5. Pencil/Fredholm/index gates unproved.

## Failure taxonomy
ENVIRONMENT (np.trapz) fixed; provenance/test import fixed; analyticity-domain (1–3); interface-chart (4); multiplicity-pencil (5); numerical conditioning pre-asymptotic fit noted. No theory mismatch in LA10/LA11 algebra.

## Non-claims
No physical f/p1/g labels; θ not a rate; no finite-rate/dissipative law; no source-backed TOV/Cowling claim; no zero-order=multiplicity; no argument-principle root count; complex-ζ behaviour of production code unverified; NOT_RUN: native binary, Grassmann/exterior chart computation, profile export, native-vs-Python refinement.

Protected files untouched (git diff vs base only under research/maxwell_mode_identity/).
