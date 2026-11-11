# Endpoint-frame and holomorphy audit (LA11) — source-based

Declared parameter: **zeta := omega^2** (complex), distinct from metric `lambda`. Source evaluates only real `omega>0` (`real(wp)`, guards `omega<=0 -> return`). Complex zeta is therefore a **formal continuation of the source formulas executed in Python by `run_la11_local_validation.py`; no native code path exists for it.**

## Layer RHS (re-read from `ns_cowling.f90::cowling_rhs_point`, `ns_maxwell_cowling.f90::phase_rhs`)
M = [[nu'/chi, A/chi - 6 e^lam],[-e^lam/r^2, 2 nu']], A=(omega r/c)^2 e^{lam-2nu}. M depends on zeta only through A, **linearly in zeta ⇒ entire** (formal). Native applies dr/dq = P/((eps+P) nu') (requires >0); the chain factor is zeta-independent. Native also requires ell=2, 0<chi<=1 (real checks).
- Locally uniform L1 in r: holds for r in [r0, r_t] and [r_t, R] **given smooth tabulated coefficients**; `background_at_q` interpolation smoothness **not inspected → NOT_ESTABLISHED for the real background**.
- At r=0 the entry -e^lam/r^2 is not L1: the center is a regular singular point, handled natively by a finite-r0 series vector, not by the L1 theory.

## Center frame (`ns_center_state.f90`)
Native vector (ell=2): W=a r0^3, V=-a r0^2/2 — zeta-independent, nonzero, dimension 1 ⇒ constant, hence holomorphic and full rank. It is only the leading Frobenius term at r0>0: synthetic refinement shows D(zeta) changes with r0 (relative diff vs r0=7.5: 6.5e-5, 1.6e-5, 3.8e-6, 7.7e-7 for r0=120,60,30,15 m, ~r0^2). So the native frame is **not an exact endpoint frame**; the truncation error is zeta-dependent and unquantified for real configurations.

## Surface frame (`ns_surface_residual.f90`)
Raw boundary form b1 W/R^3 + b2 V/R^2 = 0, b1=R nu'>0, b2∝zeta. Line [-b2/R^2, b1/R^3] is polynomial in zeta and nonzero for every zeta (b1>0) ⇒ full-rank holomorphic dimension-1 frame, **including zeta=0**. The native residual is divided by Euclidean norms of b and z — **non-holomorphic, conditioning/diagnostic only**.

## Interfaces (`ns_interface_transfer.f90`; transcription test max rel diff 1.9e-16)
- slow (≡ theta=0): W_o=W_i, V_o=(kappa q_i − nu' W)/a. Graph T has T21 = (kappa−1)nu'/A, **pole at zeta=0**; det T=kappa. Native rejects a<=0 (no implicit fallback) — undefined at zeta=0 and for zeta<0.
- rapid (≡ theta=1): T=[[kappa,(kappa−1)A/nu'],[0,1]] — entire, det=kappa, holomorphic invertible on all zeta. Native also rejects a<=0 even though the map extends.
- theta in (0,1) is a research algebraic family only (not source-implemented, not a rate).

## Verdict
Holomorphy contract **not fully satisfiable from source**: complex-zeta path absent; center frame truncated; background regularity unverified; slow T singular at zeta=0 (implicit form required there). Stop at first failed implication per handoff; synthetic conditional results are recorded separately.
