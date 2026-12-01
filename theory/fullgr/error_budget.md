# G16: componentwise frequency accuracy, not spectrum certification

## Contract and derivation (R1–R7)

Use the declared physical domain: EOS identity and central enthalpy, surface
policy, closure, parity, ell, retarded outgoing condition, branch sheet,
local root anchor, asymptotic time normalization, and exp(-i omega t).
The numerical controls are separate from this identity. Here
k=GM omega/c^3, f=Re(omega)/(2 pi), and amplitude e-folding time
tau=1/abs(Im(omega)) only when the sign and accuracy are resolved.
The model uncertainty is not a numerical error and is not set to zero.
Full excitation residue, global mode labels, and completeness are not
established by a local matching residual.

For an analytic finite matching matrix A(k), at a simple root k0 let
A(k0)v=0 and u^H A(k0)=0. Linearizing A(k0+dk)(v+dv)+dA v=0
and multiplying by u^H gives

    dk = -u^H dA v / (u^H A'(k0)v) + higher-order terms.

This requires a simple isolated root, nonzero derivative pairing and
sufficiently small perturbation relative to the local separation and
nonlinearity scales. For unit vectors in a specified matrix frame the
absolute first-order operator-norm sensitivity is 1/abs(u^H A'v).
The norm and perturbation class matter: changing the frame does not
preserve a numerical condition number for arbitrary untransformed noise.
See Guettel and Tisseur, *The nonlinear eigenvalue problem*, Acta Numerica
26 (2017), DOI 10.1017/S0962492917000034, section 2.7, Theorem 2.20,
for the simple nonzero eigenvalue condition number with perturbation
weights. This is finite-dimensional local theory, not a theorem bounding
the stellar continuum BVP error. The original Cowling conditioning and
run-contract implementation at the historical commit is an architectural
reference, not a full-GR validation oracle.

For an analytic scalar determinant D with a simple zero, a small change
gives dk=-dD/D'. Under nonvanishing analytic rescaling Dtilde=gD, the
zero and first-order shift at the zero are invariant if perturbations
transform consistently. Away from the zero, Dtilde/Dtilde' =
D/(D'+(g'/g)D); residual magnitude and finite Newton correction generally
change. The actual scalar fixture D=exp(a(k-1))(k-1) demonstrates this
with exact correction -epsilon/(1+a epsilon). For the near-defective
matrix [[d,1],[e,-d]], the positive eigenvalue shift is
e/(sqrt(d^2+e)+d), whose linearization e/(2d) fails for e comparable
with or larger than d^2. At d=0 the shift is proportional to sqrt(e),
not e. The campaign evaluates both cases and rejects a Jordan block
and a near-double-root diagnostic. These are method tests only.

The local SVD derivative diagnostic fixes column scaling at the
candidate and checks a real centered difference, half step, imaginary
direction, rank gap, curvature, and a declared trust radius. It is a
finite screen, not certified isolation. The roundoff estimate is a
heuristic 64 machine-epsilon times the scaled matrix norm over the
derivative pairing. The 16/40/80 digit precision check uses the same
N=64 exterior collocation grid, independent mpmath assembly and LU,
then converts the Jost vector to binary64 for the first-order
matching correction. Agreement after conversion cannot certify
80-digit whole-star roots; interior and matching remain binary64.

## Budget and accuracy decisions (R8–R10, C1–C10)

The frozen matrix specs/full_gr/error_budget_matrix.json uses the
original SPEC section 5 accuracy targets: ordinary fluid/radial
max(0.1 Hz, 1e-4 abs(f)), low-g/interface max(0.001 Hz, 1e-4 abs(f)),
fluid imaginary rate 1%, w-like Re and Im each 1e-3 relative.
The same-model background target is 1e-6 relative M,R.
For each component and coordinate, record the absolute paired shift,
or a named estimate with provenance. Single-factor perturbations
separate center, surface, interior, exterior and background where
possible; a combined perturbation minus the signed single-factor
sum screens interaction. Local polishing and roundoff are estimated.
Analytic EOS representation and inapplicable sector terms are explicitly
NOT_APPLICABLE, not zero-valued measurements. Missing measured terms
are UNKNOWN/null. Sum known nonnegative contributions without an RSS
independence assumption. Total is null if any required term is unknown.
The sum is a finite empirical indicator, not a conservative proven
bound or statistical confidence interval. The 5x factor screens sign;
require the complete empirical indicator to meet its target and the
imaginary interval not to contain zero before reporting an e-fold time.
For radial lambda=(omega R/c)^2 screen the signed interval before
taking square roots. Spherical ideal radial oscillations have no
gravitational radiation damping by symmetry, not a claim about
all other dissipation mechanisms.

Independent-reference comparison is a separate axis. Verify the
model, units, closure, normalization, outgoing condition and root
anchor. Compare each resolved coordinate to max(target, observed
reference uncertainty). Low-resolution compatibility is not target
accuracy; partial, incompatible or contaminated references are retained.
G14 GL6/LD shares a background and physical model; G15 finite causal
waveforms share the model, but window scatter and partial extraction
limit independent resolution. Neither is a statistically independent
noise sample. Cowling versus full GR, EOS changes and different
interface conversion laws change the physical problem.

## Actual finite results

All rates and component sums below in rad/s (imaginary rates in s^-1).
Local roots retain unclassified branch anchors, not global labels.

| branch | f (Hz) | Im omega | known Re sum | known Im sum | decision |
|---|---:|---:|---:|---:|---|
| KR3 axial local | 10501.354347 | -33859.567122 | 3.0072e-6 | 2.0980e-6 | empirical Re/Im resolved on selected controls |
| KR3 fluid A | 2869.792591 | -9.231656281 | 4.8865e-5 | 5.3044e-8 | empirical Re/Im resolved on selected controls |
| analytic low-g | 101.728237 | -2.39625e-10 | 1.6820e-6 | 4.3959e-11 | incomplete budget and Im target missed |
| analytic high-p | 11171.520448 | -8.43664e-10 | 0.260946 | 4.3669e-7 | incomplete budget; even partial Im interval contains zero |
| analytic high-axial | 21289.844783 | -50076.401445 | 8.8743e-5 | 8.0436e-5 | historical G12 comparisons only; unknown isolated contributions |

KR3 axial exterior path dominates the measured sum; KR3 fluid A
surface control dominates Re (4.8739e-5). The respective empirical
times are 29.53375 microseconds and 0.108322924 seconds. G14 fluid A
reference agrees at the target; G15 time-domain fluid real and axial
complex estimates are compatible at their own lower resolution, not
independent certification at the tighter target. G15 fluid damping
remains unresolved. The KR3 M,R paired relative variation is 4.44e-16
(not a continuum error bound).

Low-g Im target is 2.39625e-12; the known sum is already 18.34 times
larger. Background, center, interior and interaction are unknown.
The partial sign screen does not cross zero but the complete interval
is null. G16 therefore supersedes G12's conditional damping-time
estimate for integrated accuracy; it does not invalidate that
historical finite calculation or imply instability. High-p surface
variation alone changes the imaginary rate by 2.1381e-7, and the
partial screening interval spans zero. Its precision ladder does
not resolve this surface/conditioning error. High-axial reuse of G12
does not provide a fresh analytic derivative or all isolated terms.

For the near-neutral KR fixture the independently located central
density is 5.662802687529674e15 g/cm^3, not a certified stability
threshold. On that fixed density the 64/128/256 FE lambda values are
2.16707e-7, 5.42833e-8, 1.35891e-8; the degree-24 independent Ritz
value is -1.08377e-14. The empirical signed screen is
[-2.57827e-7, 2.85006e-7], hence NEUTRAL_UNRESOLVED and no growth time.
The normalized FE eigenresidual worsens near zero, where its
normalization becomes small. For n=8 KR3, FE512 f=29071.70224 Hz
versus G12 phase f=29055.25186 Hz; 16.45038 Hz difference exceeds
2.90717 Hz target. This is an actual TARGET_MISSED case, not
a root-search or completeness failure.

For the same-law two-jump CSS radial cases, slow and rapid conversion
give f=4198.993713 and 2585.137168 Hz. Paired combined
center/interior refinement shifts are approximately 5.98e-9 and
3.88e-9 Hz. The difference between conversion laws is model
selection, not numerical error. Separate contributions remain
unknown. Interface polar eigenfrequencies were not calculated;
G09 fixed-frequency response is not an eigenvalue.

## Execution, provenance, remaining limitations

The final campaign has 42 cases and 190476 counted evaluations:
actual production/operator columns, TOV RHS, FE quadrature,
independent reference and mp collocation nodes, and analytic fixtures.
See allocation.json for accounting and resource receipts. Default S
8 GiB preflight exceeds 50% of available memory; the actual run
uses a serial worker, one BLAS thread and 2 GiB virtual-address limit.
The initial audit failed on a precision-result field name. Attempt 2
hit the 200000 evaluation cap during layered radial work; it completed
the independent near-neutral density locator, which is retained with
its source hash in neutral_fixture.json and attempt2_partial.json.
The final bounded repair reuses that fixed-density checkpoint and
recomputes the FE/Ritz values; its count excludes the earlier locator
and failed attempts. No tolerance was relaxed. The attempt history
is not claimed to fit the single-campaign cap.

The first module-red test was a missing import, not a behavioral
failure. A subsequent real test exposed conflation of compatibility
with disagreement for a low-resolution reference; it was corrected
and rerun. Seven focused tests and 255 focused+regression tests
passed. No native code changed; previous native artifacts were
verified and reused. G02/G03 full test suites were not rerun.
No fresh-context reviewer dispatch was available; C9 is scoped
same-context audit, not independent review. Literature is limited
to source text/metadata; no fresh PDF byte or rendered page claim.
No full-star arbitrary precision, rigorous error bounds, global
root count or universal family identification. No release promotion.

Replay from repo root with verified prior native backups available:
    PYTHONPATH=python_frontend:. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 artifacts/full_gr/G16/finite_audit.py
The saved neutral fixture is an intentional input; the raw attempt
and its hash are retained. For release consumers G18/G19: inspect
each AccuracyDecision, reference axis, unknown term and model scope,
rather than interpreting node PASS_SCOPED as universal accuracy.
