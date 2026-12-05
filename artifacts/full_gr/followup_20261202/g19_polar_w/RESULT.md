# G19 installed public KR3 polar disk and componentwise envelope

The G14 spectral record `spacetime_polar` uses the first radial benchmark from the same audit. The energy-density polytrope has n=1, K=100 km² and central epsilon/c²=3e15 g/cm³. The polar perturbation has ell=2, equilibrated response, exp(-i omega t), vacuum surface and the retarded right upper ray, with k=GM omega/c³. Read `artifacts/full_gr/G14/finite_audit.py` and its committed JSON. That source uses the published paper for the formulation only. The independent numerical reference at GL6 N=144 is 0.5028648005165515 − 0.2644585095590341 i on this local star.

The three saved public receipts have runtime-source SHA-256 `e92c4171d20c76db8fe8c702916b953d6082ab1f67eab7cedb229b370590cd2d`, identical to the integrated wheel installation. The integrated wheel SHA-256 is `6e57fa8840da71234bc5af8a814234529892048ba7c5eb08c061a093e27d3f9c`. The final envelope was also rerun in that installation. The historical G16 KR3 background summary and new baseline summary match exactly on every field except the source-dependent identity hash. Both have R=8.861494818033414 km and geometrized M=1.8699866703141343 km. The full-GR frequency solve used the same off-center seed for three separate solves within the pre-existing radius 0.008 window. N=4,8,16 levels plus off-grid guards were computed on the parent and a multiplicity disk.

| Public run | Re k | Im k | Disk count/recovered | Operator evaluations |
|---|---:|---:|---:|---:|
| Baseline collocation | .502864800564282 | −.264458509582096 | 1/1 | 124141 |
| Primary complex ray | .502864800565831 | −.264458509549066 | 1/1 | 145451 |
| Changed center, surface, match, tolerance and collocation grid | .502864731657634 | −.264458427734810 | 1/1 | 108102 |

All three relative component errors against G14 GL6 meet the original 0.001 per-component target. Baseline absolute differences are 4.7730e−11 and 2.3062e−11 in k. Each root also passes the public independent outgoing-path validation. The public fields record ambiguous family identity and unresolved automatic damping.

The installed matching operators were then polished separately for the G16 one-factor and joint variations. The numerical budget uses separate background, center and surface pairs; an integrator refinement and a displaced matching point; independent exterior ray and grid refinements; the joint signed interaction; maximum post-correction residual/derivative; and the existing 64-epsilon finite-pencil roundoff estimator. There are no material interfaces or discretized EOS tables. The anchor is locally simple under the existing fixed-frame sensitivity tests. The measured/estimated component sums are 0.01104882 and 0.01312949 rad/s against targets of 80.6183 and 42.3975 rad/s. Halving the surface cutoff contributes 0.01104689 and 0.01312153 rad/s, dominating both. The G16 decision returns an empirical five-indicator amplitude damping-time interval of [23.5862876, 23.5863606] microseconds. This is a research-level finite variation envelope at this counted root. The scoped numerical anchor has an independent reference, counted installed candidate and envelope. No family/subfamily or overtone label follows from these data.

From a separately installed environment with PYTHONPATH unset, pass absolute paths for the tracked cases. The earlier script wrapper initially indexed the returned SpectralResult as a dict. The final script uses its public as_dict() serializer and every listed run exited zero.

```bash
for profile in baseline alternate cutoffs; do
    python "$evidence/public_replay.py" --g14 "$repo/artifacts/full_gr/G14/finite_audit.json" --profile "$profile" --out "$evidence/$profile.json" || exit 1
done
python "$evidence/local_envelope.py" --matrix "$repo/specs/full_gr/error_budget_matrix.json"
```
