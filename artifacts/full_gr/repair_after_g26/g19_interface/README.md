# Installed two-jump interface spectra and numerical error budgets

The G19 fixture has h_c=0.35, two ideal conversion contacts, a self-bound free surface and no surface layer. We held the complete CSS EOS tuple fixed and varied the numerical controls. The new public path consumes conversion laws in increasing-radius order. The two examples below set both interfaces slow or both rapid. All eight calls in the final wheel used the Python reference backend. Each returned a mode, and matched the separate wheel at the level of full mode dictionaries. The final wheel and runtime digests are in `wheel_identity.json`. The historical packet and its decisions remain the records of their original run.

| Law | Radial frequency (Hz) | Empirical radial half-width (Hz) | Polar frequency (Hz) | Polar amplitude lifetime (s, empirical interval) |
|---|---:|---:|---:|---:|
| slow/slow | 4198.99371299 | 0.00001758 | 2004.76811794 | 0.14765630–0.14765719 |
| rapid/rapid | 2585.13716785 | 0.00000876 | 2004.38513711 | 0.14778897–0.14778991 |

**Radial reference.** The signed positive bracket uses the public block shooting solver and its independent transfer residual. For an independent spectrum, write x=r/R, u=ξ/R, ζ=x² exp(−Φ) u, H_c=(ε+p)_c, and F=P dζ/dx=−exp(Λ+2Φ) Δp/H_c. Ideal contact matching preserves Δp. Slow conversion preserves ζ. The rapid condition preserves u−Δp/(R dp/dr) and gives [ζ]=JF with

    J = −x² exp(−Λ−3Φ) (H_c/R) [(dp/dr)⁻¹]  > 0,

where brackets mean outer minus inner. Integrating the self-adjoint equation by parts gives the positive spring energy [ζ]²/J. We assemble that term on duplicated P2 nodes at rapid jumps; slow interfaces share a node. The bulk variational mass term, free outer flux and regular center behavior are encoded in `radial_reference.py` (trial variable v=ζ/x³). Meshes of 16, 32 and 64 elements per phase and quadrature orders 6, 8 and 10 resolve the lowest branch; the two highest resolutions agree on the normalized physical radial displacement across all layers to relative 1.03×10⁻⁸ or better. The final Ritz central frequencies are 4198.99371322 and 2585.13716810 Hz. The empirical half-width sums, with factor five, the measured background, center, IVP, interaction, block/variational, refinement, historical reference, eigensolver and root-tolerance terms. Both half-widths fit the original G19 targets of 0.419899 and 0.258514 Hz. The public real bracket provides no total radial mode count.

**Polar reference.** The radius-0.001 disks use k=ωM_geom/c and the existing numerical poles near 2 kHz. Two regular LD columns propagate through phase-local bulk equations. At the surface two rows impose X=0 and matching to the outgoing Zerilli line. Both sides use derivatives in the same r*/R coordinate. The determinant of the raw square matrix controls winding; projective normalizations and SVDs are used in local verification only. Each outer disk and candidate tile has numerical count one. A second solver uses adaptive enthalpy multiple shooting with explicit moving interfaces and a compactified exterior. It independently polishes each complex root. The normalized one-sided interface states retain their amplitudes and relative phase across both contacts; independently refined profiles overlap above 0.99999. The new installed solver checks the full set of junction traces, finite-density free surface geometry and an alternate outgoing solution at each accepted pole.

The offline G16 assessment varies TOV, center, log-radius mesh and exterior method, includes the simultaneous perturbation remainder, and estimates root search and roundoff from local matrix sensitivity. The separate interface representation and reference refinement supply an additional conservative discrepancy. Both Re and Im meet the existing fluid-mode targets on these disks. The total real indicators are 0.002837 and 0.002673 rad/s; the total imaginary indicators are 4.077×10⁻⁶ and 4.278×10⁻⁶ rad/s. The lifetime intervals above are derived from the empirical envelopes; they do not transfer to other frequencies or directly to the generic public mode fields. The polar pole labels are unassigned. The lower-frequency two-jump conversion-sensitive modes from the earlier experiment retain unresolved damping.

**Resource result.** The polar joint experiment initially used 128 RK steps per phase and the ray exterior in the full count-and-polish calculation. It exhausted the 200000 operator budget before final validation, correctly leaving the disk incomplete. `resource_probe.json` retains this outcome. At 104 steps the joint calls completed in 180274 and 180304 evaluations. The other fine-grid estimates in `controls.py` concern local roots with separately declared budgets.

**Replay.** From outside the checkout, run the first line with the isolated installed interpreter. In the repository root use the remaining commands to replay the independent controls and row decisions. Writes below replace generated evidence when replayed in a copied checkout.

```bash
OPENBLAS_NUM_THREADS=1 /path/to/venv/bin/python -I /path/to/repo/artifacts/full_gr/repair_after_g26/g19_interface/installed.py /path/to/repo /path/to/repo/artifacts/full_gr/repair_after_g26/g19_interface/final_installed.json
export OPENBLAS_NUM_THREADS=1 PYTHONPATH=python_frontend
D=artifacts/full_gr/repair_after_g26/g19_interface
python3 "$D/controls.py"
python3 "$D/admit.py" final_installed.json
python3 -m pytest -q python_frontend/tests/full_gr/test_css_public_spectrum.py python_frontend/tests/full_gr/test_public_contract.py
```

`claim_rows.json` contains G19 ReleaseClaim rows for these two capabilities and the hashes of their evidence. The local scientific decisions do not authorize redistribution.
