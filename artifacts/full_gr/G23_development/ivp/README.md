# BU sequence, spherical fluid anchors and rapid-rotation IVP observables

The independent full-GR evolution of Krüger & Kokkotas (KK20, Sec. IV A, Tables IV–VII) provides two signed quadrupole branches for the G22 BU0/4/8 sequence. An independent measurement on a published 25 ms BU4 waveform gives an observable with which to exercise frequency extraction. The waveform is from the extended conformal-flatness (xCFC) evolution of Servignat & Novak (SN24, Fig. 2, Tables 1–2), using the quadrupole prescription for radiation. Its metric approximation and background differences must be retained when comparing to the full-GR IVP. [KK20 v2](https://arxiv.org/pdf/2008.04127v2) · [SN24 v1](https://arxiv.org/pdf/2410.16764v1)

## Physical background and signed convention

The fixed G22 sequence has uniform rotation, `K=100`, central rest density 0.00128, `p=K rho0^2`, and `epsilon=rho0+p` in solar-mass geometrized units. It gives a central mass-equivalent *energy* density of 8.9169e14 g/cm³ across the sequence, compared with 8.91e14 in KK20. The locked packet hashes, coordinate polar/equatorial radius ratios, and measured physical spin tie the observations to specific equilibria. In BU4, G22 gives 673.257 Hz, 1.54341 solar masses and equatorial circumferential radius 15.9125 km. SN24 gives 673 Hz, 1.542 solar masses and 15.90 km. Its central log enthalpy is 0.227823853 versus G22's 0.227932068. The two source backgrounds therefore agree closely at the listed precision, with a measurable input difference.

KK20 labels the counter-/co-rotating continuations by respectively +2 and −2; the usual positive-frequency pair at zero spin must be put on opposite signed-frequency branches for a **single** repo sector. For `exp(i m phi − i omega t)` and fixed `m=+2`, the inertial frequencies are `(-sigma_counter,+sigma_co)`, where the tabulated signed cyclic frequencies are expressed in Hz. This follows by comparing pattern velocities at weak rotation and using the real-field partner `(m,omega) -> (-m,-omega*)` of the co-rotating solution. Under a rigid change to corotating coordinates `f_coframe = f_inertial - m f_spin`.

| G22 background | Coordinate axis ratio | Spin (Hz) | Inertial, counter / co branch at fixed +2 (Hz) |
|---|---:|---:|---:|
| BU0 | 1 | 0 | −1578, +1578 |
| BU4 | 0.8 | 673.257 | −456, +2155 |
| BU8 | 0.6 | 850.893 | +104, +2199 |

The KK20 BU8 counter branch moves from −104.4 Hz on their 3120×50 grid to −103.0 Hz on their finest grid; the extrapolated value is −102.1 Hz in their convention. The implied pattern-speed sign change applies to this continuation. A finite growth or damping rate requires additional information.

## Spherical polar field calculation

Starting from the G22 EOS (with length unit L = 1.4766250385 km), `spherical_polar.py` solves the 1D relativistic enthalpy TOV with physical `K=100 L²` in km², giving M = 1.40015973 solar masses and circumferential R = 14.1543724 km. For comparison the 401×201 G22 packet gives 1.40016088 solar masses and 14.1540295 km. The script uses the G14 six-order implicit Gauss discretization of the polar metric–fluid equations with the G07 regular-centre and free-surface bases, and an outgoing, compactified Zerilli solution at infinity. It matches four bulk variables plus the exterior master line. With time dependence `exp(-i omega t)`, Table frequencies below are `Re(omega)/(2 pi)`. The equilibrium follows the **rest-density** polytrope.

| Polar sector, ell=2 | Computed (Hz) | KK20 spherical eigenvalue (Hz) | KK20 3120×50 IVP, dissipation 7e−7 (Hz) |
|---|---:|---:|---:|
| Near f mode | 1578.25578 | 1578.0 | 1578.2 |
| Near p1 mode | 3707.17770 | 3706.8 | 3714.2 |

For each mode, local complex root polishing ran at 24/48/96 radial cells, 48/72/96 exterior collocation points, with successively smaller centre/surface offsets and exterior angles 1.0/1.2/1.4 radians. The final real-frequency changes are below 1e−5 Hz and the normalized matching singular-value ratios are below 8e−14. On 20 Hz-radius disks at intermediate discretization each raw determinant winds once at both 16 and 32 contour samples. At 32 samples the largest adjacent phase increment is under 0.204 rad. This is a spherical frequency-domain calculation. The known comparison frequencies guide the two neighborhoods. The radial matching variables are in the Regge–Wheeler gauge and the residual applies to the radial matching matrix. The rotating two-dimensional Lorenz constraints are a separate G23 obligation. The scripts do not infer a lifetime from the computed imaginary parts.

## BU4, independent waveform analysis

`bu_reference.py` reads the original SN24 Fig. 2 vector path from its pinned PDF and calibrates its axes with all six time ticks and nine amplitude ticks. This yields 7494 plotted vertices spanning 24.994 ms. The software interpolates to a uniform time grid, applies a Hann window, and ranks peaks across 200–2500 Hz without input mode frequencies. For each of the four strongest it maximizes the continuous Fourier peak inside its FFT bracket. Physical mode labels are attached after extraction in the order given by SN24 Fig. 3. A single real plus-polarization trace supplies frequency magnitudes, while the signed labels come from the publications. It cannot by itself measure propagation direction.

| Identified observable | Fig. 2 measurement (Hz) | SN24 Table 2 (Hz) | KK20 full-GR Table VII (Hz, magnitude) |
|---|---:|---:|---:|
| Counter quadrupole | 459.27 | 451 | 456 |
| Quasi-radial F | 1325.04 | 1322 | — |
| Axisymmetric quadrupole | 1693.69 | 1715 | — |
| Co quadrupole | 2151.45 | 2153 | 2155 |

The geometric Fourier spacing is 40.01 Hz for the full record. Changing the start or end with the four recorded windows shifts each extracted peak by under 1 Hz; the 3.27 and 3.55 Hz offsets from the full-GR magnitudes are smaller than one full-record spacing. Those numbers characterize the comparison, without assigning a sub-Hz physical uncertainty. The SN24 table's m=0 columns use their separate 2D runs. Neither the vector observations nor the full-GR IVP table measure imaginary eigenfrequencies here. The rotating 2D full-GR QEP and a gauge-residual calculation remain open.

## Replay

From the repository root (NumPy, SciPy, MuPDF `mutool`, and Poppler `pdftotext` required):

```sh
ivp=artifacts/full_gr/G23_development/ivp
OPENBLAS_NUM_THREADS=1 PYTHONPATH=.:python_frontend python3 "$ivp/spherical_polar.py" --output /tmp/bu0-polar.json
curl -fsSL https://arxiv.org/pdf/2008.04127v2 -o /tmp/kk20.pdf
curl -fsSL https://arxiv.org/pdf/2410.16764v1 -o /tmp/sn24.pdf
packets="$HOME/ns_cowling_wt/backups/full-gr-general-modes-v1-20261201/G22_300e1d91/packets"
OPENBLAS_NUM_THREADS=1 python3 "$ivp/bu_reference.py" --kk /tmp/kk20.pdf --roxas /tmp/sn24.pdf --packets "$packets" --output /tmp/bu-ivp.json
```

The reader verifies both PDF digests and six G22 manifest/packet digests against the G22 handoff. Numerical results and independent reference provenance are in `spherical_polar.json` and `bu_reference.json`. Publication figures are accessed at their source.

## Predecessor fields and the outgoing transfer observable

`predecessor_fields.py` uses two distinct locked stars. G13's fluid f-like sample `f8155ee884a00269e26cb824` has analytic matter with central enthalpy 0.15. The G15 IVP uses the KR total-energy polytrope with K = 100 km² and central mass-equivalent energy density 3×10¹⁵ g/cm³. G12 used this KR model in its radial comparison, while its low-frequency polar case used the analytic star. The reconstructed backgrounds match their archived masses and radii, and the G13 H, Φ, Λ and sound-speed-squared profiles match at every archived grid point; implementation-dependent identity hashes are retained separately.

* On G13's stored 65/129-point V-chart eigenfunction, reconstruct the pressure chart using archived X/Hc, take cubic-spline derivatives between sampling nodes, and compare to G14's separate matrix transcription multiplied by the local state. For H1, K, W and X/Hc on 0.05 < r/R < 0.95 the largest componentwise relative derivative defect falls from 3.28×10⁻⁷ to 2.68×10⁻⁸. This is an interior, off-grid field test.
* On KR3, GL6 with 32, 64 and 96 cells refines the two fluid roots A/B. The finest real k values are 0.11247297624 and 0.25667771352, differing fractionally from the G15 targets by 2.86×10⁻⁹ and 1.75×10⁻¹⁰. At fixed G15 spectral targets, fit the two complex phasors in each raw Zerilli time series at tortoise offsets 25M and 35M using a common coordinate time. The independent exterior prediction is the ratio of the two outgoing Zerilli amplitudes including the e^(ikr*) phase. In the T = 120…215 window with spacetime excitation, the relative A/B transfer defects fall from 1.21×10⁻³ / 1.41×10⁻² (64 cells) to 7.92×10⁻⁵ / 1.64×10⁻³ (256). The fluid excitation shows about 10% time-series residual even on the finest grid; its two phasors give a poorer reduced description. The transfer observable tests relative amplitude and phase at finite radius. Its conditioning depends on excitation and time window.

Replay from the root with `OPENBLAS_NUM_THREADS=1 PYTHONPATH=.:python_frontend python3 artifacts/full_gr/G23_development/ivp/predecessor_fields.py --output /tmp/precursor-fields.json`. The two-radius fit takes the inherited frequencies as inputs and does not estimate the damping rate.
