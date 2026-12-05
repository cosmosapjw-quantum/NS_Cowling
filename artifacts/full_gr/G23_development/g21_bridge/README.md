# Slow-rotation anchors available to G23

At leading order in uniform rotation, the canonical Lorentzian near-zone operator reproduces both axial-led branches of the incompressible reference at two finite compactnesses. A separate calculation at azimuthal index 3 tests the equation-of-state dependence of the discrepancy first seen at index 2. The fixed G21 acceptance matrix specifies the compressible rest-mass polytrope at index 2. Its secondary frequency remains outside tolerance.

## Incompressible solution

Use the LFA convention `kappa=-omega_co/Omega` and set `G=c=R=1` during integration, with `x=r/R` and `C=GM/(Rc²)`. For a constant total energy density inside the surface, put `a=sqrt(1-2C)` and `s=sqrt(1-2Cx²)`. The exact Schwarzschild interior gives

```
epsilon=3C/(4 pi), e^Phi=(3a-s)/2, e^(-Lambda)=s,
p=epsilon (s-a)/(3a-s), p'=-(epsilon+p)Phi'.
```

Here prime means differentiation in x. Vacuum begins at x=1, where the density has a jump and the leading radial displacement vanishes. The adiabatic incompressible EOS is a formal historical control with infinite sound speed. The regular dragging function obeys `w''+(4/x-g)w'-4gw/x=0`, `g=Phi'+Lambda'`. Use the center Taylor series and match to an exterior constant plus a decaying x^-3 term, giving `Omega=w(1)+w'(1)/3`. The axial metric uses the G21 decaying exterior near-zone condition. This analytic interior and dragging integration are independent of the rest-density TOV implementation. The vorticity operator and its basis are shared with G21.

For the homogeneous Newtonian sphere put `z=kappa/2`. The slow-rotation Legendre condition `(1-z²)(P_L^m)'=m P_L^m` yields the sectoral value 2/3 at (L,m)=(3,2), and `15z³-9z²-3z+1=0` at (5,2), with secondary root 0.466900593446 in kappa. Extrapolating from C=0.0001 and 0.0002 recovers these frequencies with absolute errors 4.9e-10 and 8.5e-9. The branch continuation starts from these independent roots. [Lindblom & Ipser, Eq. (6.4)](https://arxiv.org/abs/gr-qc/9807049)

| m | C | n | branch | Canonical kappa | LFA preprint | Omit p' in continuity |
|---|---:|---:|---|---:|---:|---:|
| 2 | .150 | 0 | secondary | .387937174 | .3879 | .386411455 |
| 2 | .150 | 0 | sectoral | .599140334 | .5991 | .599273247 |
| 2 | .165 | 0 | secondary | .378580146 | .3786 | .376907038 |
| 2 | .165 | 0 | sectoral | .590331378 | .5903 | .590502622 |
| 3 | .165 | 0 | secondary | .305710213 | .3057 | .304745021 |
| 3 | .165 | 0 | sectoral | .427766284 | .4278 | .427894962 |
| 3 | .165 | 1 | secondary | .337905680 | .3369 | .336947232 |
| 3 | .165 | 1 | sectoral | .425433557 | .4259 | .426011928 |

The lmax=12 to 16 change for the m=2 canonical values is below 6e-9; the largest displaced-grid row residual is 2.9e-9 on the finest meshes. All six new n=0 canonical comparisons round to the tabulated or quoted value. Here m=3 was held out of the earlier m=2 ablation. The code traces the two branches from their Newtonian values with positive adjacent signed profile overlap. These are real leading-order near-zone frequencies. They do not test finite-spin corrections, damping, or a rapid-rotation 2D spectrum. [Lockitch, Friedman & Andersson, Eqs. (5), (19)–(22), Figs. 3, 6, 7 and Tables II, IV](https://arxiv.org/abs/gr-qc/0210102)

## Why the EOS matters

Equation (19) involves the derivative of H=epsilon+p. The replacement `H' -> H'-p'` fits n=1 m=2 in the previous experiment, yet it now fails the n=0 secondary at both m=2 and m=3. A distinguishable mechanism is a possible use of the rest-density derivative for the total density derivative, `epsilon' -> rho'` (geometric units), only in this row. LFA's EOS gives `epsilon=rho+n p`, so its observable signature is `H' -> H'-n p'`. This leaves the homogeneous row canonical and reduces to the previous ablation for n=1. At the held-out m=3 n=1 pair it predicts discrepancies of +0.0140% (secondary) and +0.0263% (sectoral). The current and previous experiments together find all six secondary anchors within the 0.1% tolerance for this diagnostic across n=0,1, m=2,3 and the two reference compactnesses.

The physically derived baryon-flux row remains `(x A W)'=l(l+1)A V` with `A=(epsilon+p)exp(Phi+Lambda)`. A finite family of observations cannot identify the historical code, and the diagnostic conflicts with that conservation law for n=1. It therefore supplies a test for an author implementation or new independent computation. No diagnostic eigenfrequency enters the physical catalog. [Earlier n=1 ablation](../../followup_20261202/g21/RESULT.md)

For n=1 we recomputed both canonical branches on each of two seven-point compactness grids. The monotone PCHIP interpolants give the following intervals for matching the two printed frequencies to 0.1%.

| Nominal C | Secondary acceptable C | Sectoral acceptable C |
|---|---|---|
| .150 | [.152120, .153369] | [.148404, .150084] |
| .165 | [.167249, .168403] | [.163604, .165115] |

One common compactness adjustment cannot reproduce both observed frequencies over either measured neighborhood. Replacing the entire background EOS with `p=K epsilon²` at fixed compactness gives secondary .43043059 and .41953714. Those are low by 0.202% and 0.253% against the two anchors. Source model 9 explicitly tabulates C=.1650 and uses `p=K rho²`. The numeric K fixes the length scale; dimensionless kappa at fixed C is scale-free.

## Reproduction

From the repository root on the workstation with Python 3, NumPy and SciPy:

```bash
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_development/g21_bridge
python3 "$d/uniform_bridge.py"
python3 "$d/density_conventions.py"
python3 "$d/third_harmonic.py"
python3 "$d/verify.py"
```

The printed LFA targets are from the frozen October 2002 arXiv v1. The source tarball used to check them has SHA-256 `4ebe88a67d650637f95f2abaddf3cf0cbd3f566743e4a4c886c7743b13384dc4`. Reference values and the analytic background suffice to repeat these runs. No third-party input file is required.
