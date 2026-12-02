# G21 — independent hybrid pencil and the first cubic spin control

## AC-G21-02. Test a change of variables and a different eigenvalue algorithm

The starting point was the discrepancy between the n=1, m=2 canonical secondary hybrid and the independent LFA preprint values .4313 (C=.15) and .4206 (C=.165, model 9). In the earlier pressure-derivative ablation the noncanonical omission of p' moved both frequencies closer to their preprint values. We tested whether a rest-density variable or Appendix A polynomial convention could legitimately produce this change.

In [Lockitch, Friedman and Andersson, Eqs. (5), (19), Appendix A](https://arxiv.org/abs/gr-qc/0210102), the mass flux uses A=(ε+p)exp(Φ+Λ), the dimensionless radial coordinate x=r/R and displacement variables W,V. Baryon thermodynamics gives ε+p=n μ and equilibrium redshifts μ exp(Φ) to a constant. Hence A is proportional to n exp(Λ), and the unchanged continuity equation gives
`l(l+1)V = x W' + [1 + x(n'/n + Λ')]W`.
For this n=1 rest-density polytrope, `n'/n = −Φ'/(1−exp(−h_enthalpy))`. These independently constructed coefficient rows avoid both ε' and p'. Their maximum difference in entrywise infinity norm divided by the original row-block norm from the original enthalpy-density rows, with the same physical scaling, is 2.97e−16 across 22 matrices. Appendix A factors powers x^l and x^(l+1) from the unknowns; multiplication by these prescribed powers leaves the baryon conservation law invariant. It does not supply the extra lapse factor needed by the ablation.

The original solver constrains static fields, normalizes U2(1), uses an even terminal axial harmonic and minimizes a residual in k. We retained the same published vorticity, metric and exterior equations but changed the discrete problem. The new system terminates at an odd polar harmonic L, keeps equal numbers of axial and polar harmonics, and solves directly for the generalized spectrum. The first attempt used square collocation with a surface Robin row replacing the last metric row. All candidates in the two windows failed the locked off-grid row residual target .002, even though their matrix residuals were at most 1.3e−14. These cases are retained. A second solve used 3n interior points, exact vacuum rows and a single fixed shift .5. For B defined by A−kB, SVD of A−.5 B followed by projection and inversion of the reduced eigenvalues finds candidates without reference-frequency minimization. Singular values below 5e−13 of the largest are omitted. The angular physics, regular polynomial basis and the two vorticity blocks remain shared with the canonical solver. Independent validation uses all retained equations at displaced points.

| Compactness | Branch | L=15, n=16 | Preprint | Off-grid max |
|---|---|---:|---:|---:|
| .150 | secondary | .4331878557434 | .4313 | 7.84e−8 |
| .150 | sectoral | .5901685395851 | .5907 | 1.35e−6 |
| .165 | secondary | .4226487477070 | .4206 | 9.72e−8 |
| .165 | sectoral | .5791056217810 | .5796 | 1.14e−5 |

Both secondary results agree with the prior residual minimizer to <8e−8 absolute on its stated high-cutoff data, and exceed the reference target. Additional candidates in the windows remain unlabeled. The secondary's seven-component signed fluid overlap with Fig. 7 at C=.15 is .999537. Two additional metric profiles were read from the source's lower-right panel and evaluated directly from Eq. (18), `R H1_l=−16π H exp(2Λ) x W_l/[l(l+1)]`. Comparing dimensionless R H1_l in the same U2(R)=1 convention gives signed cosines .999992 and .999886 for l=3,5; relative L2 differences are .0315 and .0610 (including the figure's factor 10 for l=5). These auxiliary profiles are algebraically related to W and supply a consistency check on the matching and plotting conventions. The shape metrics are independent of any constant common length-unit normalization.

The discrepancy survives a baryon-density reformulation, a change of terminal harmonic parity, and a new nonscanning eigensolver. All numerical reference labels above are tied to the preprint. A further ADS journal-PDF request returned HTTP 403; the Semantic Scholar open-access record also returns the arXiv version. The accessible independent sectoral calculation in [Idrisy, Owen and Jones, Sec. V A](https://doi.org/10.1103/PhysRevD.91.024001) gives .5902 at C=.15. It supplies no secondary-frequency referee. No new evidence identifies the authors' implementation of the pressure derivative.

## AC-G21-03. Compute the Newtonian self-gravitating cubic correction

For p=Kρ² in the Newtonian limit there is a direct r-mode calculation with full gravitational potential perturbations. We evaluated the solvability integral of [Lindblom, Mendell and Owen, Phys. Rev. D 60 064006, Eqs. (2.14), (2.16), (2.19), (4.4), (4.11)](https://doi.org/10.1103/PhysRevD.60.064006). The PDF was checked against the TeX source in [arXiv:gr-qc/9902052](https://arxiv.org/abs/gr-qc/9902052). The integrand on the left of the solvability formula includes r dρ0/dr. This factor is present in the original PDF and TeX and makes the two sides dimensionally consistent.

Use dimensionless G=R=ρc=1 during the evaluation, x=r/R, K=2/π, ρ0=j0(πx), ρbar=3/π² and dρ/dh=π/4. The quadrupolar distortion solves the inhomogeneous radial Helmholtz equation. Its regular solution is `Φ22=x²/π − (5/π)j2(πx)`, where exterior matching sets Φ22'+3Φ22=0 at x=1. Thus `ρ22=−(5/4)j2(πx)`. For the mode potential with l=m+1, `δΦ0+x^l=(2l+1)j_l(πx)/[π j_(l−1)(π)]`, obtained from the analogous decaying exterior Robin condition. Inserting both in Eq. (4.11) gives

| m | Calculated κ₂ | LMO Table I |
|---|---:|---:|
| 2 | .2988254996924 | .29883 |
| 3 | .3205382430474 | .32054 |
| 4 | .2994589436405 | .29946 |
| 5 | .2725035402231 | .27250 |
| 6 | .2472851652536 | .24729 |

The independent elementary-integral expression at m=2 is
`5(−5670+357π²+29π⁴)/[567(120−20π²+π⁴)]`.
It agrees with the 96-point quadrature to 7e−16. The tabulated rounded values were used only for comparison. The monopole distortion does not enter this Newtonian solvability integral. LMO specify a fixed-mass sequence. Its dimensionless sectoral κ0=2/(m+1) is universal for Newtonian barotropes; no corresponding finite-compactness sequence identity was assumed.

With units restored, κ=κ0+κ2 Ω²/(πGρbar)+O(Ω⁴), η=Ω²R³/(GM), hence Ω²/(πGρbar)=4η/3. For m=2 the locked spins η=.008,.002,.0005 give respectively Δκ=.003187472,.000796868,.000199217. These are fractional shifts .00478121,.00119530,.000298825 from 2/3. Only the slowest lies within .001 in this limit. The correction to the signed corotating frequency, ω_co=−κΩ, is negative with Ω>0 and is cubic in Ω.

This supplies a measured spin-order comparison in a controlled self-gravitating limit, not a relativistic cubic operator at C=.15 or .165. The previous lowest-order nonbarotropic band rejection remains appropriate. No finite-grid singular root was promoted, and no damping was inferred. **AC-G21-02 and AC-G21-03 both remain partial.**

## Reproduction

The diagnostic scripts and outputs are local to this repair. They use SciPy and the stored Fig. 7 reader from the preceding epoch. The source PDF is in the verified REPAIR_00982785 backup, with the identity checked by that reader.

```bash
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=artifacts/full_gr/repair_after_g26/g21
python3 "$d/newtonian_cubic.py"
python3 "$d/mixed_qz.py" "$LFA_PDF"
python3 "$d/verify.py"
```
