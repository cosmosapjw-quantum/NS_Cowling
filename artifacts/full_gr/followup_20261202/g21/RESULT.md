# G21 — secondary hybrid identification and mass-flux sensitivity

At the n=1, m=2, C=0.15 model of Lockitch, Friedman and Andersson (LFA), the seven digitized fluid components identify the same secondary hybrid family as the present local candidate. A measurable frequency discrepancy survives that identification. The calculation also isolates a specific derivative in the continuity equation to which both published frequencies and profile amplitudes are sensitive.

## Primary reference and normalization

We used LFA [arXiv:gr-qc/0210102v1](https://arxiv.org/pdf/gr-qc/0210102), Eqs. (5), (19)–(23), (27)–(34), Fig. 7 and Table IV. The PDF SHA-256 is recorded in `figure_pencil.json`. The two Python programs read the supplied PDF, regenerate page 26 vector paths, check the full input hash and select solid relativistic paths by panel, color, endpoints, sign and label multiplier. The reproduction version of Poppler is 24.02.0. Independent digitization by a different plotting tool remains possible. The signed axial amplitudes share the published normalization U2(R)=1. No fitted rescaling was applied to individual components. The data cover U2,U4,U6,W3,V3,W5,V5,h2,h4,h6. Higher harmonics and the H1 components are outside this comparison.

The sectoral branch has a separate literature check. Idrisy, Owen and Jones [Phys. Rev. D 91, 024001, Sec. V A](https://link.aps.org/accepted/10.1103/PhysRevD.91.024001) independently report 0.5902 and attribute 0.5901 to LFA. Our sectoral result is 0.59016841 and the archived LFA preprint gives 0.5907. The [2003 journal record](https://doi.org/10.1103/PhysRevD.68.124010) identifies a later publication. We could verify the preprint text, the later independent study and the publisher metadata. Direct checks of the numerical entries in the 23-page version of record and an independent published secondary-frequency result remain outstanding.

The official APS harvest full-text endpoint returned HTTP 401; the journal PDF and accepted-manuscript routes returned HTTP 403 locally. The Southampton institutional record was accessible but exposed no PDF link, OpenAlex listed the preprint as its PDF and the INSPIRE metadata supplied no document. A targeted search for the authors’ implementation did not identify a repository. The [arXiv source archive](https://arxiv.org/src/gr-qc/0210102v1), SHA-256 `4ebe88a67d650637f95f2abaddf3cf0cbd3f566743e4a4c886c7743b13384dc4`, contains exactly one TeX source and 31 EPS figures. We read `paper6.tex` directly: lines 1056 and 1138 encode .5907 and .4313; lines 1870 and 1900 encode .5796 and .4206. There are no solver files or raw radial arrays among the 32 members. Thus neither the source equations actually used by the authors nor a changed Table IV in the journal can be inferred from the archive.

## Discriminating computations

Use x=r/R, H=(epsilon+p)R², g=dnu/dx and geometrized densities in the same convention as G21. The normalized seven-component inner product uses weight H exp(lambda−nu), angular factor l(l+1) for U,V and exp(2 lambda) for W. Across lmax=10,14,18 the signed overlap of the secondary candidate with the figure is 0.999536–0.999537. Running the sectoral root at identical compactness through the same comparison gives −0.06247. The relative amplitude-sensitive fluid norm difference for the secondary is 0.0437. Individual signed cosines of the ten measured components exceed 0.9993 on the finest case. The match is strong at the plotted-component level. The contour count and all-component tabular eigenfunction remain open.

With q2=0, Eq. (21) yields
`6 k (U2 + h2) = 4 w U2 + 2 q3 [(x w' + 2 w − 2 x g w) W3 + 8 w V3]`.
Fit the common scalar k by least squares using only the plotted fields and G21 background. The l=2 row gives 0.431237, the l=4 row gives 0.430848 and the preprint prints 0.4313. Applying the same separately written equation evaluator to the numerical profiles gives 0.43318785 and 0.43318776. This test discriminates a wrong-family explanation from a discrepancy of amplitudes/equations at the same family. Plot uncertainty limits how far independent inferences from the two rows can be compared.

Eq. (19) requires `(x A W_l)'=l(l+1) A V_l` with `A=H exp(nu+lambda)`. Because W_l(1)=0 and the center is regular, its full-radius signed integral on the right must vanish. The n=1 EOS obeys H proportional to rho(1+2K rho), and exp(nu)=exp(nu_surface)/(1+2K rho). The canonical weight is therefore proportional to rho exp(lambda), the proper baryon weight. This identity was also checked symbolically. For the exact centerline of each plotted vector path the signed surface defects, divided by the peak internal flux, are +0.10439 and −0.10364 at l=3 and l=5 (1001-point grid). Displacing every curve by a half plotted stroke in the unfavorable direction permits changes as large as 0.445 and 0.376. This deliberately conservative sensitivity means these defects alone cannot reject Eq. (19).

An isolated counterfactual omits dp/dx when differentiating epsilon+p in the continuity row, with all background and vorticity rows fixed. Since dp/dx=−Hg, the change is H'→H'+Hg and the resulting effective flux weight is A exp(nu), up to a constant. The normalization, model, angular basis and physical source contract are fixed. Only the one derivative is changed. The opposite sign doubles the pressure derivative and serves as a control. At lmax=14, radial basis size 16:

| Branch and C | Preprint | Eq. (19) | Omit dp/dx | Double dp/dx |
|---|---:|---:|---:|---:|
| Secondary, .150 | .4313 | .43318793 | .43143389 | .43490161 |
| Sectoral, .150 | .5907 | .59016740 | .59083574 | .58948566 |
| Secondary, .165 | .4206 | .42264874 | .42076274 | .42447822 |
| Sectoral, .165 | .5796 | .57910458 | .58001050 | .57817813 |

Dropping dp/dx puts all four relative frequency discrepancies below .001. The seven-component relative fluid norm difference falls from .04363 to .02656, and the Fig. 7 flux defects change to −.00696 and +.00197. The opposite sign worsens all four frequency comparisons. The independent sectoral benchmark .5902 favors the canonical .5901674. The historical source code would be needed to establish whether the proposed substitution ever occurred. Other changes can affect the same residuals. Accordingly, the pressure-derivative substitution is a tested diagnostic hypothesis and was implemented only in the research script.

## Disposition and reproduction

G21 remains PARTIAL_SCOPED. The figure-level secondary-family identification and sectoral external check are numerically supported. The canonical secondary frequencies miss the locked relative threshold; the noncanonical derivative cannot be substituted to pass it. O(Ω³), nonbarotropic regularization, radiative damping and global counts retain their previous status.

Run from the repository root with Python 3.12.3, NumPy 2.4.2, SciPy 1.17.0. The identical PDF is in the existing REPAIR_00982785 local backup at member LFA.pdf, or can be obtained from the preprint link above and hash-checked. Each output contains full per-case values. Both commands were run locally at the 00982785 baseline.

```bash
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=artifacts/full_gr/followup_20261202/g21
python3 "$d/figure_pencil.py" --source-pdf "$LFA_PDF" --output "$d/figure_pencil.json"
python3 "$d/continuity_ablation.py" --source-pdf "$LFA_PDF" --output "$d/continuity_ablation.json"
```
