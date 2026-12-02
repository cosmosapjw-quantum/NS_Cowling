# Reference-star source and observable tests

All stellar mode calculations here use the leading slow-rotation equations, the positive comoving frequency convention `kappa = -omega_co/Omega`, and dimensionless compactness `C=GM/(Rc²)`. Frequencies and the multipole ratio are dimensionless. The times below are current-radiation growth-time coefficients in seconds. The tests bear on G21 AC-02.

## Two different source records

Lockitch, Friedman & Andersson's arXiv submission v1 of 29 October 2002 gives secondary $m=2,n=1$ frequencies 0.4313 at $C=.15$ in §III and 0.4206 at $C=.165$ in Table IV. For the sectoral mode it gives 0.5907 at .15. The arXiv record lists a single version. APS lists receipt on 6 November 2002 and publication on 17 December 2003. The APS metadata and Southampton repository entry identify the journal article, but the journal tables could not be inspected. The open Southampton deposit has no associated downloadable file, and its OpenAlex record links to arXiv as the full text. The publisher PDF and Harvest full-text route returned HTTP 403 and 401 respectively in this run. The journal's numerical values for the secondary mode remain unverified. A change during publication is one possible explanation, as is a later citation or transcription error. [arXiv v1](https://arxiv.org/abs/gr-qc/0210102v1) · [APS record](https://doi.org/10.1103/PhysRevD.68.124010) · [Southampton deposit](https://eprints.soton.ac.uk/29452/)

Idrisy, Owen & Jones give their own $m=2,n=1$ sectoral result 0.5902 at $C=.15$, attributing 0.5901 to LFA in §V.A. Their Eq. (41) differentiates the full flux $H e^{\nu+\lambda} r W$ with $H=\epsilon+p$. The attribution is secondary evidence about the journal article. Lockitch's dissertation §4.2 explicitly reports numerical difficulties for compressible relativistic stars and supplies uniform-density GR controls. [Idrisy et al. §V.A and Fig. 2](https://arxiv.org/pdf/1410.7360v1) · [Lockitch thesis §4.2](https://arxiv.org/pdf/gr-qc/9909029)

### Independent sectoral compactness sequence

`independent_sequence.py` takes the original Idrisy et al. Fig. 2 PDF, identifies 12 square symbols and calibrates them against the 7 horizontal and 5 vertical tick positions. The two fitted curves and the plot border are excluded by vector shape and dimensions. The independently implemented spectrum presented by these authors uses a fixed 12.53 km radius along its stellar sequence. At fixed $C$ the dimensionless polytropic equations are invariant under a change of the $n=1$ scale $K$. Our calculation fixes $K$, solves the TOV compactness constraint on the lower-central-enthalpy branch, and tracks each sectoral solution from $C=.12$ without feeding the figure frequencies into the root selector. Starting at 0.610, the finder predicts each subsequent frequency from prior roots. The finer basis is seeded from its coarse solution at the same $C$. The minimum same-$C$, coarse/fine low-harmonic shape overlap is 0.992. Figure centers encode four-decimal frequencies for most points and three decimals at the highest compactnesses. Their displayed precision does not specify the physical error.

| Comparison at `lmax=16, nbasis=18` | Conserved $H'$ | Diagnostic $\epsilon'$ |
| --- | ---: | ---: |
| $\kappa$ at $C=.15$, Fig. 2 gives 0.5902 | 0.59016844 | 0.59083642 |
| RMS absolute difference, $C=.12,.13,\ldots,.20$, nine points | 0.00003539 | 0.00105375 |
| Maximum absolute difference, same nine points | 0.00007572 | 0.00186764 |
| Absolute difference at $C=.23$, Fig. 2 gives 0.511 | 0.002714 | 0.006539 |

The conserved equation lies closer at all 12 points through $C=.23$. At large $C$, the roots and residuals become less stable under refinement; the fine-to-coarse change at $C=.23$ reaches order $10^{-3}$. Both calculations depart from the graphical datum there. The independent-group evidence favors the conserved row on the sectoral branch. These data contain no secondary-mode measurement and do not establish AC-02 on that branch.

## An energy- and normalization-independent diagnostic from LFA Table IV

The matching formulas in LFA v1 Eqs. (29)–(32) give the asymptotic multipole amplitude
`hhat_l = h_l(R)/hyp2f1(l-1,l+2;2l+2;2C)`. Define
`w_l=(3C/4)^l l(l+1)(l+2) kappa (kappa-m)^(2l+1) / {16(l-1)[(2l-1)!!]^2}`.
Using Eqs. (42), (58), (59), the time coefficient obeys
`1/tau_l = (c/R) w_l |hhat_l|²/I`,
where $I$ is the central-to-surface canonical-energy integral in Eq. (42). Consequently Table IV determines the exterior-amplitude ratio
`|hhat_(m+2)/hhat_m| = sqrt[(tau_m/tau_(m+2)) (w_m/w_(m+2))]`.
This ratio cancels the common radial normalization, energy integral and time unit. For the printed ratio the weight uses the printed frequency. The model uses its own root for both frequency-dependent weights. The code separately integrates $I$ and converts times with Table II radii 11.17 km (model 4, $n=0$) and 11.55 km (model 9, $n=1$). Its source times are held out from all root solves. The frequency priors identify both branches in disjoint intervals. The relative change in $I$ between 40- and 80-node quadrature is at most $2.4\times10^{-14}$.

| $C=.165$ secondary mode | Amplitude ratio from Table IV | Conserved row | Diagnostic row |
| --- | ---: | ---: | ---: |
| $n=0,m=2$ | 8.92308 | 8.92327 | — |
| $n=0,m=3$ | 6.85192 | 6.84522 | — |
| $n=1,m=2$ | 0.92519 | 1.39448 | 0.90739 |
| $n=1,m=3$ | 0.95006 | 1.18503 | 0.93724 |

On the $n=1$ secondary modes the conserved row differs from the inferred amplitude ratio by +50.7% and +24.7%, versus −1.92% and −1.35% with the pressure derivative removed. For the lower multipole its time coefficients for $m=2,3$ are $(-1852.8,-15748.6)$ s with conservation and $(-796.0,-9994.9)$ s with the diagnostic, compared with the printed $(-829,-10300)$ s. The two basis sizes change the relative ratio difference by less than 0.00074 across all 12 stellar model/branch/operator cases. The amplitude ratio and timescales share the same original table, so they are distinct observables of the same historical calculation. They favor the diagnostic as an empirical description of the arXiv secondary-mode eigenfunctions. They cannot identify an undocumented term in the original code. Neither timescales nor this order in the angular velocity measure the rotational cubic frequency coefficient.

## Flux derivative and Appendix A

Write $H=\epsilon+p$, $L=e^{\nu+\lambda}$. The printed Eq. (19) gives $l(l+1)V=(HLrW)'/(HL)$. The background TOV identity $p'=-H\nu'$ converts the logarithmic-derivative contribution $H'/H+\nu'+\lambda'$ to $\epsilon'/H+\lambda'$. Replacing $H'$ with $\epsilon'$ in the *unreduced* equation leaves an extra $+r\nu'W$ on its right-hand side. This distinction matters even when $\epsilon'=0$. Appendix A Eqs. (A5)–(A6) give the Chebyshev product with half-weighted zeroth coefficients. Equations (A8)–(A9) differentiate the regularized radial factor with $R\,d/dr=2\,d/dy$. The rational test `appendix_audit.py` checks the product and Leibniz identity for all 81 basis pairs through degree 8. These formulas cannot themselves justify removing the pressure derivative. The check addresses the exact identities. The historical implementation and its finite truncation are unavailable.

## Replay

From the repository root (Python, NumPy, SciPy and MuPDF tools required), use a scratch directory for the IOJ source. Both full numerical receipts are committed. Expected row counts are 48 for the sectoral sequence and 24 for the multipole audit.

```sh
dir=artifacts/full_gr/G21_cubic/sources
work=$(mktemp -d)
export PYTHONPATH="$PWD/python_frontend" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
curl -fsSL 'https://arxiv.org/src/1410.7360v1' -o "$work/ioj.tgz"
tar -xOf "$work/ioj.tgz" 'Rplotn=1data.pdf' > "$work/ioj-fig2.pdf"
python3 "$dir/appendix_audit.py"
python3 "$dir/independent_sequence.py" --figure "$work/ioj-fig2.pdf" --output "$work/ioj-result.json"
python3 "$dir/multipole_audit.py" --output "$work/lfa-result.json"
```

| Original input | SHA-256 |
| --- | --- |
| LFA v1 PDF | `6b3e160c044b67c32703989a8f15a4d68760fdd31daa97ad769ae2ed66069e83` |
| LFA source archive | `4ebe88a67d650637f95f2abaddf3cf0cbd3f566743e4a4c886c7743b13384dc4` |
| LFA `paper6.tex` | `a64aafb0638965db23c402bc76f39a59e83bce951c3a2d7bce9a174b0e56c0f2` |
| IOJ v1 source archive | `a4b7266514252e1ff1adc0f228aea486e4d3498a3fab7536a57d219e62135b11` |
| IOJ `Rplotn=1data.pdf` | `1c9e95a7dfae1f5abd77f6e669ea5f4da8005ba9ab915228e8ec42e77be74a55` |
