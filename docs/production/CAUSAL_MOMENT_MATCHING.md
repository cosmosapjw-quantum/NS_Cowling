# Cold crust–core matching with two integral constraints

## R1–R3. Question, evidence and assumptions

**R1.** Given two cold single-charge barotropes with compatible composition conventions, can a smooth interpolating interval match $(n,P,\mu,s)$ on both retained sides, satisfy the first law and remain strictly subluminal everywhere? Can the retained rows support the same claim? Treat these as separate questions.

**R2.** [Fortin et al. (2016), Eqs. 12–17](https://arxiv.org/pdf/1604.01944) give the thermodynamic and causal endpoint constraints. [Canullán-Pascual et al.](https://arxiv.org/abs/2502.02373) discuss a different construction with a density jump and constant sound speed. The [R18 control](../R18_SOURCE_MATCHING_LOCALIZATION_20261212.md) isolates a historical unsplit quadrature error. Native `compose_eos_matching.f90` at `287141e2` already integrates the Hermite pressure spline piecewise. Its source-retention checks cover ordering and pressure-energy slopes, while its causal integral constraint is applied to the bridge span.

**R3.** Use $T=0$, one effective chemical potential including rest energy, $n$ in fm$^{-3}$, $P,\epsilon$ in MeV fm$^{-3}$ and $F=\epsilon/n,\mu$ in MeV. Use each source's own CompOSE normalization. The constructor uses $\mu=F+P/n$ and restores the `Il=0` charge term on output as in the [API contract](../FORTRAN_EOS_CRUST_CORE_MATCHING_V1.md). No mass offset, cross-phase derivative, reconstructed abundance or two-charge Gibbs EOS is assumed. The target sound speeds $s_i=c_{s,i}^2/c^2$ are one-sided source estimates, not independent microscopic measurements.

## R4–R5. Construction and proof

**R4.** A pressure spline with a first-law quadrature, a free-energy polynomial and a density spline in $\mu$ all require separate shape checks. A constant sound speed can require a jump. Instead integrate the monotone ratio $q=n/\mu$ in an axis that turns the pressure integral into a mean. This $q$ differs from CompOSE $Q_1$.

**R5.** For $dP=n\,d\mu$ and $d\epsilon=\mu\,dn$, set
$$
L=(\mu_2-\mu_1)(\mu_2+\mu_1)/2,\quad
u=(\mu^2-\mu_1^2)/(2L),\quad q_i=n_i/\mu_i,\quad D=q_2-q_1.
$$
Then $dP/du=Lq$ and $s=q/(q+\mu^2 q'/L)$, with primes in $u$. For $\mu_2>\mu_1>0$, $q_2>q_1>0$, strict causal area $0<f=(\Delta P/L-q_1)/D<1$ and $0<s_i<1$, write $q=q_1+D y$, $g=y'$. It suffices to construct continuous positive $g$ with
$$
g(0)=l=r_1,\quad g(1)=r=r_2,\quad r_i=\frac{Lq_i(1-s_i)}{D\mu_i^2 s_i},\quad
\int_0^1 g=1,\qquad \int_0^1 (1-u)g(u)\,du=f .
$$
The weighted integral follows by exchanging the order of integration in $\int y$. Define $y(0)=Y(0)=0,\ Y'=y$. The physical reconstruction is
$$
\mu=\sqrt{\mu_1^2+2Lu},\quad n=\mu q,\quad P=P_1+L(q_1u+D Y),\quad
F=\mu-P/n,\quad \epsilon=\mu n-P .
$$
The two integrals enforce $n_2,P_2$ and hence $F_2$. The endpoint slopes enforce $s_1,s_2$. Positivity gives $0<s<1$ and $d\epsilon/d\mu>0$. Also $dF=P\,dn/n^2$, so positive $P_1,F_1$ suffice. The pressure is $C^2$ inside the bridge. Endpoint smoothness is relative to the supplied derivatives.

1. **Three equal pieces.** Linear interpolation of $g$ at thirds has the two required integrals when its inner ordinates are $(-18+54f-5l+2r)/6$ and $(36-54f+2l-5r)/6$. Use this branch only for safely positive ordinates.
2. **Adaptive positive profile.** Put $m=\min(f,1-f)$, $b=m$, $h=m/[4(1+l+r)]$. Start from floor $b$ with two linear ramps of width $h$ reaching $l,r$ at the endpoints. Their signed excess areas are $a_L=h(l-b)/2$, $a_R=h(r-b)/2$. The base area $A=b+a_L+a_R\le9m/8$ and weighted moment $J=b/2+a_L(1-h/3)+a_R h/3$ leave mass $B=1-A$. Add a triangular tent of area $B$ centered at $z=1-(f-J)/B$, half-width $w=\min(z,1-z)-h$ in the outer thirds ($z\le1/3$ or $z\ge2/3$) and $0.9[\min(z,1-z)-h]$ otherwise and height $B/w$. Its moment is $B(1-z)$. The positive base has $0<A\le9m/8<1$. Both $J$ and $A-J$ are bounded above by $m/2+h(l+r)/2\le5m/8$, so both $z$ and $1-z$ are at least $3m/8>h$. The tent meets at most one ramp at a shared knot and $g\ge\min(b,l,r)>0$. In the central third the reduced width prevents a vanishing gap near $z=1/2$. The branch boundaries can change the profile discontinuously as input data change. This is a deterministic shape choice. Neither the formula nor the two moments imply microscopic uniqueness.

## R6–R10. Checks, limits and computational contract

**R6.** For $D=0$ only the luminal constant-$q$ limit is possible under non-strict causality. With $D>0$ an endpoint mean on the boundary would require an instantaneous change. These cases are outside this strict smooth family. Physical first-order transitions remain separate. Sampling cannot prove the sign of the continuous margin. For example with $n=.05\exp(.2t)$, $P=.1+9.995t+2t^2$ and $\epsilon(0)=49.8750006$, integrate $\epsilon'=.2(\epsilon+P)$. All 401 uniform samples give $s<1$ but $s(.00125)>1.00000011$.

**R7.** Independent symbolic integration of the equal-thirds profile and tent moments recovers the coefficients above. Exact rational checks span six means and five slopes per end, including very narrow ramps. Numerical conditioning must be checked separately.

**R8.** The theorem is a sufficient construction for specified endpoints. It provides neither a unique transition density nor a blanket certificate for source data, pressure interpolants selected downstream, or stellar observables. A strong check on *any* retained cell follows from $q$ nondecreasing, which requires $Lq_1\le\Delta P\le Lq_2$. Positivity and $\Delta P/\Delta\epsilon\le1$ alone do not enforce it.

**R9.** Over any partial linear piece of length $t$ with rates $g_a,g_b$, propagate $Y\gets Y+t y+t^2(2g_a+g_b)/6$ then $y\gets y+t(g_a+g_b)/2$. Use extended precision for near-cancelling moments. Pin every structural breakpoint in the exported grid. Bounds on $s$ follow by replacing $\mu^2,g,q$ in $1/(1+\mu^2Dg/(Lq))$ by their independent extrema. Such enclosures can be conservative.

**R10.** Freeze the two branches and deterministic search policy for implementation. Require analytic integral closure, a resolved binary64 export, independent checks of endpoint sound speeds, and an explicit retained-cell disposition. Keep the existing default and jump methods. Compare against native baselines on identical sources, with failure rows preserved.
