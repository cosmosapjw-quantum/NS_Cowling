# Sharp peak bound and the information needed for a transition density

This extends the fixed-endpoint bound in [the cold matching study](CAUSAL_MOMENT_MATCHING.md) at `fd37d4ec`. The following statements concern the continuum problem in exact arithmetic. A fitted, serialized or reinterpolated table needs its own checks.

## Problem

Take a cold, single-charge equilibrium barotrope with chemical potential $\mu$ including rest energy. Fix $0<\mu_1<\mu_2$, $0<n_1<n_2$, $0<P_1<P_2$, $\mu_1n_1>P_1$ and the two one-sided values $0<s_i<1$. Use MeV for $\mu$, fm$^{-3}$ for $n$ and MeV fm$^{-3}$ for $P$ and total energy density $\epsilon$. Seek $P\in C^2[\mu_1,\mu_2]$ with the prescribed endpoint data and
$$
n=P'>0,\qquad \epsilon=\mu n-P,\qquad
s=\frac{c_s^2}{c^2}=\frac{dP}{d\epsilon}=\frac{n}{\mu n'},\qquad 0<s<1.
$$
In particular $P''(\mu_i)=n_i/(\mu_i s_i)$. The objective is $\min\max_{\mu}s(\mu)$ whenever a minimizer exists. No jump, minimum layer width, bound on higher derivatives or microscopic composition constraint is imposed. Endpoint derivative estimation and endpoint selection are separate problems.

## The sharp infimum

Write $W=P_2-P_1$, $\ell=\log(\mu_2/\mu_1)$, $S_n=\ell/\log(n_2/n_1)$, $S_e=\max(s_1,s_2)$. For a trial cap $0<S\le1$ set $a=1/S$, $r=1+a$ and
$$
A_-(S)=n_1\mu_1\frac{e^{r\ell}-1}{r},\qquad
A_+(S)=n_2\mu_2\frac{1-e^{-r\ell}}{r}.
$$
There is a strictly subluminal bridge exactly when $S_n<1$ and $A_-(1)<W<A_+(1)$. In that domain
$$
\boxed{\displaystyle
\inf_P\max_\mu s(\mu)=S_*=
\min\{S\in[\max(S_n,S_e),1]\mid A_-(S)\le W\le A_+(S)\}<1.}
$$

**Necessity.** If $s\le S$ then $d\log n/d\log\mu\ge a$. Integrating from both ends gives
$$
n_1(\mu/\mu_1)^a\le n(\mu)\le n_2(\mu/\mu_2)^a .
$$
The density ordering requires $S\ge S_n$. Integrating the envelopes over $d\mu$ gives the two work bounds. The lower envelope decreases strictly with $S$ in the interior while the upper one increases strictly. Thus the weak feasible set is closed and nested as the cap increases. For a strictly subluminal bridge continuity on the closed interval gives $\max s<1$, hence strict inequalities at $1$. Conversely those strict inequalities and $S_n,S_e<1$ give a weakly feasible cap below 1.

**Construction.** Suppose $S_e\le S<1$ and $A_-(S)<W<A_+(S)$. Normalize the fractional power by $x=\mu/\mu_1$. Use
$$
L=\mu_1(e^{r\ell}-1)/r,\quad
u=\frac{x^r-1}{e^{r\ell}-1},\quad q=n x^{-a},\quad
D=q_2-q_1,\quad f=\frac{W/L-q_1}{D}.
$$
Here $L$ has units of energy and $q$ of density. At $S=1$ this normalization rescales $q$ and $L$ reciprocally compared with the earlier study. Since $Lq_1=A_-(S)$ and $Lq_2=A_+(S)$, $D>0$ and $0<f<1$. Now $du/d\mu=x^a/L$ and $dP/du=Lq$. Write $q=q_1+D y$, $y(0)=0$, $dy/du=g$. It suffices to choose a continuous nonnegative rate with
$$
\int_0^1g\,du=1,\qquad \int_0^1(1-u)g\,du=f,\qquad
g_i=\frac{L q_i}{D\mu_i x_i^a}(s_i^{-1}-a)\ge0.
$$
Zeros at an endpoint are allowed precisely when its speed saturates the cap. Reconstruct
$$
n=x^a q,\qquad P=P_1+L\left[q_1u+D\int_0^u y(v)\,dv\right],\qquad
s=\left(a+\frac{\mu x^a D g}{L q}\right)^{-1}.
$$
The moments give $n_2,P_2$ by integration, and $g_i$ fixes $s_i$. Thus $P\in C^2$, $0<s\le S$, and $d\epsilon=\mu\,dn>0$ so total energy remains positive.

For an explicit rate, put $b=\min(f,1-f)$ and $h=b/[4(1+g_1+g_2)]$. Use a floor $b$ with linear ramps of width $h$ to the two endpoint values. Set $c_i=h(g_i-b)/2$. The area and weighted moment of this base are
$$
A=b+c_1+c_2,\qquad J=b/2+c_1(1-h/3)+c_2 h/3.
$$
The base is positive inside, $0<A\le9b/8<1$ and $J,A-J\le5b/8$. Add a symmetric triangular tent of area $1-A$ at $z=1-(f-J)/(1-A)$. Both $z$ and $1-z$ exceed $h$ since each is at least $3b/8$. Every half-width $0<w\le\min(z,1-z)-h$ works with height $(1-A)/w$. Its weighted moment is $(1-A)(1-z)$. This proves existence even when an endpoint rate vanishes.

Every $S_*<S<1$ gives the strict work inequalities, so the lower bound is sharp. Taking $S=S_*+(1-S_*)2^{-k}$ for integers $k\ge1$ gives bridges with peak excess at most $(1-S_*)2^{-k}$. Their narrowest features need not remain resolvable at fixed precision or mesh size.

## Attainment and counterexamples

1. If both work inequalities are strict at $S_*$ then $S_*=S_e>S_n$. Otherwise the cap could decrease by continuity. The construction at $S_*$ attains the minimum. Different tent widths give infinitely many distinct minimizers.
2. If a bridge attains the infimum and a work bound is active, equality forces equality everywhere with the corresponding density envelope. The difference has one sign, is continuous and integrates to zero. Hence $S_*=S_n$, **both** bounds coincide and $s\equiv S_*$. This is the unique minimizer exactly when $s_1=s_2=S_*$. Integrate $n=n_1x^{1/S_*}$ from $P_1$ to obtain it.
3. Every remaining boundary case has an infimum with no minimizer. In particular one active work bound with $S_*>S_n$ or coincident bounds with incompatible endpoint speeds cannot be attained. Requiring exact saturation in these cases would silently change the endpoint data or the admissible class.

The following exact tests use units $\mu_1=n_1=1$, $\mu_2=2$ and $P_1=1/4$. All have $S_*=1/2$. At that cap $A_-=7/3$, $A_+=7n_2/12$.

| $n_2$ | $W$ | $s_1=s_2$ | Outcome |
|---:|---:|---:|---|
| 4 | 7/3 | 1/2 | Unique constant speed |
| 4 | 7/3 | 1/3 | Unattained, endpoint slopes incompatible |
| 6 | 7/3 | 1/3 | Unattained, lower work bound active |
| 6 | 7/2 | 1/3 | Unattained, upper work bound active |
| 6 | 35/12 | 1/2 | Infinitely many minimizers |

In the last case $f=1/2$ and $g_1=g_2=0$. For example $6u(1-u)$ and $30u^2(1-u)^2$ both integrate to one and have weighted moment $1/2$ by symmetry. This ambiguity survives exact endpoint slopes.

For a continuous piecewise linear rate, a separate peak check uses $u=u_0+h t$, $q=B+d t+e t^2/2$ on $0\le t\le1$. Then $1/s=a+(H_0+r t)q_t/q$ with $H_0=(\mu_1+rL u_0)/(Lh)$. Evaluate both ends and the real interior roots of
$$
\tfrac12 e(rd-H_0e)t^2+e(2rB-H_0d)t+(rd+H_0e)B-H_0d^2=0 .
$$
This is the numerator of the derivative of $(H_0+r t)q_t/q$. A vanishing polynomial gives constant speed on that piece. Near equality, arithmetic guards or an independent higher precision evaluation are needed. A positive cap gap certifies approximate optimality only when the implementation also verifies the reconstructed peak, endpoint data, work and exported resolution.

## Identifiability of the physical transition

The smooth objective alone cannot select a microscopic transition. For any admissible pressure $P$ and any interior chemical potential $\tau$, write $z_+=\max(z,0)$ and consider two possible phase pressures
$$
P_c=P-\eta(\mu-\tau)_+^3,\qquad
P_k=P-\eta(\tau-\mu)_+^3.
$$
For sufficiently small $\eta>0$ both are admissible on the interval in the sense of strict positivity, stability and subluminality. These are open conditions in the $C^2$ norm on a compact interval, with $\mu P''-P'>0$. The equilibrium pressure at each chemical potential is the larger phase pressure, since the grand potential density is $-P$. Thus $\max(P_c,P_k)=P$, yet the preferred phase changes at any chosen $\tau$ with density $P'(\tau)$. Even knowing the entire smooth equilibrium barotrope leaves this phase identity undetermined.

If only the endpoint data are given, a first-order transition is also possible in a larger class. Take
$$
P_c=P-\xi(\mu-\tau)(\mu-\mu_1)^3,\qquad
P_k=P+\xi(\mu-\tau)(\mu_2-\mu)^3
$$
for sufficiently small $\xi>0$. The coefficient units are $[\eta]=[P]/[\mu]^3$ and $[\xi]=[P]/[\mu]^4$. The retained endpoint jets through second order are unchanged. The branches cross once, at $\tau$, with
$$
\Delta n=\xi[(\tau-\mu_1)^3+(\mu_2-\tau)^3]>0,\qquad
\Delta\epsilon=\tau\Delta n .
$$
This example lies outside the smooth optimization. A first-order transition has two coexistence densities.

A physical identification requires independently specified competing phases on common support, compatible mass and charge conventions, and an equilibrium criterion. For example, if two such pressure branches exhaust the stable candidates and have a unique transverse crossing with the appropriate ordering, their crossing and one-sided derivatives determine the coexistence chemical potential and densities. A density prior or deterministic shape prescription alone does not supply these data. A unique numerical choice among degenerate minimizers requires an additional criterion with its own existence and uniqueness argument.
