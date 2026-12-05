# Quadrupole of the fixed-enthalpy baryon measure and its G21 frequency response

The G21 \(n=1\) rest-density polytropes \(p=K\rho_0^2\),
\(\epsilon=\rho_0c^2+p\) are followed at uniform rotation and fixed
central specific log enthalpy. Define the spherical area radius \(R_0\),
compactness \(C=GM_0/(R_0c^2)\), \(\alpha=\Omega R_0/c\), and
\(\eta=\alpha^2/C\). The spherical radius label \(x\) follows
the isobar \(h=h_0(x)\). This experiment computes the \(\ell=2\)
equilibrium correction to the normalized baryon continuity row.
The preceding monopole calculation used the angle-integrated shell
measure. [G23 monopole calculation](../../G23_global/g21_link/README.md)

## Angular transport from circumferential radius

The azimuthal Killing vector \(\varphi^a\) has period \(2\pi\), and
\(L=\sqrt{\varphi^a\varphi_a}\) is the local circumferential radius.
Use the north-hemisphere angular coordinate
\[
 \hat\mu=\sqrt{1-(L/L_{\rm eq})^2}
\]
on each shell, with the antisymmetric extension in the south.
The equatorial value \(L_{\rm eq}\) belongs to that same isobar.
This geometric prescription identifies the angle in two different
equilibrium charts without comparing their polar coordinates directly.
Both families here have \(L/L_{\rm eq}\) decreasing poleward on
each sample isobar. The label reduces to \(\mu=\cos\theta\)
in the spherical limit.

The density of the baryon measure is
\(D=\rho_0\sqrt{\gamma}\Gamma\), where \(\Gamma=N u^t\).
Keep \(\mu\) initially for the Hartle metric. Write the radial
isobar displacement as \(R_0\alpha^2(\xi_0+\xi_2 P_2)\),
the angular metric factor as \(1+2\alpha^2 k_2P_2\), and
the radial metric perturbation as
\(2\alpha^2(m_0+m_2P_2)/(x-2u)\), \(u=m(x)/R_0\) in geometrized
units. Then the quadrupole in \(D/D_0\) per \(\eta\) with fixed \(\mu\)
is
\[
 a_{\theta}= C\left[
  \Lambda'_0 \xi_2+\xi_2'+\frac{m_2}{x-2u}
  +2\Big(\frac{\xi_2}{x}+k_2\Big)
  -\frac{x^2e^{-2\Phi_0}w^2}{3}
 \right],\qquad
 w=\frac{\Omega-\omega_{\rm drag}}{\Omega}.
\]
The final term is the \(\ell=2\) part of the Lorentz factor
\(\alpha^2 x^2 e^{-2\Phi_0}w^2(1-\mu^2)/2\).
The material map contributes its radial derivative \(\xi_2'\),
the shifted static radial metric \(\Lambda'_0\xi_2\), and the
angular metric and radius terms. Density is constant along the
isobar by barotropy. We use \(h_0'=-\Phi_0'\),
\(\xi_2=p_2/\Phi_0'\) with \(p_2=-h_2-x^2e^{-2\Phi_0}w^2/3\).
The ODE yields \(h_2'\), and the TOV equation yields \(\Phi_0''\),
so the code evaluates the derivative analytically from the
integrated background. [Hartle and Thorne (1968)](https://adsabs.harvard.edu/pdf/1968ApJ...153..807H)

Put \(d=C(\xi_2/x+k_2)\). The equator-subtracted angular factor is
\[
 (L/L_{\rm eq})^2=(1-\mu^2)\left[1+3\eta d\mu^2\right]+O(\eta^2),
 \qquad
 \frac{\partial\mu}{\partial\hat\mu}=1-3\eta d P_2(\hat\mu)+O(\eta^2).
\]
The complete \((x,\mu)\mapsto(x,\hat\mu)\) map has a triangular
Jacobian. Its \(x\)-derivative produces no additional determinant
factor. Hence the quadrupole along \(\hat\mu\) is
\[
 a_2=a_\theta-3d
 = C\left[\Lambda'_0\xi_2+\xi_2'-\frac{\xi_2}{x}
          +\frac{m_2}{x-2u}-k_2-\frac{x^2e^{-2\Phi_0}w^2}{3}\right].
\]
Since \(\xi_2=c_1x+O(x^3)\), the combined profile is \(O(x^2)\).
The uncancelled anisotropy in the Hartle polar coordinate would
inject lower radial powers into higher spherical harmonics if
inserted directly into the regular spherical basis.
An independent finite angular pushforward at \(\pm .001\) in
\(\eta\) agrees with the analytic Jacobian derivative to
\(2.64\times10^{-13}\) absolute.

For RNSID, solve the rotating first integral for \(\bar r(x,\mu)\)
as in the monopole calculation and compute the shell measure
density \(B=e^{2\alpha_{\rm RNS}+\beta}(1-v^2)^{-1/2}
\bar r^2\partial_x\bar r\) in its own isotropic coordinate,
with \(\beta=(\gamma-\rho)/2\). Then
\[
 Q_2(x,\eta)=
   5\frac{\int_0^1 B P_2(\hat\mu(x,\mu))\,d\mu}{\int_0^1 B\,d\mu}.
\]
This computes the angular pushforward without differentiating a
finite packet's angular map. Regress the slope at \(\eta=0\) with
a free intercept and quadratic term on each shell. The Hartle
and RNS slopes are fitted radially as \(x^2\mathcal P(x^2)\) in a
Chebyshev basis. The profiles from the 401-point equilibria (28
and 36 angular nodes) differ from Hartle by .47–.79% relative in
the unweighted radial \(L^2\) sample norm. On 201-point equilibria
the discrepancy is 1.08–1.22%. Flux and angular-map corrections
are also measured separately in the original packet coordinates.
The finite-spin extrapolation of their combination agrees with
the direct remapped profile to .10–.29% in that norm. The sample
shells cover \(.035\le x\le .995\).

As an independent limiting check, the Newtonian \(n=1\) equilibrium
has specific enthalpy proportional to \(j_0(\pi x)\), with
quadrupolar correction \(-5\eta j_2(\pi x)/3\) in the same units.
The isobar displacement per \(\eta\) is
\(s=(5/3\pi)j_2(\pi x)/j'_0(\pi x)\).
The predicted Newtonian measure quadrupole after angular transport
is \(s'-s/x\). The Hartle \(a_2\) converges to this independent
profile with respective relative \(L^2\) errors .719%, .145%,
and .0437% at \(C=.00494,.000998,.000300\).
[Newtonian equilibrium control](../../G21_cubic/finite_spin/newtonian_limit.py) ·
[Lindblom, Mendell and Owen (1999)](https://arxiv.org/abs/gr-qc/9902052)

## Harmonic projection and partial frequency shift

For the spherical-basis displacement with fixed \(m=2\), the
radial component is \(W_jY_{jm}/x\). The polar angular
component has coefficient \(V_j\nabla^A Y_{jm}/x^2\).
The axial \(\theta\)-component is \(U_jmY_{jm}/(x^2\sin\theta)\)
in the relative phase used by the repository's LAF pencil and
its finite-spin eigenfunction overlap benchmark. Use \(\hat\mu\)
as the angular variable in these formulas. Dividing
\(\partial_i(D \xi^i)=0\) by \(D\) leaves the extra
\(\xi^i\partial_i(\eta a_2 P_2)\). Multiplying by \(x^2\)
and projecting onto \(Y_{\ell m}\) gives
\[
  \eta\sum_j\left[
   x a_2' G_{\ell j} W_j
   + a_2 K_{\ell j}V_j
   -3m a_2 M_{\ell j} U_j
  \right],
  \quad
  M_{\ell j}=\langle Y_{\ell m},\hat\mu Y_{jm}\rangle,
  \quad G=(3M^2-I)/2,
  \quad K_{\ell j}=\tfrac12[6+j(j+1)-\ell(\ell+1)]G_{\ell j}.
\]
The \(K\) identity follows by applying the sphere Laplacian to
\(P_2Y_{jm}\). The axial term follows from
\((\partial_\theta P_2)/\sin\theta=-3\hat\mu\).
The full harmonic recurrence
\(M_{\ell,\ell-1}=\sqrt{(\ell^2-m^2)/(4\ell^2-1)}\)
is composed before truncation. \(G,K\) couple \(\ell\) to
\(\ell,\ell\pm2\), and the axial gradient couples \(\ell\) to
\(\ell\pm1\) with reversal under \(m\mapsto -m\).
Independent Gauss integration using normalized associated Legendre
functions reproduces every tested entry to \(1.1\times10^{-13}\)
absolute. [LAF (2002), Eqs. (10), (19)](https://arxiv.org/pdf/gr-qc/0210102)

Keep the original stationary metric constraint and dynamical rows
of the G21 pencil. The modified continuity rows couple every
retained \(V_\ell\), which are re-eliminated together. Their
linear response follows from differentiating the rectangular
least-squares normal equations, including the small baseline
constraint residual. The resulting normalized mode tangent
separates the radial, polar angular, and axial angular contributions
within this operator derivative. Evaluate the frequency by an
independent symmetric perturbation (steps .002 and .0007 in
\(\eta\)), with the opposite sign used for numerical differentiation
of the row rather than as a physical spin. All existing static
conditions and the \(U_m(1)=1\) normalization enter both paths.

The partial coefficient \(b\) is dimensionless in
\(\kappa=\kappa_0+b\eta+O(\eta^2)\) with
\(\kappa=-\omega_{\rm co}/\Omega\).
The corresponding term in \(\omega_{\rm co}\) is
\(-b\Omega^3 R_0^3/(GM_0)\).

| \(C\) | Branch | Hartle \(b\), \(\ell_{\max}=18\) | Axial angular part | RNS \(b\), 401 mesh at \(\eta<.035\), \(\ell_{\max}=14\) |
|---:|---|---:|---:|---:|
| .150 | sectoral | +.04889674 | +.04881583 | +.04928070 |
| .150 | secondary | +.02698647 | +.02310827 | +.02719616 |
| .165 | sectoral | +.04810598 | +.04799041 | +.04843840 |
| .165 | secondary | +.02624043 | +.02249200 | +.02641992 |

Changing the Hartle basis from \((\ell_{\max},n)=(14,16)\) to
\((18,18)\) changes \(b\) by at most \(1.5\times10^{-6}\).
The fine Hartle tangent and finite slopes agree within \(6.9\times10^{-6}\).
The maximum fine Hartle off-collocation row residual is \(4.05\times10^{-7}\).
The minimum squared coefficient overlap at this refinement exceeds .99995.
The 401-point estimates with either spin window differ from the
middle Hartle basis by at most \(3.86\times10^{-4}\).
The raw data retain the effect of changing the spin window and
the radial fitting degree. This is a partial continuity-block
derivative in the specified material-shell chart. Changes to the
other dynamical and gravitational operator coefficients, the
displacement transport under the angular remap, and the other
density perturbation terms enter the full third-order frequency.
Combining partial responses requires putting all of them in a
common expansion and coordinate convention.

## Replay

From the repository root, supply the original archived G22 build and
a fresh work directory. The equilibrium generation is the same as
the preceding G21 monopole experiment.

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_transmission/g21_quad
e=artifacts/full_gr/G21_cubic/equilibria
mkdir -p "$RUN"
python3 "$e/build_fields.py" "$G22_ARCHIVE" "$RUN/generated" --index "$RUN/index.json"
cmp "$RUN/index.json" "$e/index.json"
python3 "$d/quadrupole_flux.py" "$RUN/generated/packets" "$RUN/quad.json"
cmp "$RUN/quad.json" "$d/results.json"
~~~

Archive SHA-256 d69a60e8982f0eb04badb6c10c18672a2418a9c02f26546719391ac794cae657.
Every consumed manifest is checked against the existing pinned index.
