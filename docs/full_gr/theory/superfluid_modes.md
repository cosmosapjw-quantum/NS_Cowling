# G26 — two currents in a spherical relativistic star

## Which calculation answers which question?

The polar stellar calculation solves for the spacetime, baryon displacement and chemical imbalance on a smooth KR3 TOV background with a specified synthetic core. The independent published benchmark uses the non-radiating, decoupled relative-current equation on a reconstructed model-A background. A conservative radial stellar calculation supplies an independent check of branch identity. The inputs to each experiment, including the two different KR3 composition laws, are recorded in its own directory under [G26](../../../artifacts/full_gr/G26/).

We take signature $(-,+,+,+)$, use $x^0=ct$ and perturbations proportional to $e^{-i\omega t}$. Negative $\mathrm{Im}\,\omega$ denotes decay. The dimensionless polar matching frequency is $k=GM\omega/c^3$. Model A instead uses $\kappa=\omega R/c=k/C$, where $C=GM/(Rc^2)$. Its tabulated cyclic frequencies are $\nu/[c/(2\pi R)]=\kappa$. $R$ is always the circumferential radius of the entire star. The superfluid occupies only the part allowed by the local material model.

## Thermodynamics and independent variations

In the local cold control, let $J_i^a=n_i u_i^a/c$, $n_i^2=-J_i^aJ_{ia}$, and $z=-J_n^aJ_{pa}$. The master density is
\[
 \Lambda=-\epsilon_0(n_n,n_p)-A(z-n_n n_p),\qquad
 \epsilon_0=\sum m_ic^2 n_i+\tfrac12 \boldsymbol{n}^TK\boldsymbol{n}.
\]
The charged constituent is a single locked component. There is no dynamically independent heat, electron or magnetic-field displacement in this control. $K$ and $A$ carry units of energy times volume. $\mu_i=\partial\epsilon_0/\partial n_i$. Differentiation with respect to the currents gives
\[
 \mu^i_a=(\mu_i-A n_j)J_{ia}/n_i+A J_{ja},
 \quad \Psi=\Lambda-\sum_i J_i^a\mu^i_a,\quad
 T^a{}_b=\Psi\delta^a_b+\sum_i J_i^a\mu^i_b .
\]
The bulk equations are $\nabla_aJ_i^a=0$, $J_i^a\nabla_{[a}\mu^i_{b]}=0$ and the Einstein equations. In a comoving state the longitudinal quadratic action has kinetic matrix $H=\mathrm{diag}(n_i\mu_i)-A n_n n_p (1,-1)^T(1,-1)$ and stiffness $S=\mathrm{diag}(\boldsymbol n)K\mathrm{diag}(\boldsymbol n)$. Characteristic values solve $Sq=(v/c)^2Hq$. Both matrices must be positive definite and both eigenvalues in $(0,1]$. These tests are local to the comoving state. A single background function $p(\epsilon)$ supplies neither this second variation nor a critical-temperature profile.

Locking projects both displacements onto $e=(1,1)^T$. It gives one characteristic $(v/c)^2=e^TSe/(e^THe)$. Decoupling can instead factorize two independent operators while retaining their two spectra. In a beta-equilibrated material the baryon and relative coordinates diagonalize kinetic energy when the baryon coordinate is enthalpy weighted. For a general basis transform $J=PJ'$, kinetic and elastic forms transform by congruence, $H'=P^THP$ and $S'=P^TSP$. This does not identify the cold control with the finite-temperature model A. The latter needs the temperature-dependent mobility $h$, chemical derivative $B$ and thermal-domain edges.

## Polar boundary-value problem

The synthetic core uses $\epsilon_0(n)+S_0[n_e-n x_{\rm eq}(n)]^2/(2n)$ with finite relative mobility. The six interior unknowns are $H_1,K,W_b,X,D,U$ with $U=xD'$ and $x=r/R$. The first four are the ordinary Lindblom–Detweiler variables in the repository normalization. $D$ is the scaled chemical imbalance. Composition gradients enter both the common compression and the chemical equation. When the gradient vanishes, the counter-moving sector can carry a mode with zero metric perturbation. Imposing a locked current instead eliminates the last two amplitudes while retaining the frozen-composition compressibility. The outgoing solution uses the repository Schwarzschild polar exterior and matches to the fluid surface. The pole search is local; each stored search has a seed, matching residual and conditioning diagnostics.

The hard-core boundary imposes a no-through relative current. At a soft thermal boundary $h=0$, finite-energy regularity supplies the limiting chemical equation; simply imposing a hard wall would change the problem. In the absence of a surface layer the ordinary $H_1,K,W_b,X$ traces match. Algebraic $H_0$, normal baryon flux and Lagrangian pressure provide additional trace diagnostics. A normal region has four first-order bulk variables. In an empty superfluid interval the relative block drops out of the system. Treating an arbitrarily small region as an absent one at finite temperature would erase physical counter-modes.

An independent local characteristic check uses a two-current half-space meeting a locked half-space. The symmetric impedance $Z$ solves $ZH^{-1}Z=S$. With $d=\sqrt{\det S/\det H}$ it is
\[
 Z=(S+dH)/\sqrt{\mathrm{tr}(H^{-1}S)+2d}.
\]
This follows from Cayley–Hamilton applied to $H^{-1/2}SH^{-1/2}$. For incident velocity $a$, reflected velocity $b$, locked velocity $u$ and positive right-side impedance $z_r$, matching gives $b=eu-a$, $u=2 e^T Z a/(z_r+e^TZ e)$. It follows directly that $a^TZ a-b^TZ b=z_r u^2$. This is a local normal-incidence control of the conservative flux, with no curvature or radiative damping in its assumptions.

## Source comparison and mode identification

For the decoupled $\ell=2$ source comparison set $U=x^\ell D$. With $g_{tt}=-e^{2\Phi}$, $g_{rr}=e^{2\lambda}$ and $B<0$, the weak operator is
\[
 -(x^2h e^{-\lambda}U')'+\ell(\ell+1)h e^\lambda U
   =\kappa^2\,\frac{-x^2e^{\lambda-\Phi}}{B}\,U .
\]
Regularity imposes $U=O(x^\ell)$ at the center. At a hard no-flow edge $U'=0$. At a simple thermal zero of $h$, the finite-energy branch has vanishing weighted flux; the logarithmic solution is excluded. Common rescaling of $h$ and inverse rescaling of $B$ leaves the eigenfrequencies unchanged. Fig. 3 supplies the radial mobility in physical units. The chemical derivative and geometry are reconstructed independently of the nine target frequencies. Table I of Gualtieri et al. supplies **two decoupled calculations**. Its columns cannot test radiative damping or a coupled avoided crossing. Source geometry, covariates and numerical differences are recorded alongside the evidence.

For a conservative eigenfield the reported co-moving fraction uses its squared kinetic norm in the common channel, divided by the sum of the common and relative kinetic norms. On the continuation strip, normalized radial eigenfields are linked by weighted overlap on a fixed background. The polar complex-frequency diagnostic integrates positive fluid kinetic weights for both radial and horizontal displacements. It measures internal motion, not the total gravitational or canonical energy of a radiating mode. A change of character is meaningful along a specified material path; there is no universal ordering of the full radiative spectrum.

## Inputs for subsequent work

Downstream callers need the equilibrium identity, individual chemical responses, entrainment or mobility and its normalization, a temperature convention, active intervals and the boundary law. The thermal map accepts redshifted temperatures in kelvin and carries the background identity. The material master function, finite-temperature coefficients and independent chemical-control law are distinct inputs. Extra heat transport, reactions, electromagnetic dynamics and elastic traction require additional constitutive data. The research modules can be imported directly from compose_modes. The existing installed production request schema has no certified superfluid release.

Primary references: [Gualtieri et al., 2014, §§III–IV and Appendix A](https://arxiv.org/abs/1404.7512), [Gusakov et al., 2013, decoupling and dissipation](https://arxiv.org/abs/1211.2452), [Wong, Lin & Leung, two-fluid master function](https://arxiv.org/abs/0812.3708).
