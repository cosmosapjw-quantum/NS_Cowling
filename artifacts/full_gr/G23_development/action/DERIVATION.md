# G23 bulk equations and the moving stellar boundary

Consider a smooth, cold, barotropic perfect fluid in uniform rotation. Use signature \((-+++)\), \(x^0=ct\), \(u^au_a=-1\), \(u^a=u^0[(\partial_0)^a+(\Omega/c)(\partial_\phi)^a]\), and \(R^a{}_{bcd}v^b=[\nabla_c,\nabla_d]v^a\). All derivatives act on the actual background. A physical application requires a matched vacuum exterior, a regular axis/center and baryon density \(n\). Define \(p=n\epsilon'-\epsilon\), \(w=\epsilon+p\), and \(\chi=dp/d\epsilon=c_s^2/c^2\). Here \(\epsilon,p\) are energy densities.

## Material reduction

Write \(\Delta=\delta+\mathcal L_\xi\), \(H_{ab}=h_{ab}+2\nabla_{(a}\xi_{b)}\), \(h_{ab}=\delta g_{ab}\), \(P^{ab}=g^{ab}+u^au^b\). The pullback keeps the densitized baryon current fixed. Its norm divided by the metric volume yields \(\Delta n/n=-P^{ab}H_{ab}/2=D\). Normalizing the tangent to each matter trajectory gives \(\Delta u^a=u^au^bu^cH_{bc}/2\). Choose \(\xi^0=0\) by fixing the representative along each worldline. The Eulerian material variables entering the numerical operator are therefore
\[
 \delta\epsilon=wD-\xi^a\partial_a\epsilon,\quad
 \delta p=w\chi D-\xi^a\partial_a p,\quad
 \delta u^a=\tfrac12 u^a u^bu^cH_{bc}-\mathcal L_\xi u^a,\quad
 \delta u_a=g_{ab}\delta u^b+h_{ab}u^b.
\]

For an explicit piece of the action Hessian let the material-chart metric be \(g+\lambda H\), \(A=g^{-1}H,\ T=\mathrm{tr}\,A,\ U=H_{ab}u^au^b,\ V=T+U\). The volume ratio is \(d=\sqrt{\det(1+\lambda A)}\), and \(n_\lambda/n=\sqrt{1-\lambda U}/d\). Twice differentiating \(d\epsilon(n_\lambda)\) at zero gives
\[
 \epsilon\left(T^2/4-\mathrm{tr}(A^2)/2\right)
 +w\left[-TV/2-U^2/2+\mathrm{tr}(A^2)/2+(1+\chi)V^2/4\right].
\]
This contributes with the factor \(-\sqrt{-g}/c\) to \(S_m''\). For a nonlinear metric path add the first variation evaluated on its acceleration. Polarization of this expression gives its symmetric mixed variation. Metric variation of \(S_m=-(1/c)\int\sqrt{-g}\epsilon(n)\,d^4x\) at fixed material labels gives \(\sqrt{-g}\,T^{ab}\delta g_{ab}/(2c)\). For a displacement test \(\eta\) the change in the pulled-back metric includes \(\mathcal L_\eta g\); integration by parts gives \(-\nabla_a T^a{}_b\) in the interior. The Einstein–Hilbert term with its metric boundary term supplies \(-c^3\sqrt{-g}G^{ab}\delta g_{ab}/(16\pi G)\) in the bulk. Linearization on a background solution gives the Hessian rows below. A physical boundary also requires the surface terms given below.

## Strong-form rows

Define the difference of connections and its contraction by
\[
 C^c{}_{ab}=\tfrac12g^{cd}(\nabla_a h_{bd}+\nabla_b h_{ad}-\nabla_d h_{ab}),\quad
 L_{ab}=\nabla_c C^c{}_{ab}-\nabla_b C^c{}_{ac},\quad
 L=g^{ab}L_{ab}-h^{ab}R_{ab}.
\]
Split the perturbed stress into its density, acceleration and pressure contributions,
\[
 T'_{ab}=(\delta\epsilon+\delta p)u_a u_b+
 w(\delta u_a u_b+u_a\delta u_b)+\delta p\,g_{ab}+p h_{ab},\qquad
 T'^a{}_b=g^{ac}T'_{cb}-h^{ac}T_{cb}.
\]
The ten unreduced metric residuals and four conservation components are
\[
 E_{ab}=L_{ab}-(h_{ab}R+g_{ab}L)/2-(8\pi G/c^4)T'_{ab},\qquad
 F_b=\nabla_a T'^a{}_b+C^a{}_{ad}T^d{}_b-C^d{}_{ab}T^a{}_d .
\]
Project \(P_b{}^cF_c\) onto three independent spatial test directions. The energy equation follows from baryon conservation and the isentropic first law. In vacuum set \(T,T'\) to zero. With \(Z_b=\nabla^a(h_{ab}-g_{ab}h/2)\), use the reduced rows
\[
 E^{\rm red}_{ab}=E_{ab}-\nabla_{(a}Z_{b)}+\tfrac12 g_{ab}\nabla_c Z^c .
\]
The added Hessian functional in the quadratic action \(S^{(2)}=S''/2\) is \(-c^3/(32\pi G)\int\sqrt{-g}\,Z_a Z^a\,d^4x\). Varying it and integrating by parts yields the displayed trace-adjusted derivative. In addition to the reduced residual, check the original \(E,F,Z\). A coordinate displacement with \(h=\mathcal L_v g,\ \xi=-v\) has \(T'=\mathcal L_vT,\ E=F=0\) by covariance. The change of \(Z_b\) is \(\square v_b+R_{ba}v^a\). Solutions of this residual vector-wave equation can satisfy Lorenz gauge while remaining pure gauge. A physical pole consequently needs boundary regularity, a gauge-invariant response or observable and convergence evidence.

## Boundary rows

Identify the perturbed material worldtube from both sides. With surface tangents \(e_A^a\) and the *same* outward unit spacelike normal \(N_a\), the no-shell Darmois conditions at first order are equality of the induced metric and extrinsic curvature pulled back to that moving surface. A smooth extension of the displacement on either side takes the surface to a fixed coordinate embedding. In this chart the two interface traces use the respective \(H^\pm\). For \(K_{AB}=e_A^ae_B^b\nabla_a N_b\),
\[
 q'_{AB}=e_A^ae_B^b H_{ab},\qquad
 K'_{AB}=\tfrac12 H_{NN} K_{AB}-e_A^ae_B^bN_c C^c{}_{ab}[H].
\]
Indeed \(N_a\) is the normalized gradient of a fixed level set and \(\Delta N_a=N_a H_{NN}/2\). Its tangential derivative yields the first term. The continuity rows are \([q']=0,[K']=0\) with a common surface parametrization. On the fluid side the free surface requires \(\Delta p=\delta p+\xi^a\partial_a p=0\), including a finite surface density when admitted by the EOS. Enforcing Eulerian pressure alone drops a first-order moving-boundary term. This construction assumes a perfect-fluid/vacuum boundary with no surface stress.

## Time convention and polynomial structure

Use \(e^{im\phi-i\omega t}\). After azimuthal reduction, if the time-differential coefficients are \(B_0+B_1\partial_t+B_2\partial_t^2\), they give \(B_0-i\omega B_1-\omega^2 B_2\); every \(x^0\)-derivative contributes \(1/c\). A comoving derivative has factor \(-iu^0(\omega-m\Omega)/c\). In the source's coefficient convention \(\sigma=-\omega\), so \(K_0+\sigma K_1+\sigma^2K_2=K_0-\omega K_1+\omega^2 K_2\). Use the analytically continued bilinear weak form after exterior complex scaling. Outgoing waves behave as \(e^{+i\omega r/c}\) in the leading far-zone phase, so a constant-angle ray decays when \(\mathrm{Im}(\omega e^{i\vartheta})>0\). Finite metric data on the real radial line alone do not specify that continuation. A frequency-dependent exterior map can turn the polynomial problem into a nonlinear one.

## Executed evidence and limits

- `ward_check.py` independently builds \(\delta G\) by varying coordinate Christoffels and derives \(\delta T\) from matter displacement. It also checks \(\mathcal L_vT\) directly. The exact interior *patch* is the singular isothermal sphere with \(ds^2=-r\,dt^2+7\,dr^2/4+r^2[dz^2/(1-z^2)+(1-z^2)(d\phi+dt/5)^2]\), \(p=\epsilon/3=1/(7r^2)\), \(u=r^{-1/2}(\partial_t-\partial_\phi/5)\); dimensionless length/time and \(8\pi G/c^4=1\) here. The calculation keeps \(r,z\) symbolic and strips a common harmonic at \(m=2,\omega=7/5\). All ten Einstein and four conservation components vanish. Nine matter-source entries are nonzero. Omitting both connection variations breaks three conservation components. This generic gauge vector also fails all four Lorenz conditions. Rotation here is a coordinate transformation of a static solution. The singular center lies outside the tested patch.
- `static_mass.py` constructs a physical stationary perturbation on the same isothermal patch in the static chart. With mass in geometrized length units the TOV system is \(m'=3r^2p/2,\ p'=-4p\Phi',\ \Phi'=(m+r^3p/2)/[r(r-2m)]\). Linearize about \(m_0=3r/14\), set \(\delta m=r^{s+1},\ \delta p=B r^{s-2}\). The first equation fixes \(B=2(s+1)/3\), the last gives \(\delta\Phi'=(7/4)(2+B/2)r^{s-1}\), and the pressure equation gives \(sB=-(2+B/2)\). Thus \(2s^2+3s+7=0\). In areal coordinates baryon conservation fixes \(\xi^r=-(21B+7)r^{s+1}/[4(s+3/2)]\), choosing zero homogeneous displacement. A radial coordinate change proportional to \(r^{s+1}\) sets \(Z_r=0\); all four Lorenz conditions and all ten original Einstein rows are checked by exact polynomial remainders for both exponents. The Misner–Sharp mass \(M_{\rm MS}=R_A(1-\nabla R_A\cdot\nabla R_A)/2\) yields \(\delta M_{\rm MS}-(3/14)\delta R_A=r^{s+1}\) at fixed areal radius, distinguishing this stationary tangent from a coordinate displacement. Its real and imaginary parts give two real local profiles. A global central or surface boundary condition has not been imposed.
- `moving_surface.py` independently differentiates the embedding \(r=R+\lambda(1-z^2)e^{2i\phi-i\omega t}\) of a timelike worldtube in Schwarzschild with \(R>2M\). Direct deformation agrees exactly with the material-chart expression in all six nonzero \(K'_{AB}\) for symbolic \(R,M,z,\omega\). Dropping the change in normal fails three components. This is a geometrical test of an interface row, independent of the bulk Ward fixture.
- `material_hessian.py` differentiates the exact determinant/current density for four powers \(\epsilon\propto n^\gamma\) and a nondiagonal perturbation at boosted \(u\). For \(\gamma=4/3\) both the local SymPy calculation and a separate Wolfram Language differentiation give \(-4441/1152\) in units of the unperturbed energy density.
- Run all four scripts with Python 3 and SymPy. Committed JSON files give the local exact results. These calculations specify bulk and surface rows; the assembled two-dimensional stellar Ritz matrices, their residual gauge quotient, regular basis and rotating-star exterior continuation require further validation. No stellar eigenpair or global completeness follows from these identities.

Gao & Shibata v1, pp. 1–2, Eqs. (1)–(3), specifies the matter variables, gauge, spectral convention, free surface, and outgoing scaling, and defers the detailed variational formulation. Krüger & Kokkotas, Sec. II and gauge-violation diagnostics, supplies the independent Hilbert-gauge time-evolution formulation. The explicit variation, surface trace formulas and checks above are derived here. The PDFs read for this calculation have SHA-256 `784561a1487e0c186e39438960dfc63bea5e21dc55e79d11c84d7c5a089a658c` and `546051db44210bde5c21fa6fbcd4d53e9de579bf938181c292be5a6744c5ef1e`, respectively. [Gao & Shibata](https://arxiv.org/pdf/2611.03986v1) · [Krüger & Kokkotas](https://arxiv.org/pdf/2008.04127)
