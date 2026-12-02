# The finite-compactness cubic coefficient in relativistic Cowling

We solved the nonaxisymmetric fluid equations on rotating, oblate, uniform-rotation equilibria with the two G21 spherical compactnesses. The sequences hold the central log enthalpy fixed. The equation of state is \(p=K\rho_0^2,\ \epsilon=\rho_0+p\). With \(e^{im\phi-i\omega t}\), \(m=2\), \(\sigma=\omega-m\Omega=-\Omega\kappa\) and \(\eta=\Omega^2R_0^3/(GM_0)\), we fit \(\kappa=a+b\eta+c\eta^2\). For positive rotation a positive \(b\) gives a negative cubic correction \(-b\Omega^3 R_0^3/(GM_0)\) to the signed corotating frequency. Frequencies use time at infinity. \(G=c=1\) below. The fluid oscillates on the full stationary relativistic metric. Eulerian metric perturbations vanish in the oscillation equations.

| Spherical \(C\) | Branch | Independent \(\kappa_0\) | Matched 3-spin intercept \(a\) | Matched 3-spin \(b\) | 5-spin \(b\) | 3-spin minimum overlap² |
|---:|---|---:|---:|---:|---:|---:|
| .150 | sectoral | .54582124 | .54584956 | .26337 | .26302 | .99728 |
| .150 | secondary axial-led | .41572245 | .41574515 | .22863 | .22868 | .99993 |
| .165 | sectoral | .53127531 | .53130361 | .24743 | .24665 | .99991 |
| .165 | secondary axial-led | .40349623 | .40351886 | .21470 | .21462 | .99979 |

These are empirical Cowling slopes. Each three-spin fit has exactly three observations at measured \(\eta\simeq.0005,.002,.008\). Its quadratic coefficient supplies interpolation flexibility and has no independent accuracy claim. The five-spin fits use a separate set of axis ratios, the \(401\times201\) equilibrium mesh and \(\eta<.009\). Free intercepts avoid amplifying the mesh discretization of the zero-spin background by \(1/\eta\). Dynamic spacetime feedback changes even the leading roots. Computing an absolute full-GR cubic shift requires the rotating-star Einstein–fluid perturbation problem. [Matched profiles and raw frequencies](matched_branches.json) · [Sectoral spin and mesh scans](spin_sequence.json) · [Secondary spin and mesh scans](branch_mesh.json)

## Derivation

In corotating coordinates write \(a,b\in\{R,z\}\) in the quasi-isotropic meridional plane. Let \(N\) be the lapse, \(g_{RR}=g_{zz}=e^{2\alpha}\), \(n=\rho_0\), \(h=(\epsilon+p)/n\), \(c_s^2=dp/d\epsilon\), \(\ell=h u_\phi\), \(D=\sqrt{-g}\,n u^t\), and \(v^i=u^i/u^t\). For uniform rotation the specific canonical energy in the corotating chart obeys \(q_t=-h/u^t=\text{const}\), with \(q_\mu=h u_\mu\). In the signed scalar-amplitude representation \(\xi^a\) is real, \(\xi^\phi=i f\), and \(\delta v^i=-i\sigma\xi^i\). The derivation uses baryon conservation and \(u^\nu(\partial_\nu q_\mu-\partial_\mu q_\nu)=0\). [Gourgoulhon, §§6–7](https://arxiv.org/abs/gr-qc/0603009)

Introduce
\[
 t=u^tu_\phi,\quad C_h=\frac{u^t}{h c_s^2},\quad H=\frac{\delta h}{u^t},\quad
 g=h u^t e^{2\alpha},\qquad B=h u^t(g_{\phi\phi}+u_\phi^2).
\]
Covariant velocity normalization gives \(\delta u^t/u^t=t\,\delta v^\phi\) and \(\delta q_t=-H\). Baryon conservation gives \(C_h H=-d_\xi-\sigma t f\), with \(d_\xi=D^{-1}\partial_a(D\xi^a)-m f\). The remaining momenta are \(\delta q_a=g\delta v^a\), \(\delta q_\phi=tH+B\delta v^\phi\). The meridional and azimuthal Euler equations are
\[
 -i\sigma\,\delta q_a+\partial_a H-\delta v^\phi\partial_a\ell=0,\qquad
 -i\sigma\,\delta q_\phi+i m H+\delta v^a\partial_a\ell=0.
\]
Test the meridional components with \(D\zeta^a\) and the azimuthal component with \(D(\zeta^\phi)^*=-iD f_\zeta\). Integrating by parts and eliminating \(H\) gives the symmetric weak pencil
\[
 \int D\left[
 \frac{(d_\zeta+\sigma t f_\zeta)(d_\xi+\sigma t f_\xi)}{C_h}
 -\sigma\{(\zeta^a\partial_a\ell)f_\xi+f_\zeta(\xi^a\partial_a\ell)\}
 -\sigma^2\{g\,\zeta^a\xi^a+B f_\zeta f_\xi\}\right]dR\,dz=0.
\]
The coefficient of \(-\sigma^2\) has meridional weight \(g\) and azimuthal weight \(B-t^2/C_h>0\). In the Newtonian limit they become \(1,R^2\), \(\ell=\Omega R^2\), \(t=0\) at leading order, and \(1/C_h=c_s^2\) in Newtonian units. For the \(n=1\) physical vacuum \(D\propto h-1\). The surface term vanishes for finite displacements and the baryon equation gives \(\Delta h=0\) there. This permits a moving stellar surface at every \(\eta\). The axis and equator use the regular \(m=2\) axial-led reflection parity.

## Discretization and checks

The code reconstructs enthalpy and density from the relativistic first integral and locates the physical surface along each ray. It differentiates the metric splines on a radial parity subgrid and uses Gauss quadrature in fractional isotropic radius and polar angle. Regular vector polynomials in \(R^2,z^2\) are augmented with analytically baryon-flux-divergence-free functions at the same polynomial degree, including fields tangent to enthalpy surfaces. A kinetic-norm SVD with relative cutoff \(10^{-10}\) precedes the dense companion eigensolve. The published matrix residual is scaled by \(\kappa^2\). Each mode is assigned by its displacement overlap in the positive kinetic norm, with its frequency unconstrained inside \(0<\kappa<1.5\). Raw candidates include nullspace roundoff near zero. [2D pencil](inertial_ritz.py)

An independent areal-radius spherical-harmonic calculation retains the fluid continuity and vorticity equations, sets the axial metric variables to zero and removes the algebraic polar \(H_1\) feedback. It uses the Hartle dragging solution. The sectoral \(\kappa_0\) at \(C=.0002998\) is .66645679, tending toward the Newtonian \(2/3\). At the two G21 compactnesses the spherical limits and the 2D intercepts differ by \(2.2\)–\(2.9\times10^{-5}\). We continue both local harmonic roots through \(\ell_{\max}=8,12,16\) and map their full \(W_\ell,V_\ell,U_\ell\) profiles to the meridional and azimuthal components of each rotating model along rays of constant fractional radius. The azimuth is aligned using the spherical harmonic phase. Swapping the relative sign of axial and polar components gives lower overlaps. The independent profiles diagnose branch identity. [Harmonic calculations](spherical_limit.py) · [Profile projection](matched_branches.py) · [Lockitch, Friedman & Andersson, Eqs. 18–22](https://arxiv.org/abs/gr-qc/0210102)

The matched three-spin fits at polynomial degrees 3, 5 and 6 give sectoral \(b=.26494,.26463,.26337\) at .150 and \(.24810,.24417,.24743\) at .165. At \(C=.165,\eta=.008\), degree 5 distributes squared overlap between nearby roots at .533378 and .533012 (.826 and .189). Degree 6 recovers .99991 for the selected mode. Secondary \(b\) spans .22863–.22934 and .21470–.21518 in the same sweep. Dropping the \(\eta^2\) term at degree 6 gives \(b=.26885,.25063\) for the sectoral branch and .23170,.21700 for the secondary. In the separate \(\eta<.009\) five-spin fits at degree 4, increasing the radial equilibrium resolution from 201 to 401 changes the two sectoral slopes by .00006 and .01107, and the secondary slopes by .00204 and .00174. Grids of 101 radial points lose the weakest positive spin at the requested ratio .9996. The recorded mesh, spin-window, basis and quadrature differences are numerical sensitivities. They supply no statistical confidence interval.

The in-basis matrix residual alone overstates eigenfunction accuracy. We re-evaluated sectoral eigenvectors against a test space one degree richer on \(q+7\) quadrature nodes in each direction. The relative mass-dual residual normalized by \(\sigma^2\|\xi\|_M\) lies between .193 and .970 for the degree-6 enriched cases. Including \(\int D|d_\xi|^2/(C_h\sigma^2)\) in the norm gives .0032–.0379. Plain polynomial trials at \(q=64\), degrees 6 and 8, typically improve these residuals. The diagnostics vary nonmonotonically and give no certified error bound on either slope. [Residual definitions and raw results](weak_residual.py) · [Off-grid residuals](weak_residual.json)

At leading order we also traced the spherical axial metric and polar metric feedback continuously from the GR pencil to the Cowling endpoint. Across 24 equal parameter steps the minimum adjacent fluid-profile cosine in magnitude was 0.999985 for the four tracked modes. The secondary frequencies move from .433189 to .415725 at compactness .150 and from .422649 to .403500 at .165. This continuation identifies the branches of the two leading pencils. Its parameter has no spin interpretation. [Implementation](branch_connection.py) · [Continuation data](branch_connection.json)

## Independent cubic benchmark

In Newtonian Cowling we specialize the \(m=2,\ n=1\) solvability integral in Eq. (4.11) of Lindblom, Mendell & Owen to a frozen oscillatory potential, \(\delta\Phi=0\), and retain the stationary rotational distortion. With \(G=R_0=\rho_c=1\) the rotating specific enthalpy through \(O(\Omega^2)\) is
\[
 h_N={4\over\pi}j_0(\pi r)+{2\Omega^2\over\pi^2}(1-j_0(\pi r))
       -{5\Omega^2\over3}j_2(\pi r)P_2(\cos\theta).
\]
The monopole fixes the central enthalpy and the quadrupole satisfies exterior gravitational matching. The integral gives \(b=.6030914561-.1505894669=.4525019892\) after the factor \(4/3\) from \(\Omega^2/(\pi G\bar\rho)\) to \(\eta\). Evaluating the 2D pencil on this analytic deformed background at \(\eta=.0005,.001,.002\) gives \(b=.452502416\) at degree 6. The absolute discrepancy is \(4.27\times10^{-7}\). The same comparison in Newtonian theory with an evolving gravitational potential has \(b=(4/3)\times .29882550\). This check exercises the free surface, Coriolis terms, compressibility, branch selection and regression independently of RNSID interpolation. [Control and coefficients](newtonian_limit.py) · [Control output](newtonian_limit.json) · [LMO](https://doi.org/10.1103/PhysRevD.60.064006)

## Replay

Run from the repository root with Python, NumPy and SciPy. The short check recomputes the Newtonian 2D coefficient. Passing the original pinned G22 source/build archive also regenerates one physical \(401\times201\) equilibrium in a temporary directory, checks its packet hash, and recomputes the \(C=.150,\eta=.00803759\) sectoral root.

~~~bash
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G21_cubic/finite_spin
python3 "$d/verify.py"
python3 "$d/verify.py" --archive "$G22_ARCHIVE"
~~~

For a full replay, first regenerate the regular and matched fields into one run directory using the equilibrium instructions. The scripts write their respective JSON results alongside the code. [Field regeneration and archive digest](../equilibria/README.md)

~~~bash
python3 "$d/spherical_limit.py"
python3 "$d/branch_connection.py"
python3 "$d/newtonian_limit.py"
python3 "$d/spin_sequence.py" "$RUN/packets"
python3 "$d/matched_branches.py" "$RUN"
python3 "$d/branch_mesh.py" "$RUN/packets"
python3 "$d/weak_residual.py" "$RUN/packets"
~~~
