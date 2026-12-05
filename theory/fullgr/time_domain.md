# G15: independent time-domain response, constrained polar evolution, and tails

## Scope and sources

This is a finite linear initial-value experiment on the G14 KR3 background,
not a nonlinear simulation or proof of generic initial-data completeness.
The energy-density EOS is p=100 km^2 e^2, central mass-equivalent density
3e15 g/cm^3, equilibrium closure, ell=2. The G03 equilibrium and convention
are shared. No G07/G08 frequency eigenfunctions or spectral seeds enter the
IVP initial data or blind waveform fits. Frequencies use exp(-ikT),
T=ct/Mgeom, s=(rstar-rstar_center)/Mgeom, k=omega Mgeom/c. Radius and
all geometric background variables below are in Mgeom units.
Source lock: AAKS gr-qc/9704023v1 Sec II–III; Ching et al
gr-qc/9507034v1 (completeness), and the distinct gr-qc/9507035v1
(late-time behavior, including numerical ghost potentials).
The immutable plan's identifier 9507034 is not the tail paper; both
versions are retained. The AAKS EOS is exactly the local G14 KR3 input.
The AAKS PDF was reused byte-for-byte; both Ching PDFs were downloaded
and hashed. Web page-image retrieval failed; extracted text inspected.
Wolfram simplified the two surface coefficients to n+1 and
3(r-2)/r^4. Initial multi-provider literature call timed out;
no usable independent fresh reviewer or citation from that call is claimed.

## Axial reduced phase space

For ell>=2 in a nonrotating perfect fluid, choose zero covariant toroidal
fluid current. A CPM-type variable Psi yields h0=F Psi+r Psi_s,
h1=r Psi_T/F, F=exp(Phi-Lambda), Z=Psi_T. The regular finite-energy
master obeys Psi_TT=Psi_ss-V_RW Psi,
V_RW=A[J/r^2-6m/r^3+4pi(e-p)], A=exp(2Phi), J=ell(ell+1).
This construction does not describe the stationary current nullspace.
The reconstruction satisfies h0_T=F Z+r Z_s and
h0_r-2h0/r-h1_T=A(J-2)Psi/(r F). The latter follows by using
F F_r=A[2m/r^2+4pi r(p-e)] and F^2=A(1-2m/r).
A separate finite-difference reconstruction measures that equation,
not just the wave evolution stencil residual. Center Dirichlet represents
regular Psi~r^(ell+1); finite compact pulse data vanish there.
The conserved continuum energy is E=1/2 integral(Psi_T^2+Psi_s^2+
V Psi^2) ds; E_T=[Psi_T Psi_s] at boundaries. Positive potential
and homogeneous Dirichlet ends permit an exact leapfrog invariant:
E_{j+1/2}=h/2 sum[(Psi^{j+1}-Psi^j)^2/dt^2
+ D+Psi^j D+Psi^{j+1} + V Psi^j Psi^{j+1}].
The finite causal domain is not an exact transparent boundary.
Full-domain discrete energy checks are meaningful even after reflection;
physical waveform comparisons stop before the causal return.

## Polar AAKS variables and constraint elimination

Use AAKS F=rK, S=A(H0-K)/r (unfactored RW coefficients in their
sign convention), H=delta p/(e+p). The normalization and overall
sign of the extracted Zerilli variable need not match G07 to compare poles.
Set Q=m+4pi r^3p, n=(ell-1)(ell+2)/2, G=exp(Phi+Lambda),
chi=dp/de, B=exp(2Lambda). AAKS 14–17 give
S_TT=S_ss+aS S+bS F,
F_TT=F_ss+aF F+bF S+(1-chi)c5 H,
C=F_ss+c1 F_s+c2 F+c3 S_s+c4 S+c5 H=0.
Coefficients:
aS=2A/r^3 [2pi r^3(e+3p)+m-(n+1)r];
bS=4A^2/r^5 [Q^2/(r-2m)+4pi e r^3-3m];
aF=2A/r^3 [2pi r^3(3e+p)+m-(n+1)r];
bF=2[4pi r^2(e+p)-1/B];
c1=-GQ/r^2, c2=A/r^3[12pi r^3 e-m-2(n+1)r],
c3=-r/G, c4=8pi r^2(e+p)-(n+3)+4m/r,
c5=8pi r A(e+p)/chi in material, zero outside.
Eliminate H only in material. Then
F_TT=chi F_ss-(1-chi)c1 F_s+
[aF-(1-chi)c2]F-(1-chi)c3 S_s+[bF-(1-chi)c4]S.
This is AAKS 18–19, with light-speed exterior F and S equations.
At the smooth n=1 density-vanishing surface chi->0, the finite
ratio (e+p)/chi->Mgeom^2/(2K). The limiting F equation is
F_TT=F_s/R^2+R S_s+3(1-2/R)F/R^3+(n+1)S.
The full free evolution Eq16/28 is also implemented as an exploratory
path, multiplying the H equation by chi before limiting. It is not
the admitted reference. AAKS 29–33 require F,S,F_s,S_s continuous
but F_ss can jump. Centered F_s across this jump introduces an O(h)
error; an interior backward derivative in the limiting surface update
produced instability. Use the exterior forward second-order derivative
(-3F_N+4F_{N+1}-F_{N+2})/(2h). This avoids the cross-jump truncation
and was stable over the tested window. No unconditional stability
theorem or sharp-interface treatment is claimed.

The full evolution with independent H showed long-time nonphysical
growth despite initial constraint convergence; retain that failure.
The accepted constrained variant solves only for S,F and reconstructs
H from the Hamiltonian. A fourth-order independent spatial constraint
diagnostic excludes fixed .35 M bands at center, surface and outer
edge; this differs from the second-order evolution/reconstruction
stencil. The independent reconstructed H equation residual uses the
actual second time derivative and AAKS16 RHS on a fixed interior
annulus. It is not a proof of independent full momentum-constraint
propagation. Time-symmetric data set initial momenta and H_T to zero;
no assertion about generic velocity data. Initial data must also
satisfy center/outer boundary and compact support, not just interior
constraint residual.

## Independent initial data and extraction

Fluid-led data: choose compact smooth polynomial F=(1-z^2)^6
on |z|<1 strictly inside star, S=0; reconstruct H from analytic
F_s,F_ss and exact background coefficient constraint. Spacetime-led:
choose compact vacuum Zerilli pulse Z, H=0. AAKS34 gives
F=r Z_s+[n(n+1)r^2+3nr+6]/[r(nr+3)] Z.
Then AAKS20 yields
S=(n+1)(nr+3)Z/r^3+F_s/r-[(n+2)r-1]F/r^3.
Use analytic derivatives of the polynomial and rational coefficient.
Both are time-symmetric; initial Hamiltonian residual converges,
and all constraints are not assumed solved just because H is eliminated.
Axial data are separate interior displacement and exterior velocity
pulses, not fluid-led (zero toroidal fluid current).
Extract AAKS Zerilli from S,F,F_s at finite exterior radii 25 and 35;
axial Psi at 18 and 28. Same uniform tortoise coordinate, surface
aligned. Independent G03 sampled radial/tortoise map, exact exterior
Schwarzschild inverse. Centered leapfrog with explicit CFL. The
full G03 equilibrium is shared; no production frequency RHS calls in
the time evolution. The new axial local root was discovered after
exploratory waveform inspection and frozen before final campaign,
then checked by G11 contour and compactified collocation. No new
argument-principle count and no w-overtone assignment.

## Response decomposition and causality

A retarded Green function has prompt propagation, QNM pole contributions
and possibly branch-cut integrals. For a simple matching pencil pole
the residue includes the inverse derivative pairing; actual excitation
also depends on projection of the initial data/source onto the dual
solution. A root alone does not imply detectability. A QNM on a real
exterior with Im k<0 is not finite-energy spatial initial data.
For compact support ending at s_max, outer boundary L, observation s_o,
the continuum earliest reflected arrival is T_ref=2L-s_max-s_o.
A finite difference stencil may have faster numerical support; compare
identical grids before T_ref minus a guard band and record threshold
onset. The short-domain mutation reflects, the long-domain comparison
does not show the same return over the selected window.
Blind real-signal matrix pencil (rank 2p for p damped sinusoids),
bounded variable-projection nonlinear least squares and residual FFT
are performed on fixed retarded windows, with no input target pole.
A post-fit target association applies predeclared tolerances and
amplitude ratio. Auxiliary fitted poles do not establish new modes.
Alias, short window, nonoscillatory pencil, low amplitude and post-causal
windows rejected. For generic compact axial initial velocity, the
Schwarzschild timelike ell=2 tail is expected to approach T^-7.
Fit log|Psi| versus log T over three late windows on two radii/two
meshes. Finite-time exponent is a diagnostic, not a numerical
inversion of the branch cut. Time-symmetric interior displacement
late signal was too weak/oscillatory for a reliable tail fit.
The strong-damping G14 higher axial root was not independently resolved.

## Execution and limits

The final frozen campaign consists of 13 cases; 64/128/256 interior
cells for polar, 96/192 for axial, independent half-dt polar spacetime
run, two extraction points per run and finite reflecting-boundary
control. The full semidiscrete RHS is one operator application;
actual grid-point updates and monitor RHS points are separately
reported, not presented as 176336 pointwise evaluations.
The scalar-point interpretation of the S profile cap would not cover
the long-time campaign; the chosen count is whole semidiscrete
operator calls plus frequency-domain RHS, background RHS and geometry
samples. No claim of scalar-operation economy.
The final audit includes all retained and rejected fits, residual
spectra, raw compact initial data, waveforms and convergence indicators.
Weak damping is not certified by these short observations; polar
B target is just outside the raw fit rectangle, but real discrepancy
is within predeclared tolerance and decreases with mesh refinement.
Only the local axial complex target is resolved within observed
window/mesh/extraction scatter. Full momentum constraints, stratified
and material-interface IVP, full independent polar free-evolution
stability, broader spectra and arbitrary precision remain unresolved.
G14 blockers are unchanged; G16 remains a separate node.

Replay from repo root, with verified AAKS and Ching source bytes
(default G15_source_bytes in prior backup root or G15_SOURCE_DIR):
    PYTHONPATH=python_frontend:. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 artifacts/full_gr/G15/finite_audit.py
    PYTHONPATH=python_frontend:. PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -m pytest -q python_frontend/tests/full_gr/test_time_domain.py
The audit records binary64 versions, fixed manifest and source hashes.
