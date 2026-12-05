# G04: covariant linearization and reduced equation contract

Scope: first-order perturbations of static, spherical, cold, isotropic single-fluid G03 backgrounds. Coordinates (x^0=ct in km,r in km,theta,phi), signature (-,+,+,+), time exp(-i omega t) with omega in rad/s and w=omega/c_km in km^-1. Geometrized epsilon=G epsilon_SI/c^4, pressure=G P_SI/c^4 in km^-2, mass m=GM_SI/c^2 in km. Use G01 exact convention and G02 explicit closure, G03 actual vacuum-matched geometry. No stellar perturbation eigenvalue solve. Parent 6cdb3403dc06a7751489ef0b75ed6501f2adff42. Old Cowling runtime/API and immutable plan untouched.

## R1-R3. Field equations, source chart, distinctions

Define E_ab=G_ab-8pi T_ab in geometric units, T_ab=(epsilon+P)u_a u_b+P g_ab, u^a u_a=-1. Eulerian perturbations h_ab=delta g_ab, delta u^a, delta epsilon, delta P and Lagrangian displacement xi^a. The equation is delta E_ab=0, accompanied by variation of baryon conservation and a declared constitutive closure. Neither setting h=0 nor setting compactness small is the full linearized system. The background is required on shell for pure gauge delta E=0. Arbitrary ansatz is not assumed on shell.

Source comparison:
- Thorne & Campolattaro 1967, ApJ 149,591, doi:10.1086/149288, Sec I and Paper I scope: coupled nonradial tensor harmonic stellar perturbation. Original primary text and Exa bibliographic identity; do not transcribe unverified coefficients.
- Detweiler & Lindblom 1985, ApJ 292,12, Sec II (5)-(11), Sec III (12)-(17), center and surface discussion: H1,K,W,X four first-order variables, H0 algebraic constraint and V via pressure variable. Choose this chart for G07 because H0 denominator 3m+(ell+2)(ell-1)r/2+4pi r^3P>0 for r>0, ell>=2, m,P>=0; does not divide by the coefficient of H1 that can vanish. V reconstruction still contains w^2, H and surface factors; no claim of regularity at w=0 or arbitrary surface. Exact source phase and tensor factors still G07 obligations; ADS PDF text inspected, screenshot failed. Avoid adopting the noisy machine transcription of (6) as an equation. G01 convention comparison retained.
- Kokkotas & Ruoff, gr-qc/0011093v1, Sec 2.1, Eqs (2)-(17): radial master, actual p.2 rendered, zeta=r² exp(-Phi)xi, Delta P=0; their exp(+i omega t) maps to canonical same-complex-field omega -> -omega. Their squared frequency unchanged, their geometric rho is total energy density, not rest-mass density. G05 owns numerical BVP and source benchmark.
- Campolattaro & Thorne 1970, ApJ 159,847, Sec II, III(c)-(g), Eqs (14)-(15),(20),(21b,e): exceptional ell=1 polar fourth-order source chart, two central constants w,h, two independent surface rows fixing matching to COM exterior, no dipole radiative degree; odd is stationary rotation. Original uses +--- metric, so no automatic tensor component import; explicit sign and phase map in G06. Text verified including source's rank conclusion, screenshot unavailable. A later gauge-reduced second-order formulation (Takata, SciSpace abstract) is not a contradictory count: the CT source-chart order includes auxiliary gauge/metric data. No independent full CT reduction or stationary degeneracy dimension claimed.
- Chandrasekhar & Ferrari 1991 I, doi:10.1098/rspa.1991.0016, Sec 11 referenced by III, doi:10.1098/rspa.1991.0104, Sec 2 Eqs (1)-(6): nonzero-frequency odd perfect-fluid wave, vacuum RW potential. Author/repository text inspection, screenshot cache miss. Original source conventions for e,P may absorb 4pi, not reused without map. Corrected 1995 Kokkotas imaginary-frequency table caution remains G08/G14.
- Martel & Poisson gr-qc/0502028v1 Sec III, IV (4.13)-(4.22), V (5.14)-(5.18), VIII. Actual p.5 rendered, verifies vacuum harmonic residual dependency and gauge-invariant diagnostics; no assumption vacuum expressions apply unmodified to stellar matter.

All source links and retrieval states in source_receipt.json. Source equations support conditional dimension counts; actual independently derived/checked reduced system in G04 is radial, and local vacuum axial reconstruction numerical. Full interior polar, dipole, axial BVP remain G06-G08. Do not label them implemented based on counts.

## R4-R5. General covariant operator and fluid map

Use curvature convention R^a_bcd=partial_c Gamma^a_db-partial_d Gamma^a_cb+Gamma^a_ce Gamma^e_db-Gamma^a_de Gamma^e_cb. In this convention R_bd=R^a_bad. Inverse variation delta g^ab=-h^ab. Connection variation is a tensor:
 C^a_bc=delta Gamma^a_bc=1/2 g^ad(nabla_b h_dc+nabla_c h_db-nabla_d h_bc).
 Then delta R_ab=nabla_c C^c_ab-nabla_b C^c_ac.
 delta R=g^ab delta R_ab-h^ab R_ab.
 delta G_ab=delta R_ab-1/2 h_ab R-1/2 g_ab delta R.
The native point implementation uses equivalent partial derivative expansion. With M_dbc=partial_b g_dc+partial_c g_db-partial_d g_bc and I=g^-1, Gamma=I M/2; delta I=-I h I; partial_k I=-I(partial_k g)I; partial_k delta I=-(partial_k I)hI-I(partial_k h)I-Ih(partial_k I). Form C and partial C by the product rule, then delta Ricci from derivative and quadratic terms. Python NumPy and Fortran real ABI evaluate identical geometric contract; complex perturbations use separate real/imag calls, no complex ABI dependence or silent fallback. A separate nonlinear mpmath Ricci implementation with direct loops and 70 digits differentiates the full nonlinear Einstein tensor, not a copied linear residual.

For mixed S^a_b:
 delta S^a_b=g^ac delta S_cb-h^ac S_cb,
 delta(nabla_a S^a_b)=nabla_a delta S^a_b+C^a_ac S^c_b-C^c_ab S^a_c.
For current J^a=n u^a, delta(nabla_a J^a)=nabla_a delta J^a+C^a_ac J^c. Keeping delta Gamma terms is essential. Apply to G, T and E with matching raised-index variation. Contracted Bianchi gives identity delta(nabla_a G^a_b)=0 for any smooth metric perturbation even off-shell; for E background on shell, nabla_a delta E^a_b=-8pi delta(nabla_a T^a_b). It does not imply arbitrary perturbation solves E=0.

With delta Q=Delta Q-Lie_xi Q, define q^ab=g^ab+u^a u^b and Delta g=h+Lie_xi g. Comoving baryon conservation and normalization give
 Delta n/n=-1/2 q^ab Delta g_ab, Delta u^a=1/2 u^a u^b u^c Delta g_bc,
 delta u^a=Delta u^a-Lie_xi u^a,
 delta epsilon=H Delta n/n-xi^a partial_a epsilon,
 delta P=B Delta n/n-xi^a partial_a P,
 H=epsilon+P, B=H chi_1=Gamma1 P.
This is cold adiabatic single-fluid response, no entropy source; frozen composition or equilibrated B chosen explicitly. δu_a=h_ab u^b+g_ab δu^b. Thus
 delta T_ab=(delta epsilon+delta P)u_a u_b+H(delta u_a u_b+u_a delta u_b)+delta P g_ab+P h_ab.
Current variation delta J=delta n u+n delta u. Check u normalization and both stress/current connection variations. G03 radial derivative fields enter spherical metric jet. Lambda'' computed via f=1-2m/r, m''=8pi r epsilon+4pi r² epsilon', Lambda''=-1/2(f''/f-(f'/f)^2). Metric jets not available at center/polar coordinate singularity; require actual one-sided bulk gradients; exact Maxwell boundary is not smooth interior. No distributions or junction claims.

## R5-R6. Direct radial reduction and on-shell elimination

For ell=0, absorb the constant Y00 into amplitudes. Areal radial gauge delta Phi=a, delta Lambda=b; radial coordinate displacement xi=x. Let D=Delta P, f=exp(-2Lambda), g=Phi', L=Lambda', U=exp(-2Phi). From TOV:
 m'=4pi r² epsilon, P'=-H g, f'= -2 f L, g+L=4pi r H/f,
 g'=8pi P/f-g²+gL-(g-L)/r.
The last identity is derived independently by differentiating the TOV expression for g and simplifying using m',P'. Use local finite-frequency radial perturbations, not a stationary charge perturbation.

From mixed rt equation and delta T^r_t=-H dot xi, b=-(g+L)xi, delta m=r f b=-4pi r²H xi. From mixed rr equation:
 a'=(2g+1/r)b+4pi r delta P/f.
Baryon map gives D=-B[xi'+(2/r-g)xi]. Let zeta=r² exp(-Phi) xi. Then
 zeta'=-r² exp(-Phi) D/B,
 D'=-(L+2g)D+H[g²+4g/r-8pi P/f+w² U/f]xi.
Equivalently (P_SL zeta')'+(Q_SL+w² W_SL)zeta=0, where
 P_SL=B exp(Lambda+3Phi)/r²,
 Q_SL=H exp(Lambda+3Phi)/r² [g²+4g/r-8pi P/f],
 W_SL=H exp(3Lambda+Phi)/r².
Here w=omega/c_km; if omega in SI use omega²/c² with metres. These are the source KR (14)-(17) after convention map; G05 solves BVP. Local on-shell evaluator takes arbitrary xi,D,a at a bulk point, derives xi',D',b,b',a',a'' from equations and background. b'' cancels from spherical Einstein equations; set arbitrary zero as an unobservable local second derivative, test mutation. This is not a claim about the actual b'' of a global profile.

Independent exact elimination uses mixed tt mass residual -2 delta m'/r²+8pi delta epsilon, rt, rr and angular residual
 f[a''+(2g-L+1/r)a'-(g+1/r)b'-2b(g'+g²-gL+(g-L)/r)]+U w² b-8pi delta P,
 and Euler residual
 (delta P)' + (delta epsilon+delta P)g + H[a'-w² U/f xi].
SymPy symbolic_audit.py actually returns zero for all four Einstein rows, Euler, compression and baryon divergence after the declared reduced ODE and TOV substitutions, arbitrary e' and B. Wolfram separate direct angular and Euler expression returns {0,0} with symbol warnings retained. In addition, when tt,tr,rr equations and their differential consequences hold as functions, the on-shell radial Bianchi identity reduces to -2 delta E^theta_theta/r=-8pi delta(nabla_a T^a_r); Euler makes remaining angular equation dependent. This is not a prescription to omit angular residual in numerical verification: native full tensor evaluator actually checks it.

## R6-R9. Counts, limits, independent evidence

Conditional finite-frequency smooth isolated single-fluid chart counts (complex amplitudes, global normalization excluded):
| sector | radial order | regular center dimension | independent outer conditions | qualification |
| --- | --- | --- | --- | --- |
| radial l=0 | 2 | 1 | 1 | zeta regular r³ vs singular r^0, D=0; exterior mass perturbation zero for nonzero frequency, lapse gauge |
| polar l=1 | 4 | 2 | 2 | CT chart Eqs20-21, W/r²=w, V/r=-w, H0/r=h, surface independent H0 and H0' row; COM gauge/matching fixes exterior |
| polar l>=2 | 4 | 2 | 2 | DL85 center H1 and X determined by K,W, rank two; H0=K, l V+W=0 leading rank two; free pressure condition and outgoing metric relation after exterior amplitude eliminated |
| axial l>=2 | 2 | 1 | 1 | wave indicial roots l+1,-l; finite-frequency fluid axial current zero; outgoing relation |
| axial l=1 nonzero frequency | 0 | 0 | 0 | no radiative degree and conserved stationary current, no nonzero frequency fluid axial oscillation in this scope |
Exact center indicial ranks and source-chart coefficient ranks executed in symbolic_audit.py. For l=0 gauge-fixed 2D regularity of zeta, l>=2 polar leading constraints, l=1 CT leading map rank two and surface independent rows; dependence on source equations explicit. At special zero frequency, stationary charge/current/gauge quotient may be infinite-dimensional or unresolved; return UNRESOLVED_NULLSPACE, not zero modes counted as eigenroots. No global matrix rank bound at arbitrary frequency, interfaces or exterior chart poles. G06/G07/G08 own actual complete reductions and endpoint implementations. The chart counts are not count of physical time-domain propagating degrees of freedom.

Weak-field GR: let rho=epsilon_SI/c² and g_N=GM/r² (physical acceleration). Newtonian radial mass perturbation delta m_SI=-4pi r²rho xi, delta g_N=-4pi G rho xi. From continuity plus Euler, full D'=rho(omega²+4g_N/r)xi. Setting delta g_N=0 instead gives D'_Cowling=rho(omega²+4g_N/r-4pi G rho)xi. Difference=4pi G rho² xi. The gravitational perturbation is of the same Newtonian order as other terms; it is not eliminated by c->infinity. Actual uniform-energy background coefficient diagnostic, compactness C from 1e-2 to 1e-6, fixed omega_geom²=C/R², r/R=.5, gives full coefficient relative Newtonian difference .0197188 -> 1.9250e-6. Frozen gravitational potential differs from Newtonian full coefficient by 60% for this particular scaling, not a universal frequency error. These geometry-only cases do not admit an incompressible material eigenoperator.

Explicit fixed-metric barotropic Cowling, xi^r=exp(-Lambda)W Y/r², xi^A=-V D^A Y/r². Delta n/n=-(exp(-Lambda)W'+l(l+1)V)/r², delta P=-w² H exp(-2Phi)V from angular Euler. Combine with P'=-Hg and barotropic delta epsilon=delta P/chi:
 W'=(w²r² exp(Lambda-2Phi)V+gW)/chi-l(l+1)exp(Lambda)V,
 V'=2gV-exp(Lambda)W/r².
Symbolic exact elimination and 30 comparisons against actual N04 native scaled W/r³,V/r² ell2 point kernel, max relative 1.8942e-14. No claim of Cowling frozen-composition validity when chi_1 != chi_eq.

Numerical finite audit: five actual G03 backgrounds (two analytic + smooth/M2/M3), 84 local radial jets, six radial fractions, two complex frequencies, explicit frozen/equilibrated for analytic and equilibrium only for locked sources. Max relative full Einstein residual 1.57754e-13, absolute baryon 9.02939e-19 and Euler 1.82453e-22 in declared coordinate units. 30 interior and 15 exterior pure time-gauge shifts with matching Lie displacement (Delta g=0) yield max orthonormal Einstein-matter residual 1.62773e-16; vacuum delta G=0 to numerical roundoff. 9 actual vacuum axial m=0 reconstructions for l=2,3,4, three exterior radii each. f=1-2M/r, Z''+(f'/f)Z'+(w²-V_RW)/f² Z=0, V_RW=f[l(l+1)/r²-6M/r³], h_rA=(r Z/f)X_A, h_tA=i f (r Z)'X_A/w for exp(-iwt). Independent reconstruction and full native tensor residual max 2.94976e-19; flipping h_tA sign rejected. This is local exterior identity, not G08 interior operator or G10 outgoing numerical map. Flat Cartesian TT plane wave with null wavevector checked exactly numerically, off-null mutation rejected.

Generic non-diagonal off-shell polynomial metric jet: three independent 70-digit nonlinear directional derivative comparisons at amplitude ±1e-25. Curvature residual against oracle recorded. Off-shell varied mixed Einstein divergence finite differences over step .01 to 1e-5 converge to ~1e-13; omission of C terms stays ~4.6816e-4. Finite difference truncation and roundoff floors distinct. Radial precision ladder r/R=1e-4,1e-3,1e-2,.1,.9; max relative native versus 70-digit nonlinear reference on the same binary64 jets 6.74014e-11 near center. There the actual E residual 6.2816e-10; high precision on fixed inputs 5.6076e-10, so not all discrepancy is kernel roundoff. At .9 relative difference 3.16734e-16. These are measured errors not rigorous bounds. No center series derivative cancellation concealed.

## R9-R10. Executable equation ledger and later obligations

operators.py exports Jet, NativeOperator, linearize, nonlinear_einstein (reference), tensor_residual, varied_divergence, varied_current_divergence, matter_perturbation_map, spherical_metric_jet, EquationContract, RadialData, radial_reduced, radial_metric_jet, sector_dimensions and cowling_rhs. Direct point tensor residual accepts arbitrary symmetric jets and stress; only radial reduced adapter implemented for finite omega, no hidden gauge fixing. G01 canonical fingerprint and background identity bind contract; source and native hash included. theory/fullgr/conventions.json is the equation/field ledger, not a modification of G01 normative conventions. Units in each orthonormal frame residual km^-2, Euler km^-3, baryon fm^-3/km; coordinate components carry appropriate r factors. Delta P geometric km^-2, xi km, a,b dimensionless, w km^-1; both reduced ODE sides have dimensions xi' dimensionless, D' km^-3. SI conversion fixture uses existing G01 exact unit factors and complex omega without double 2pi. For higher sector charts the Jacobian obligation is to differentiate their actual state map including algebraic reconstruction; not a generated global Jacobian in G04. Current point evaluator linear in h and derivatives. G05-G10 must consume actual background/closure and ledger, not replace finite cutoff or frozen derivative.

C1 exact local/origin G03 parent and prior backup. C2 source and formula trace, separate new module. C3 actual Fortran point evaluator + Python contraction + independent nonlinear mpmath and SymPy. C4 frozen L cap, fresh actual preflight 14680551424 bytes, required 4 GiB; two GiB per-process limit and single science worker. C5 actual generic/finite-frequency radial residual, native point ABI, sector metadata; unavailable reduced operators reject. C6 initial absent module, baryon field missing, three missing sector/generic/typed-interface behaviors each had observed red then green. Symbolic initial baryon assertion returned unsimplified 0*I; corrected by exact simplify/expand, not physics sign repair. C7 all four radial Einstein components plus Euler, current and vacuum/gauge checks, numerical native/independent parity, 2pi/time/connection mutation controls. C8 actual radial scale and off-shell finite difference ladder with distinct precision and roundoff floors. C9 one same-context review; no native delegation exposed, conditional source-chart counts and no full sector promotion. C10 actual node record, prior source byte verification, normal Git publication and backup, fixed successor order. No G05 implementation begun.

## Reproduce (checkout, unused run directory)

Set REPO to checkout and OUT to absolute unused directory. Fresh L preflight requires MemAvailable >=4 GiB. Compile native G04 source:
    mkdir -p "$OUT/native"
    (cd "$OUT/native"; gfortran -O2 -fPIC -shared -Wall -Wextra -Werror -fcheck=all "$REPO/fortran_modes/src/gr_operator_contract.f90" -o libgr_operator.so)
    export PYTHONPATH="$REPO/python_frontend:$REPO/python_frontend/tests/full_gr"
    export G04_NATIVE_KERNEL="$OUT/native/libgr_operator.so" COMPOSE_EOS_NATIVE_CACHE="$OUT/cache"
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
    (ulimit -v 2097152; timeout 90 python3 artifacts/full_gr/G04/symbolic_audit.py "$OUT/symbolic.json")
    (ulimit -v 2097152; timeout 180 python3 artifacts/full_gr/G04/finite_audit.py "$OUT/audit")
    (ulimit -v 2097152; timeout 180 python3 -m pytest -q python_frontend/tests/full_gr/test_equation_contract.py)
Full historical material and G03 regression additionally requires the explicitly compiled/verified G02/G03 test images. Current status is recorded separately in specs/full_gr/dag_status.json; no automatic scientific PASS from executing the commands.
