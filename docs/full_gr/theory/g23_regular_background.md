# G23: versioned regular equilibrium interpolation and matched tensor rebuild

Parent ce1d93a852703a6af4bc5b9512d584c08ed2dc05, tree f02fc206dc0cda728518a496d8229305a6c5ecef. Scoped G23 development, not a new frozen DAG node. G21 remains PARTIAL_SCOPED, G23 BLOCKED_DEPENDENCY, official next_node null. No accepted rotating physical poles.

## Construction and scope

Use (-,+,+,+), dimensionless isotropic radius x=r_iso/r_e, s=x/(1+x), mu=cos(theta), t'=ct/r_e. The raw packet metric uses mass units; angular velocity in t' units is r_e omega. Write the stationary circular metric using lapse e^nu, radial conformal factor e^alpha, azimuthal factor e^beta and drag omega. Store nu=(gamma+rho_metric)/2, alpha, delta=beta-alpha, omega instead of the four original potentials. For mu parity use a least-squares fit of T_(2j)(mu), j=0..degree/2, on the same retained parity_even radial samples as the locked adapter; fit delta in the factored space (1-mu^2) T_(2j)(mu). The latter is the elementary-flatness condition and avoids dividing noisy nodal values by 1-mu^2. Interpolate each angular coefficient in s by an interpolating cubic or quintic B-spline. Fit all retained raw angular nodes (not independent held-out data); report nodal deviations. The selected case is degree 24, quintic radial interpolation, not an exact interpolation of every raw value.

Near x=0 fit polynomials in x^2 and x^2 mu^2 to the inner data, anchored to the central values. Delta is x^2(1-mu^2) times a polynomial in those invariants. Fit radii .018.. .12; polynomial degree 3 in the squared invariants (degree 2 for the delta factor), normalize powers by .12. Blend center and outer representations on x=.045.. .12 by w(t)=126 t^5-420 t^6+540 t^7-315 t^8+70 t^9; w and its first four derivatives match the constant endpoints. Away from the origin, an even angular polynomial composed with mu=z/x is regular on both axes. In Cartesian coordinates let rho_cyl^2=X^2+Y^2, v=(-Y,X,0) and delta=rho_cyl^2 C. Then

    g_tt=-exp(2nu)+exp(2beta) rho_cyl^2 (r_e omega)^2
    g_ti=-exp(2beta) (r_e omega) v_i
    g_ij=exp(2alpha) delta_ij+2 exp(2alpha) C exprel(2delta) v_i v_j

where exprel(z)=(exp(z)-1)/z with value 1 at zero. The center and axis are manifestly regular in this representation. Wolfram returned the diagonal axis limit and zero equator derivative for the generic polynomial construction (undefined-function warnings were emitted, but the symbolic expressions were returned). This is regularity of a representation, not a proof that the interpolated fields satisfy the stationary Einstein equations. The cubic case is C2 in s, the quintic C4 at simple spline knots; finite smoothness is intentional, and physical matter-surface regularity must be separately assessed.

The adapter is an experimental subclass in this artifact directory. It copies the locked object's immutable source arrays and metadata, reconstructs the surface roots from the inherited first integral, and rebuilds the even surface spline. It does not modify python_frontend/compose_modes/background_adapters.py, the G22 packet bytes, or existing evidence. Identity binds the original interpolation identity, the new parameter set and SHA256 of the new adapter source. Explicit derivative API supports total order <=2 in (s,mu), including signed mu. Numerical library versions are captured in record.json. The source packet has tiny nonzero near-axis/central errors, so regularization can change the equilibrium rather than merely reduce differentiation error.

Context: Gourgoulhon, An introduction to the theory of rotating relativistic stars, https://people-lux.obspm.fr/gourgoulhon/pdf/rotstars.pdf, Eq. (2.32) and quasi-isotropic metric functions; Grandclement and Novak, https://arxiv.org/html/0706.2286v2, coordinate singularities; Paschalidis and Stergioulas, https://link.springer.com/article/10.1007/s41114-017-0008-x, methods for rotating equilibria. These are background references, not validation of this interpolation algorithm.

## Equilibrium and derivative tests

Four variants per model: locked, d16_k3, d24_k5, d32_k5. For each, 28 Cartesian points including the exact origin, axis, equator and interior/exterior radii, three spatial derivative steps .004,.002,.001 (84 points/variant); 27 pointwise manufactured perturbation operator comparisons at different source FD steps, 18 derivative-chain tests for each new variant. Independent Cartesian numerical metric differentiation avoids spherical coordinate singularities. Evaluate F=G-8pi T with EOS reconstructed from the inherited first integral and the uniform-rotation four-velocity on BU0/BU8. Norms are Euclidean Cartesian coordinate component norms, scaled by max(||8pi T||,1); these are not invariant curvature norms. No global equilibrium solve, virial accuracy theorem or continuum surface convergence is claimed.

For BU8 d24_k5: max raw retained-node potential deviation 5.3761e-6, max coordinate surface shift 1.8304e-7 r_e. Center enthalpy matches raw center; equator slope exactly zero and axis delta at sampled points <= roundoff. At h=.001 the sampled center scaled residual changes .0946411 -> .00133279; max interior .452121 -> .0517247; max vacuum exterior .0345893 -> 1.8460e-6. Equatorial pointwise original Einstein linearization comparison at h_source=.0003 and h_background=.0025 changes 1.07423 -> 1.1587e-7. d16_k3 yields a smaller sampled interior residual (.0212992) but larger surface shift (4.3052e-5) and larger derivative discrepancy. d32_k5 does not uniformly improve d24. Select d24_k5 for matched solver replay because of derivative consistency and small surface change, not a demonstrated optimum. This choice retains a significant axis residual.

Independently construct second-order Cartesian jets by product and composition chain rules with three independent spatial variables; use polynomial core representation directly even at the origin, and analytic spline derivatives for outer fields. The axis quotient is evaluated using an exprel series (22 terms in |2delta|<.5). Compare to Cartesian 5-point numerical jets in 336 cases across d16_k3 and d24_k5, same 28 points and 3 steps per model. The largest metric value difference is 1.54e-15, max Einstein difference at finest step 9.46e-7. The BU8 d24 exact-jet interior maximum .0517250 confirms this remaining axis residual is in the interpolated equilibrium, not the chosen Cartesian differentiation step. This audit uses the same curvature contraction routine; it is an independent derivative construction, not a second Einstein formulation.

## Fresh same-identity exterior and global manufactured replay

Rebuild the G23 tensor finite-annulus response (W=1.15-.08i, m=2, x_i=1.25, x_o=3.5, 21 radial nodes, original metric difference step .006) on the d24_k5 background. Keep its gauge-corrected approximate flat radiation cap; no true rotating curved infinity condition. Three responses: BU0 L4, BU8 L4, BU8 L6. Save full response matrices with new background identity, packet hash and parameters. The driver injects only the background and exterior-map providers into the existing center/collar experiment, in a separate process; restore them afterward. It never reuses the old interpolation's map. Independent readback deliberately tests rejection of the old identity even though the packet hash matches. The same source fields, projected hard rows, weights, charts and train/test quadratures as the prior center experiment are retained; the manufactured source is recomputed on the new background. The BU8 sphere is x=.4. BU0 remains in the prior nearly spherical oblate-coordinate chart. These are forced experiments, not eigenmodes.

BU8 fine L6/n11/p6: the exact analytic core reference's off-grid original Einstein error falls .371634 -> 1.39546e-6; the regular-core Dirichlet-only source residual .388537 -> 1.46229e-6 (same target field, new consistent background). Full coupled test residual .910635 -> .797677, with core metric error .229191 and collar metric error .285227. At L4 the corresponding full test residual is .793768; hence joint refinement still fails convergence, although field errors decrease. On BU0, both field errors remain <4e-8. The same-identity exterior radial/trace identities hold for the saved coupled fields. The new BU8 L6 exterior selected-seed off-grid original E residual is 8.31574e-5, with full bulk gauge 1.03052e-5, while the nonzero flat outgoing derivative defect .136846 remains. Condensed vs monolithic differences are <1e-8. The direct saved-field check uses separately reconstructed radial polynomials (inherited from G23_center) and actual point operators; it is not independent physics. No new homogeneous pole or global constraint closure is admitted.

This result distinguishes the interpolation artifact in the analytic core reference from the residual of the actual coupled solver. Removing the equator cusp is not sufficient to solve the latter. The manufactured target is not a solution of an arbitrary homogeneous fluid problem; the finite artificial source and sampling weights are explicitly retained.

## Next bounded work

Use the regular background candidate as a separate experimental identity. Audit the physical axis residual against source equilibrium derivatives and enforce the elliptic equilibrium constraints rather than accepting smoothness alone. For G23, attack the remaining collar/gap truncation: physical-radius (rather than angle-dependent radial polynomial) trial spaces, oversampled angular test spaces and actual surface matching with source-consistent derivatives. Compare on the same fixed spherical-core MMS with independent grids, then decide if homogeneous pole search is justified. Do not silently replace G22 or accept a pole; G21 still separately blocks formal G23.

## Replay

From repository root with locked G22 packets and fresh output directory:

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_parity
python3 "$d/equilibrium_audit.py" "$G22_PACKET_ROOT" id_BU0_401 "$OUT/BU0_audit.json"
python3 "$d/equilibrium_audit.py" "$G22_PACKET_ROOT" id_BU8_401 "$OUT/BU8_audit.json"
python3 "$d/cartesian_jets.py" "$G22_PACKET_ROOT" "$OUT/cartesian_jets.json"
python3 "$d/rebuild.py" "$G22_PACKET_ROOT" id_BU0_401 "$OUT/BU0_L4_n11_p6.json" --L 4 --n 11 --p 6
python3 "$d/rebuild.py" "$G22_PACKET_ROOT" id_BU8_401 "$OUT/BU8_L4_n7_p4_sphere.json" --L 4 --n 7 --p 4 --cut .4
python3 "$d/rebuild.py" "$G22_PACKET_ROOT" id_BU8_401 "$OUT/BU8_L6_n11_p6_sphere.json" --L 6 --n 11 --p 6 --cut .4
python3 "$d/replay_check.py" "$G22_PACKET_ROOT" "$OUT" "$OUT/readback.json"
python3 scripts/validate_full_gr_epoch.py --live
~~~

Native subagent unavailable, NOT_RUN; local runs parallelized over independent models/resolutions. Production source unchanged. Prior and new artifacts coexist, old data remain authoritative for old accepted evidence.
