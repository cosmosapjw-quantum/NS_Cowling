# G26 radial current mixing on a finite relativistic star

## Physical model

The background is the existing G03/G05 static KR star with energy-density polytrope p=K epsilon², K=100 km² and central mass-equivalent density 3e15 g/cm³. It supplies n(r), H=epsilon+p, chi=dp/d epsilon, the lapse exp(Phi) and radial metric exp(Lambda). Geometrized lengths follow the existing solver. The numerical eigenvalue is lambda=(omega R/c)². Frequencies in Hz use f=c sqrt(lambda)/(2πR) at infinity.

This example introduces two conserved currents with an explicitly selected equilibrium charged fraction Y(n)=0.10+0.055 n/n_c. Normalized co-motion is the baryon displacement xi=(1-Y)xi_n+Y xi_p. Relative motion is delta xi=xi_p-xi_n. The local kinetic form divided by H is xi_dot²+a Y(1-Y)(delta xi_dot)², with common proper velocity factors understood and a=1.3. In the original constituent basis the kinetic matrix has diagonal nonentrained terms 1-Y, Y plus (a-1)Y(1-Y) times the relative quadratic form. This gives a nonzero constituent off-diagonal entrainment. The row sums give the background number fractions. The two positive kinetic directions are explicit in the co/relative basis.

An off-equilibrium quadratic energy penalty about the same barotrope is H chi beta [n_p-n Y(n)]²/(2 n²) to second order. The background pressure and beta-equilibrium chemical potentials are unaffected on n_p=nY. The multiplier beta is a dimensionless chemical susceptibility parameter. It has no assigned relation to Model A temperature or nuclear data. Both the cold equilibrium compression and this penalty are positive for chi,beta>0. The construction uses a quadratic relative-flow kinetic term around a common static four-velocity. It specifies the local linear response used here; its continuation to finite relative flow is unspecified.

## Reduced stellar action and endpoints

With x=r/R, use two rescaled displacements zeta proportional to r² exp(-Phi) xi and eta proportional to r² exp(Lambda) nY(1-Y) delta xi / n_c, with the same constant removed from both. Set g=n Y'(n), C=n_c exp(-Lambda-Phi)/n. Baryon conservation yields the G05 compression of zeta. Taking the difference between the charged-current continuity law and the derivative of the equilibrium charge density yields the additional chemical compression proportional to C eta' - g zeta'. Terms from advection of the equilibrium composition cancel in this Lagrangian difference. Primes below denote d/dx.

Take P,Q,W directly from the G05 radial variational operator at each stellar point. The generalized quadratic eigenproblem has

    K[u] = integral [P zeta'^2 - Q zeta² + beta P (C eta' - g zeta')²] dx
    M[u] = integral W [zeta² + a C² eta²/{Y(1-Y)}] dx.

The spherical metric restoring contribution and redshift weights of the ordinary G05 sector are retained. The gravity term is carried by total baryon displacement because the first-order energy change along a pure equilibrium-relative displacement vanishes in the adopted chemical expansion. Relative inertia adds a second global dynamical field. This l=0 conservative radial reduction contains no tensor radiation or l>=2 polar metric wave channel. At nonconstant equilibrium Y, setting relative displacement to zero produces the chemically frozen compressibility; constraining chemical equilibrium is a different closure.

Both fields behave as x³ times regular amplitudes at the center. The smooth n=1 star has n proportional to 1-x at its free surface. A finite relative displacement gives eta=x³(1-x)v. The ordinary displacement has the free natural zero-pressure endpoint, and the relative baryons carry no surface flux. The weak form integrates both equations over the full star with continuous P1 trial functions for u=zeta/x³ and v. Eight-point Gauss quadrature is used per cell. The mass matrix is symmetric positive definite. No plane-wave ansatz or two-amplitude fitted mixing model is used to produce the stellar frequencies.

## Local characteristics and globally tracked modes

In the local kinetic-orthonormal co/relative basis the squared speeds divided by c² are the eigenvalues of

    chi [ diag(1,0) + beta vvᵀ ],   v=(g, -sqrt(Y(1-Y)/a)).

The determinant is positive for 0<Y<1, chi>0, beta>0, a>0 in the interior. For this profile Y<1/2 increases with density, chi is maximal at the center and g>=0 increases inward. After a fixed relative-coordinate sign flip every matrix entry is nonnegative and largest at the center. Perron monotonicity therefore bounds the maximum speed throughout the continuous star, including the zero-sound-speed surface limit. The largest squared speed ratio on the six-point path is 0.454483. This is a model-specific linear hyperbolicity and causality check.

We follow two low positive eigenlines using full M-weighted fields and the existing G13 profile-overlap assignment. The minimum accepted overlap across all neighboring comparisons is 0.96777. As beta runs from 1.5 to 4, the lower mode's co-kinetic fraction increases from 0.01658 to 0.93348, and the upper mode's falls from 0.97453 to 0.06422. Cycle-averaged energy accounting retains the cross chemical energy as a separate signed term; the components sum to one. Profiles and the ancestry map are in profiles.npz and result.json. The intermediate sampling matters; the output also reports assignment upon skipping beta=2.65.

The smallest sampled frequency gap is 209.975 Hz. Positivity of dK/d beta and a beta-independent positive M imply monotone ordered frequencies by the min–max principle. On each adjacent interval, f_2(beta)-f_1(beta)>=f_2(left)-f_1(right). The smallest of those endpoint lower estimates is 158.392 Hz for the 96-cell discrete pencil. Third-mode separation is checked by the same argument. This bounds the *discrete* branch gap conditional on the computed endpoints. The sampled gap is not a numerical estimate of the exact continuum minimizer. At four common parameter values the largest 48-to-96-cell absolute shift for either tracked frequency is 0.01488 Hz and the largest co-kinetic-fraction shift is 2.1e-5.

Setting the equilibrium-composition slope to zero removes the chemical cross coupling even with nonzero entrainment. The frequency of the decoupled relative branch scales as sqrt(beta). Its intersection with the ordinary fundamental, computed from the two independent blocks, gives beta=2.89706110. At this point the full pencil returns 2137.3106796684 and 2137.3106796698 Hz. For exactly equal eigenvalues no individual ancestry is assigned. This complementary control checks an allowed crossing in a different, explicitly defined member of the constitutive family.

## Replay

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=python_frontend python3 artifacts/full_gr/G26/tracking/run.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONPATH=python_frontend python3 -m pytest -q python_frontend/tests/full_gr/test_superfluid_tracking.py

The measured strip uses three assembled pencils, 1920 quadrature state queries and 2372 TOV RHS evaluations. There are eleven solved global beta configurations plus two single-block eigenvalue queries for the decoupled intersection. Earlier feasibility checks used 19 small dense eigenvalue queries on two 32-cell background projections; they are not additional temperature observations or source-model data.
