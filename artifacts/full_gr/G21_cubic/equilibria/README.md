# Fixed-central-enthalpy finite-spin equilibria and dragging contribution

The reference sequence has \(p=K\rho_0^2,\epsilon=\rho_0+p\).
The G21 values \(K=160.7001460058232\,\mathrm{km}^2\) and
\(C=GM_0/(c^2 R_0)=0.150,0.165\) are the spherical values. Each RNSID run
uses \(K=100\) in packet units, with unit length \(\sqrt{K_{\rm G21}/100}\)
in km. The central density passed to this solver is
\(\rho_{0c}=(e^{H_c}-1)/200\). Rotation leaves \(H_c\) fixed;
the baryon mass can change. The spin variable is
\(\eta=\Omega^2R_0^3/(GM_0)\).

## Fields and recovery of the three locked spins

The original G22 RNSID observer generates the metric potentials, enthalpy,
energy, pressure and fluid velocity in the quasi-isotropic chart
on \(101\times51\), \(201\times101\), \(401\times201\) meshes.
Ten requested axis ratios for each compactness span \(\eta=0\) to about
0.118. Of these 60 solves, 52 returned positive rotation, 6 were explicitly
spherical, and two returned zero rotation for a requested ratio of 0.9996 on
the coarsest mesh. The latter are excluded from slope fits. The raw stdout,
normalized packet, manifest and original executable are SHA-256 identified.
The packet's coordinate radius and angular velocity are both in packet units.
The RNSID observer field with zero equatorial angular velocity for uniform
rotation in its legacy global output is superseded by its directly measured
constant local angular-velocity field. Each manifest stores the latter in
the uniform-rotation global fields, and each packet retains every local value.

Six additional \(401\times201\) models solve for the axis ratio yielding
\(\eta=0.008,0.002,0.0005\), using two secant iterations per target. The solver
is evaluated again at the selected ratio. The largest relative miss across
the six final models is \(4.87\times10^{-9}\). All three finite-spin field
inputs at both compactnesses are available for subsequent mode solves. The
six matched ratios, actual spins and hashes are in [targets.json](targets.json).
The original grid is in [index.json](index.json).

## Equilibrium contribution at cubic order

Write \(d=-g_{t\phi}/g_{\phi\phi}\), the angular velocity of locally
nonrotating observers with respect to the asymptotically inertial time and
azimuth. For positive spin equivariance under joint reversal of \(\Omega\)
and \(\phi\) permits expansions of \(d/\Omega\) and \(J/\Omega\) in \(\eta\).
We fit a free intercept and a polynomial in measured \(\eta\) on each
separate mesh. This prevents the small finite-grid error of a spherical
reference from entering the slope divided by the smallest spin. In the
following table \(G=c=1\) and \(j=J/(\Omega R_0^3)\). Values are from
the quadratic fit at \(\eta\leq0.035\).

| \(C\) | Hartle \(d_c/\Omega\) | RNSID intercept | \(\partial_\eta(d_c/\Omega)\) | Hartle \(j(0)\) | RNSID intercept | \(\partial_\eta j\) |
|---:|---:|---:|---:|---:|---:|---:|
| .150 | .4193317 | .4193801 | .1074460 | .0465779 | .0465856 | .0392364 |
| .165 | .4650173 | .4650778 | .1082724 | .0522087 | .0522199 | .0413241 |

The center intercept agrees with G20's independent Hartle calculation
to \(6.1\times10^{-5}\) in absolute fractional angular velocity. Besides
the RNSID global \(J\), the code integrates the volume current
\(\sqrt{-g}(\epsilon+p)u^t u_\phi\) over the stellar interior. It also
integrates the normal derivative of the dragging field in the vacuum
at quasi-isotropic radii \(3,5,8\) equatorial coordinate radii. For metric
potentials \(N=e^\nu,B=e^\beta\), the exterior Komar integral is
\[
 J=-\frac{r^4}{4}\int_0^1\frac{B^3}{N}(1-\mu^2)\partial_r d\,d\mu.
\]
Across all positive-spin \(401\times201\) models, the largest discrepancies
relative to the reported RNSID \(J\) are \(9.08\times10^{-5}\) for volume
integration and \(1.25\times10^{-4}\) for the three exterior spheres.
The estimator widths, two coarser grids and five spin fits are retained
in [drag.json](drag.json). These are stationary-model coefficients.
The volume and Komar forms follow the stationary Killing-current identity.
[Gourgoulhon, Sect. 4.3](https://arxiv.org/abs/1003.5015)

## Response of the dynamical hybrid equations

We isolate one term in the frequency response of the canonical G21
vorticity pencil. Label each rotating fluid shell by the log-enthalpy
\(H_{\rm TOV}(x)\) at \(x=r_{\rm areal}/R_0\) in the spherical model.
At each \(\mu=\cos\theta\) find the isotropic radius of that enthalpy and
evaluate \(w=1-d/\Omega\) there. Select the dipolar vector-harmonic coefficient
\[
 w_1(x,\eta)=\frac32\int_0^1(1-\mu^2)\,w\big(H_{\rm TOV}(x),\mu;\eta\big)d\mu,
 \qquad g(x)=\partial_\eta w_1(x,0).
\]
The angular basis is \(P_\ell'(\mu)\), normalized by
\(\int_0^1(1-\mu^2)(P_\ell')^2d\mu=\ell(\ell+1)/(2\ell+1)\) for odd
\(\ell\). An independent spin-polynomial regression is carried out at each
of 43 material shells. A Chebyshev polynomial in \(x^2\) represents \(g\)
and imposes the correct central derivative parity. The perturbation is applied
as \(w=w_{\rm Hartle}+\eta g\), \(w'=w'_{\rm Hartle}+\eta g'\), where prime
is the derivative with respect to the spherical material label \(x\). All
other coefficients of the spherical GR operator retain their baseline values,
including the perturbed axial spacetime and fluid mass-flux constraints.
This partial derivative specifies a radial gauge and an operator partition.
Changing the shell labels reallocates terms between dragging, metric and
material contributions. [Lockitch, Friedman & Andersson, Eqs. 19–22](https://arxiv.org/pdf/gr-qc/0210102)

For \(F=(D_0+\kappa D_1)z\), solve for the derivative using
\((D_0+\kappa D_1)\delta z + D_1 z\,\delta\kappa
= -(\partial_\eta D_0+\kappa\partial_\eta D_1)z\) in least squares with fixed
normalization. Independent symmetric finite displacements in the same pencil
give the following contribution \(b_{\rm drag,1}\) to
\(\kappa=\kappa_0+b\eta+O(\eta^2)\). Positive spin in the adopted convention
gives \(\omega_{\rm co}=-\Omega\kappa\). The table shows the finest grid,
\(\ell_{\max}=14\), radial dimension 16, and \(|\delta\eta|=0.0007\).

| \(C\) | Sectoral \(b_{\rm drag,1}\) | Secondary \(b_{\rm drag,1}\) | Sectoral linearized | Secondary linearized |
|---:|---:|---:|---:|---:|
| .150 | −.0469643 | −.0245695 | −.0469662 | −.0245730 |
| .165 | −.0503343 | −.0254133 | −.0503362 | −.0254112 |

Changing the background from 201 to 401 radial points changes these slopes
by 0.00038–0.00054 in absolute value. Shortening the fit interval from
0.035 to 0.017, and changing angular nodes and radial polynomial degree,
changes them by at most 0.000105. Angular cutoff 10 and derivative steps
0.002 and 0.0007 are also recorded. A multiplicative control
\(w\mapsto(1+\eta)w\) scales the complete vorticity restoring rows, for which
the predicted slope of either root is \(\kappa_0\). The solved response
tests that identity independently of the measured dragging profile.
[All runs](mode_drag.json)

This partial shift lacks contributions from the \(\ell=3\) dragging field,
quadrupolar geometry/shape, compressibility, perturbed metric and boundary
changes. The equilibrium \(J\) coefficient does not determine those terms.
The measured \(b_{\rm drag,1}\) alone cannot determine the total cubic
frequency or its sign.

## Reproduce on the workstation

Start in the repository root, with the original G22 source/build archive and a
fresh writable run directory. The archive digest is checked by the generator.
The 60 source packets and six extra matched fields can be regenerated locally;
they are not duplicated in Git.

~~~bash
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G21_cubic/equilibria
python3 "$d/build_fields.py" "$G22_ARCHIVE" "$RUN" --index "$RUN/rebuilt-index.json"
cmp "$RUN/rebuilt-index.json" "$d/index.json"
python3 "$d/match_eta.py" "$G22_ARCHIVE" "$RUN" "$RUN/targets.json"
python3 "$d/drag_response.py" "$RUN/packets" "$RUN/drag.json"
python3 "$d/mode_drag.py" "$RUN/packets" "$RUN/mode_drag.json"
for f in targets drag mode_drag; do cmp "$RUN/$f.json" "$d/$f.json"; done
~~~
