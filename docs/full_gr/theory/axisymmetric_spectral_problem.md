# G23 rotating stellar perturbations

The first unexecuted node in the fixed graph is G23. The baseline is
`f9d335f5e47d81bdfef32434e7ee68c03f043b14`. G04, G10, G11, G15 and G22 passed their
scoped criteria. G21 is partial. The calculations here develop the parts of
G23 supported by these inputs. The formal G23 decision is
`BLOCKED_DEPENDENCY`. The accepted rapid-star full-GR spectrum is empty.
A machine-readable [research record](../../../artifacts/full_gr/G23_development/record.json)
lists the four original criteria and the remaining assembly and validation work.

## 이번 계산의 판정

| 물리 문제 | 대조와 결과 | 적용 범위 |
|---|---|---|
| 구대칭 시공간 진동 | KR3 축성 극점 두 개의 무차원 복소 주파수 차이 8.85×10⁻¹², 1.57×10⁻¹⁰. 559자유도에서 Lorenz 발산 상대잔차는 각각 8.25×10⁻⁹, 4.15×10⁻⁷ | 구대칭 축성 부문. 두 번째 극점에는 독립 시간진화 식별이 남음 |
| 구대칭 유체 진동 | BU0의 극성 f, p₁은 1578.256, 3707.178 Hz. 문헌 고유값과 차이는 0.256, 0.378 Hz | 구대칭 full GR |
| 빠른 회전별 내부 | BU8의 축대칭 준방사·사중극 후보는 2409.73, 1600.65 Hz. BU4에서 읽은 비축대칭 파형 피크는 459.27, 2151.45 Hz | 첫 두 값은 새 고정 계량 계산. 뒤 두 값은 공개 xCFC 파형의 재측정 |
| 빠른 회전별 외부 | BU8의 유한 외부영역에서 같은 질량·각운동량의 Kerr로 치환하면 스칼라 응답의 다중극 혼합비가 5.50×10⁻⁴에서 1.80×10⁻⁴로 변함 | 복소 주파수의 무한원 텐서 경계조건은 미확정 |
| G21 선행조건 | 비압축성 모형은 독립 계산으로 재현. 고정된 n=1 모형의 두 가지 주파수는 compactness 하나로 동시에 맞출 수 없음 | 유한 compactness에서 회전 3차 계수의 계열 간 차이까지 검산. 절대 계수는 미해결 |

## Coupled equations and their limits

Use signature \((-+++)\), uniform rotation, a cold isentropic perfect fluid
and \(e^{im\phi-i\omega t}\). The [bulk and free-boundary derivation](../../../artifacts/full_gr/G23_development/action/DERIVATION.md)
gives the linear Einstein and fluid equations in terms of ten metric and
three displacement components, their Lorenz restrictions, the second variation
of the material term, and junction conditions at the moving surface. Exact
curved-background variation tests include a pure-gauge perturbation and a moving
timelike worldtube. The finite-dimensional discretization of the full coupled
rapid-star system remains open.

The [spherical axial calculation](../../../artifacts/full_gr/G23_development/spherical/README.md)
assembles a global complex spectral pencil from the axial master equation and
reconstructs a Lorenz-gauge metric. Two KR3 poles survive changes of basis,
exterior complex-scaling angle, start radius and outer radius. Archived
G13 axial profiles give an independent interior test. In the polar sector,
the [spherical and rotating IVP comparisons](../../../artifacts/full_gr/G23_development/ivp/README.md)
test the BU0 oscillation frequencies and identify signed BU4/BU8 targets in
the project's convention. The rotating BU4 waveform is a published xCFC
evolution. The full-GR time evolution used for frequency comparison is a
separate published calculation.

On the [actual BU8 exterior](../../../artifacts/full_gr/G23_development/exterior/README.md)
the finite real radial shell yields driven scalar responses in sectors
\(m=0,1,\pm2\). Finite differences of the metric give the electric/magnetic
tidal tensor and its vacuum residual. The scalar principal part is common
to the metric wave equations. A finite outer Robin condition leaves a measured
boundary dependence. A tensor outgoing map with controlled continuation of
the rotating multipoles remains necessary for rapid-star complex roots.

## A two-dimensional fluid block on the rotating background

The following reduction is exact within the axisymmetric, equatorially even
Cowling problem for this barotrope and uniform rotation. It derives the
diagonal fluid operator for further tests of the coupled solver. Here \(G=c=1\)
in G22 packet units. \(x^a=(R,z)\) are meridional cylindrical quasi-isotropic
coordinates, \(t\) is time at infinity, and \(n\) is rest-mass density with
baryon rest mass set to one. Write
\(h=(\epsilon+p)/n\), \(c_s^2=dp/d\epsilon\),
\(q_\mu=h u_\mu\), \(\ell=q_\phi\), \(D=\sqrt{-g}\,n u^t\).
The underlying equations are
\[
\partial_t D+\partial_i(Dv^i)=0,\quad
\partial_t q_i-\partial_i q_t+v^j(\partial_j q_i-\partial_i q_j)=0,
\qquad v^i=u^i/u^t .
\]
Uniform rotation gives \(h/u^t=\mathrm{const}\). Write \(\delta v^a=\partial_t\xi^a\).
For a nonzero-frequency \(m=0\) perturbation the azimuthal Euler equation
implies \(\delta q_\phi=-\xi^a\partial_a\ell\). With
\(Q=\delta h/u^t,\ T=u^t u_\phi,\ B=h u^t(g_{\phi\phi}+u_\phi^2)\),
metric normalization gives
\[
\delta(q_t+\Omega q_\phi)=-Q,\qquad
\delta v^\phi=-\frac{\xi^a\partial_a\ell+T Q}{B}.
\]
Baryon conservation gives
\[
C Q=S\xi,\qquad
C=\frac{u^t}{h}\left(c_s^{-2}-\frac{T\ell}{B}\right),\qquad
S\xi=-D^{-1}\partial_a(D\xi^a)+\frac{T}{B}\xi^a\partial_a\ell .
\]
The meridional equation is
\(\omega^2 h u^t g_{ab}\xi^b=\partial_a Q-\delta v^\phi\partial_a\ell\).
An integration by parts with test displacement \(\eta^a\) gives
\[
\omega^2\int D h u^t g_{ab}\eta^a\xi^b\,dR\,dz
=\int D\left[\frac{S\eta\, S\xi}{C}
 +\frac{(\eta^a\partial_a\ell)(\xi^b\partial_b\ell)}{B}\right]dR\,dz .
\]
The surface is the first \(h=1\) root of the imported metric's first integral.
For these physical-vacuum \(n=1\) polytropes \(D\) vanishes there and regular
solutions have finite \(Q\). The surface term vanishes while the coordinate
surface displacement can be nonzero. At zero spin the angular-momentum
gradient vanishes. At zero frequency azimuthal angular-momentum integration
admits an additional stationary integration function; the reduction above
classifies pressure-led oscillations at positive frequency.

The solver uses trial displacements \(R P(R^2,z^2)\) and \(z P(R^2,z^2)\)
through total polynomial degree 12. It orthonormalizes the kinetic form by
QR before forming pressure and rotation Gram matrices. Radial and angular
Gauss integration follows the true oblate surface at each quadrature angle.
The two candidates maximize their kinetic overlap with \((R,z)\) and
\((R,-2z)\) before any literature frequency is compared. This character
criterion is least selective in BU8, where the two selected squared overlaps
are 0.427 and 0.408. The returned squared frequencies convert to hertz by
\(c/(2\pi L_{\rm unit})\) times their square root.

| G22 model | Quasi-radial \(F\), Hz | Quadrupolar \(f\), Hz | Published Cowling \(F,\ ^2f\), Hz |
|---|---:|---:|---:|
| BU0 | 2686.14 | 1882.95 | 2679, 1890 |
| BU4 | 2529.76 | 1873.94 | 2539, 1875 |
| BU8 | 2409.73 | 1600.65 | 2426, 1613 |

The comparison uses the independently time-evolved frequencies in
[Gaertig and Kokkotas, Tables II and III](https://arxiv.org/pdf/0809.0629).
For BU8 the degree-10 to degree-12 shifts are 0.0022 and 0.028 Hz.
Testing the degree-10 vectors against *all* degree-12 equations yields relative
residuals 0.00345 and 0.0546, respectively. The corresponding BU4 residuals are
below \(6.8\times10^{-5}\). The small BU8 frequency changes therefore give a
poor error estimate for the eigenfunctions. The G22 sample mesh, trial basis,
quadrature and finite differences are varied in the [raw results](../../../artifacts/full_gr/G23_development/fluid/results.json).
These are real frequencies of an explicitly fixed-metric model. Neither a
spacetime damping time nor a rapidly rotating full-GR frequency follows
from the positive symmetric form.

To replay from the repository root with G22 manifest/packet pairs in
`G22_PACKET_ROOT`:

```sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 artifacts/full_gr/G23_development/fluid/compute.py "$G22_PACKET_ROOT" /tmp/g23-fluid.json
python3 -m pytest -q python_frontend/tests/full_gr/test_axisymmetric_spectrum.py
```

## Slow-rotation matching

The [uniform-density and EOS controls](../../../artifacts/full_gr/G23_development/g21_bridge/)
and [finite-compactness sequence conversion](../../../artifacts/full_gr/G23_development/spin/README.md)
test the outstanding G21 dependency. The controlling reference model is the
locked rest-density polytrope. A cubic coefficient difference between two equilibrium
sequences constrains how a future relativistic result is compared; the absolute
coefficient requires the dynamical perturbations at this order.

## Rapid equilibrium tangent and conserved charges

Differentiating rotating BU4 equilibria at fixed central rest density and
fixed quasi-isotropic spatial coordinates produces a stationary, axisymmetric
metric and fluid perturbation. The independent constraint, convergence and
surface-integral checks are in [the tangent experiment](../../../artifacts/full_gr/G23_development/tangent/README.md).
Both the mass and angular momentum vary along this family. This solution
provides a control for excluding equilibrium changes when searching for modes
at fixed charges.

At the BU4 axis ratio of 0.8 the measured mass and angular-momentum derivatives
per unit axis ratio are −0.823207 and −4.088570 in packet units. Komar surface
integrals reproduce the two derivatives within relative differences of
0.000090 and 0.000042. The three interior Hamiltonian constraint defects are
0.12–1.08% for the stated spatial stencil. At the exterior test point the
relative defect ranges from 0.82% to 46% as the stencil is varied. The native
coordinate tangent also has a nonzero Lorenz divergence. These tests locate
both the charge and gauge restrictions on its use as a stationary control.

For a same-input check of earlier dynamical results, the original G13
f-like profile and G15 time-domain signals are compared against independent
differential equations and radius-dependent outgoing transfer functions in
[the predecessor field comparison](../../../artifacts/full_gr/G23_development/ivp/predecessor_fields.json).
