# Oscillations with slow rotation, an elastic shell or relative fluid motion

Use `compose_modes.solve_material_spectrum(problem, sector=..., **controls)` with a prepared physical problem. The input type selects the background and boundary conditions. A wrong type, unknown control, invalid mesh or missing physical scale raises an exception. This interface has no silent fallback to a fluid acoustic problem.

We use the phase exp(i m φ − i ω t), the asymptotic time coordinate, c = 299792.458 km/s and the full stellar areal radius R in km. The signed inertial frequency in Hz is Re(ω)/(2π). Three frequency coordinates occur in the underlying equations.

| Coordinate | Physical meaning | Conversion to rad/s |
|---|---|---|
| κ | −ω in the corotating frame divided by the spin Ω | ω = (m − κ) Ω |
| w | ω R/c | ω = w c/R |
| k | GM ω/c³ | ω = k c/(R C), C = GM/(R c²) |

Each return value is a JSON-compatible dictionary with schema `ns_cowling.material_spectrum.v1`. Check `status`, `scope` and `candidates` together. A failed local diagnostic retains trial information and returns no candidate. Backend initialization and numerical exceptions propagate. Candidate frequency fields refer to the real part only. Complex trial coordinates remain in diagnostics. The family, overtone, imaginary frequency and damping time fields stay null. No search here certifies global completeness or a damping rate.

## Supported calls

| Sector | Input | Controls and limits |
|---|---|---|
| `inertial`, `r_branch` | `RotatingModeProblem` | Required signed `bracket_kappa` inside (−2,2) with the sign of m, `degree` 3–18 and `scan` 5–41. First order in uniform rotation, axial-led, barotropic, near-zone metric, 2 ≤ abs(m) ≤ 4. Both requests use the same local pencil. Multiple sampled minima prevent promotion. |
| `torsional` | `ElasticMaterial` | Required `ell` 1–20, `mesh` 8–256, `count` ≤ min(mesh,64). Free traction, one solid shell, fixed metric. The first ℓ = 1 value is the exact rigid rotation null direction. |
| `elastic_polar` | `ElasticMaterial` | Required `ell` 2–8, `mesh` 20–256, `count` ≤ 64 and optional `compression_projection` (default true). Cowling variational problem with core, solid and ocean. Relative shear energy describes character, with no threshold for assigning a branch. |
| `elastic_axial` | `ElasticAxialProblem` | Required `seed_omega_R_over_c`, optional `real_only` and `max_calls` 8–64. Coupled exterior and interior metric matching, ℓ = 2–8. A real projection solves a projected equation. A complex search is local to the seed with an 8% window and no winding count. |
| `counterflow` | `CounterflowProfile` | Required `ell` 0–20 and `radius_km`, `mesh` 8–512, `count` ≤ min(mesh−1,64). Decoupled relative motion with central, thermal or crust contact conditions. The profile coordinate x = r/R includes the full stellar scale. |
| `superfluid_polar` | `CoupledCore` | Required `seed_GM_omega_over_c3`. Local quadrupolar outgoing search in a smooth KR index-one star with an impermeable superfluid core, 48–1024 steps per region. The locked reference is excluded. |

For rotation, κ near 2/(m+1) for m = 2 in the weak field is a diagnostic for the familiar r branch. Following this branch to a strongly relativistic configuration requires overlap and angular-truncation checks. The harmonic weights, omitted angular equations and surface mismatch are reported. A pattern speed alone cannot predict radiation growth.

For torsional and counterflow calculations, mesh doubling yields an observed shift between equally ranked discrete eigenvalues. The shift is not a rigorous error bound. Static null directions are reported explicitly. In the polar elastic calculation the underlying weak form uses a numerical null band |w²| < 1e−7. The returned positive Ritz values can contain spurious low-frequency states. Inspect the discarded count and compare meshes and displacement profiles before physical interpretation. In coupled superfluid calculations the solver must report success, a matrix residual below 1e−8 and relative flux defect below 1e−7. Small imaginary parts require separate resolution studies.

## Reproducible examples

Run in a source checkout with `PYTHONPATH=python_frontend`. All inputs below are analytic research models.

```python
import math
import numpy as np
from compose_modes import solve_material_spectrum as solve
from compose_modes.background import BackgroundEOS, solve_background
from compose_modes.material import MaterialModel
from compose_modes.elastic import ElasticMaterial, ElasticAxialProblem

eos = BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
                                  completion="declared_analytic_to_zero")
star = solve_background(eos, central_h=.15, max_step_h=.01)
shell = ElasticMaterial(star, .8, .98, 1e-4, "relaxed_pullback", "zero",
                        "free_tangential_slip")
t = solve(shell, sector="torsional", ell=2, mesh=24, count=3)
p = solve(shell, sector="elastic_polar", ell=2, mesh=32)
a = solve(ElasticAxialProblem(shell, 2, radial_points=32, mesh=24, rtol=2e-9),
          sector="elastic_axial", seed_omega_R_over_c=t["candidates"][0]["omega_R_over_c"])
```

```python
from compose_modes.slow_rotation import SlowRotationBackground
from compose_modes.rotating_modes import RestMassPolytrope, RotatingModeProblem

b = solve_background(RestMassPolytrope(100.), central_h=.0003,
                     max_step_h=.0003/50, rtol=2e-12)
spin = 299792.458/b.radius_km * math.sqrt(.0025*b.compactness)
drag = SlowRotationBackground.solve(b, center_fraction=.001, step=.02, rtol=2e-10)
rot = drag.at_spin(spin, expansion_order=1, rotation_tolerance=.01)
r = solve(RotatingModeProblem(rot, 2, "axial_led", 4, 1), sector="r_branch",
          bracket_kappa=(.65,.68), degree=7)
```

```python
from compose_modes.superfluid_radial import CounterflowProfile
from compose_modes.superfluid_coupled import (CoreMaterial, CoupledCore,
    kr3_background, independent_counter_spectrum)

x = np.linspace(0., .8, 129)
profile = CounterflowProfile(x, np.ones_like(x), -.16*np.ones_like(x), x*0, x*0)
motion = solve(profile, sector="counterflow", ell=2, radius_km=12., mesh=60)
kr = kr3_background()
seed = independent_counter_spectrum(kr, CoreMaterial(0., .2), degree=9, points=32)[0]
two = solve(CoupledCore(kr, CoreMaterial(.04, .2), steps=128),
            sector="superfluid_polar", seed_GM_omega_over_c3=seed)
```

The [numerical tests](../../python_frontend/tests/full_gr/test_material_spectrum.py) compare signed inertial and rotating frames, the zero modes, a constant-coefficient Neumann sphere against spherical Bessel derivatives, real and complex elastic locators, a decoupled superfluid reference, nonzero core coupling under radial refinement and rejected trials. These tests do not cover magnetic fields, differential rotation, elastic polar metric feedback, dissipation or a generic tabulated multifluid EOS.
