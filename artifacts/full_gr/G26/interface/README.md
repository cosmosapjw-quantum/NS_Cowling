# Thermal normal–superfluid interfaces (AC-G26-03)

A redshifted-temperature profile and a critical-temperature profile define the open neutron-superfluid set where T∞ < Tc∞. Both temperatures must use the same redshift convention. The new map takes dimensionless circumferential radius x=r/R and piecewise-linear temperature data in K, finds crossings within intervals, and preserves separate connected components, equality plateaux and a central superfluid region. It binds the two profiles to the supplied equilibrium identity. Equality removes the relative-current pair. No lower floor is applied to entrainment or to shell thickness.

**Thermal contact.** With no surface layer or equilibrium density discontinuity at this second-order boundary, continuity of (H1,K,Wb,X) matches the metric, baryon displacement and Lagrangian pressure. At a simple thermal zero of mobility h, finite relative displacement satisfies Gualtieri et al. Eq. (66). In x units, with ν=2Φ, λ=2Λ, w=ωR/c and D the scaled chemical imbalance, the condition is

    D_x + ℓ D/x = exp(2Λ-Φ) w² (D + a X) / (h_x B).

Here aX is the appropriately normalized pressure contribution in the chemical variables. The radial normal relative flux is proportional to h(D_x+ℓD/x), and tends to zero for this regular solution. The thermal condition keeps a generally finite one-sided derivative at h=0. A zero derivative of x^ℓD is the separate finite-mobility, impermeable crust case. The unit tests include independent pressure forcing, both signs of h_x, and perturbations to each matched trace. At a tangential zero h_x=0, the simple-zero equation is singular and a separate endpoint expansion is needed. [Gualtieri et al. (2014), Eqs. (64)–(68) and Sec. III F](https://arxiv.org/pdf/1404.7512)

**Dynamical experiment.** The G03 analytic equilibrium, hc=0.15, has R=21.53739323 km and Mgeom=2.37335695 km. This calculation specifies an additional phenomenological *decoupled* counterflow closure B=−1 in scaled variables and h=0.11 exp(Φ)(Tc∞−T∞)/Tc,max∞ in the active region. Its local squared acoustic speed is −h B exp(−Φ) in units of c². The center-peaked and off-center peaked critical temperatures are piecewise-linear samples of the explicit clipped parabolas in the script. This is an identified analytic test material, distinct from the APR model A benchmark.

For ψ=x^ℓD, the decoupled Eq. (104) gives −(pψ′)′+qψ=w²mψ with p=x²h exp(−Λ), q=ℓ(ℓ+1)h exp(Λ) and m=x²exp(Λ−Φ)/(−B). Each active region gets its own positive-mass, symmetric radial finite-element problem. The finite-energy natural condition is pψ′=0 at a thermal edge. The ℓ=2 central solution has ψ(0)=0. The selected P1 functions approximate this regular solution; they do not impose its quadratic expansion element by element. The surface and normal regions carry no counterflow unknowns. The normal stellar metric/current problem remains global. [Gusakov et al. (2013), Eq. (104)](https://academic.oup.com/mnras/article/428/2/1518/1006953)

| Region | T∞/Tc,max∞ | Active radial interval | Lowest real frequency (Hz) | Radial weight at max abs(ψ)=1 |
|---|---:|---|---:|---:|
| Core | 0.50 | (0, 0.52325), including central regularity | 1526.281 | 0.026586 |
| Core | 0.98 | (0, 0.10464), including central regularity | 1509.048 | 0.000215 |
| Core | 1.00 | empty | — | 0 |
| Shell | 0.50 | (0.29545, 0.80455) | 1398.006 | 0.133074 |
| Shell | 0.98 | (0.49912, 0.60088) | 305.424 | 0.041017 |
| Shell | 1.00 | empty | — | 0 |

The two lowest eigenfrequencies on each nonempty region change by less than 0.2% between 32 and 80 elements. The near-edge flux samples decrease toward zero, including at the inner shell boundary. The coarsest derivative estimator at the broad inner shell has 24.6% relative error in the strong endpoint equation, decreasing to 10.65% on the finer mesh. This limits pointwise derivative accuracy. The tabulated weight is the ψ Sturm–Liouville mass norm, not a calibrated physical kinetic energy. Its decay follows analytically at bounded amplitude because the integral of x²exp(Λ−Φ)/(−B) on a shrinking core is O(xf³), or O(xf−xi) on a shell away from the center for bounded coefficients. Thus the relative pair loses its supporting domain even when a discrete eigenfrequency stays finite. At an empty region the code builds no additional mass or stiffness rows.

A nonzero co-moving ℓ=2 metric/fluid solution was separately sewn across both T∞/Tc,max∞=0.5 shell edges using center regularity, independent segment amplitudes, and X(R)=0. For (H1,K,H0,Jb^r up to common time/harmonic factors, ΔP), the maximum relative trace difference was 3.48×10⁻¹³. Its outer Zerilli line was checked at the stored G12 pole frequency on this different grid. The outgoing line distance was 8.15×10⁻³ against a 10⁻⁴ target. The evidence therefore supports the *interior field and interface conditions at fixed frequency*; an ordinary QNM on this new discretization was not recovered. Dynamic counterflow results above are for the decoupled thermal model. The explicit aX term in the contact matrix was tested algebraically with nonzero a and X. The separate coupled calculation in this node tests a hard interface.

Reproduce from repository root:

```bash
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=python_frontend
python3 -m pytest -q python_frontend/tests/full_gr/test_superfluid_regions.py
python3 artifacts/full_gr/G26/interface/thermal_bvp.py
```

The successful run used one equilibrium and 736 TOV RHS calls, 1392 scalar material/quadrature evaluations, 2498 LD operator-column calls and 97 exterior collocation points. Diagnostic runs included an early scalar-type rejection after background assembly and an initial run stopped at the failed outgoing comparison, subsequently retained as a failed physical screen. These counts are for the successful run.
