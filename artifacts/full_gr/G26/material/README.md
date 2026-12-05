# Local constitutive calculation

Use signature (-,+,+,+), x⁰=ct and currents Jᵃ=n uᵃ/c. Define n²=-Jₙ·Jₙ,
p²=-Jₚ·Jₚ and z=-Jₙ·Jₚ. The proper densities have units fm⁻³. For this
explicit synthetic law define

    ε₀ = mᵀd + ½ dᵀK d,       d=(n,p)ᵀ
    Λ = -ε₀ - A(z-np),       μ = m + Kd.

Here m contains the two rest energies mᵢc² in MeV; K and A are in MeV fm³.
Constant A and the supplied cold susceptibilities describe a two-current
phase locally below the specified critical temperature. No finite-temperature
entrainment law or entropy current is inferred. The constitutive convention
for momenta and stress follows [Wong, Lin & Leung, section II,
eqs. (4)–(9)](https://arxiv.org/abs/0812.3708); the quadratic EOS itself is
declared for this experiment.

Differentiating Λ with respect to Jₙᵃ gives μⁿₐ=Bₙ Jₙₐ + A Jₚₐ with
Bₙ=(μₙ-Ap)/n; interchange labels for the charged current. The generalized
pressure is Ψ=Λ-ΣJᵃμₐ and Tᵃᵇ=Ψgᵃᵇ+ΣJᵃμᵇ. In a comoving state,
P=½dᵀKd and ε+P=dᵀμ. At fixed coordinate densities Jᵢ⁰=dᵢ a velocity
perturbation wᵢ=vᵢ/c reduces each proper density by dᵢwᵢ²/2 and gives
z-np=np|wₙ-wₚ|²/2 to second order. Hence the quadratic action has inertia

    H = diag(dᵢ μᵢ) - A n p [[1,-1],[-1,1]] .

For a local longitudinal displacement ξᵢ with proper wave number k,
separate current conservation yields δdᵢ=-ik dᵢ ξᵢ. The chemical Hessian
then gives S=diag(d) K diag(d) and the Euler equations reduce to
Sξ=(ω/ck)² Hξ. Both matrices must be positive definite and each squared
phase speed must lie in (0,1]. These are local comoving conditions.
The constitutive law gives no two-stream guarantee in a moving background.
The locked one-fluid subspace ξₙ=ξₚ has one speed 1ᵀS1/(dᵀμ). In the free,
separable material limit (A=Kₙₚ=0), two independent characteristic speeds
remain, dᵢKᵢᵢ/μᵢ. A self-gravitating two-fluid star can still couple
gravitationally in that limit. Vanishing A alone need not diagonalize S.

## Numerical evidence

Run from repo root with package path python_frontend and one BLAS thread:

    python3 -m pytest -q python_frontend/tests/full_gr/test_superfluid_modes.py
    python3 artifacts/full_gr/G26/material/audit.py /path/to/writable/native-build

The generalized symmetric LAPACK eigenproblem is compared against an
independent native scalar 2×2 Cholesky and characteristic-polynomial solver.
A finite difference of Λ at fixed J⁰ reproduces H to relative 2.48e-10.
Tests also differentiate Λ in each current component, check boosted stress,
the first law and susceptibility, and reject missing inputs, bad
kinetic/chemical definiteness and superluminal sound speed.

For f=(0.8,0.2), b=(0.2,-0.8), K=1000·11ᵀ+600·bbᵀ, mₙ=mₚ=939 and A=80,
Kf=1000·1 along d=n_B f. Thus the two chemical potentials agree, a
redshifted chemical potential constant follows on the existing TOV
solution, and the comoving longitudinal eigenvector is exactly 1. The
background obeys ε=939 n_B+500 n_B² and P=500 n_B², the same material
curve as the independent analytic G03 background at quartic_mev=0.
Its TOV solve at h_c=.15 used 736 RHS evaluations. Across 97 enthalpy
points between .001 and .999 of h_c, the largest relative pressure/energy
discrepancy was 4.45e-16 and both locked/eigen speed discrepancies were
below 6.67e-16.

The second, homogeneous experiment varied Kₙₚ from -80 to +80 at fixed
positive A=10, proper densities (.08,.08) and Kₙₙ=610, Kₚₚ=590. The
grid ladders had 21,41,81,161 points (304 evaluations in total, with
overlap across grids). Co-motion energy fraction is the squared projection
of an H-normalized eigenvector onto 1/√(1ᵀH1); the orthogonal projection
defines the counter-motion fraction. Following the slow local branch
by neighboring H-averaged overlap, the co-motion fraction changed from
0.9964981 to 0.00349505. The minimized gap in speed was 0.00349805 c
at Kₙₚ≈0.4899244 MeV fm³. The smallest finer-grid neighboring overlap
was 0.998622 and the two compiler builds agreed with the Python squared
speeds to 2.78e-17 on that grid. These are local wave characteristics,
with a different control and observable from a global thermal QNM sequence.
