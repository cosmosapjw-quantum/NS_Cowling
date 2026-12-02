# Global stationary polar currents on the G19 KR3 model

For the frozen ell=2, m=-1 zero-sector request, the installed solver retains the previous local Schwarzschild-discriminant diagnostic and additionally returns the map from a freely specified current W to the polar fields V and H1. In the conventions of [Lockitch, Andersson & Friedman, Sec. III](https://arxiv.org/abs/gr-qc/0008019), L=ell(ell+1), H=epsilon+p and the Eulerian pressure and density perturbations vanish. In areal radius and geometric units,

    H1 = -16π H exp(2Λ) r W/L,
    V  = [H exp(Φ+Λ) r W]' / [L H exp(Φ+Λ)].

These equations come from the tr and angular momentum constraints. For the isentropic perturbation the radial advection constraint vanishes identically. On the regular n=1 star take x=r/R and W=x^ell(1-x²)g(x²). This family has the regular vector harmonic parity at the center. The radial current vanishes at the free surface. Since H vanishes linearly there, H1 and its first derivative join zero in the isolated exterior. V has a finite surface limit. For smooth g the assignment is one-to-one because W is itself a velocity observable in the fixed RW gauge. Independent polynomial g therefore give infinitely many global stationary currents even at a single ell,m. Polynomial approximants are dense for g in C¹[0,1] in the C¹ norm by uniformly approximating g′ and integrating. The first six Chebyshev polynomials provide explicit sample fields. Their sampled W matrix has rank six. Independently differencing exp(Φ−Λ) H1 across the star recovers the angular constraint, with maximum relative column defect dropping from 2.43e−4 to 1.52e−5 on dividing the difference step by four.

This construction establishes the global current sector. Exhaustion of all possible stationary metric/thermodynamic perturbations also requires the static-sector uniqueness or linearization-stability hypothesis discussed by the authors. The release row covering the global nullspace therefore stays withheld. The exported graph is conditional on smooth fixed matter, closure and multipole as stated; axial fields are outside this calculation. No zero-frequency root polish or division by ω is involved.

To replay, run the installed interpreter on check.py with the repository path, an empty native build directory and the output JSON path.
