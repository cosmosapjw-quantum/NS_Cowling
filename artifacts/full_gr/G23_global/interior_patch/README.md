# Two-dimensional Einstein–fluid interior pencil on a finite rectangle

The two checked equilibrium inputs are the original G22 BU0_401 and BU8_401
packets. The inherited G23_next loader validates the packet and manifest
SHA-256 identities against the G22 index. Work in dimensionless isotropic
radius \(x=\bar r/r_e\), angle \(\theta\), time \(t'=ct/r_e\),
and the phase \(\exp(im\phi-iWt')\), \(W=\omega r_e/c\).
The rectangle \(0.28\le x\le0.49\), \(0.65\le\theta\le1.05\)
lies strictly inside both stars. All material coefficients and their
derivatives are evaluated in the actual rotating metric on this region.

## Assembly

Let \(v\) comprise the ten covariant symmetric metric components in the
upper-triangular order followed by the three spatial displacement
components, with representative \(\xi^0=0\). The earlier material
formula uses \(H=h+\mathcal L_\xi g\), \(P=g^{-1}+u u^T\),
\(D=-P:H/2\), and \(\delta u^a=u^a(u^THu)/2-\xi^b u^a{}_{,b}
+u^b\xi^a{}_{,b}\).
In the present implementation, products are differentiated explicitly by
their jets. For example,
\[
 H_{ab,k}=h_{ab,k}+\xi^c{}_{,k}g_{ab,c}
 +\xi^c g_{ab,ck}
 +g_{cb}\xi^c{}_{,ak}+g_{cb,k}\xi^c{}_{,a}
 +g_{ac}\xi^c{}_{,bk}+g_{ac,k}\xi^c{}_{,b}.
\]
Thus \(D_{,k}=-(P_{,k}:H+P:H_{,k})/2\). With \(w=\epsilon+p=n+2p\),
the mixed-stress variation is
\[
 \delta T^a{}_b=(\delta\epsilon+\delta p)u^a u_b
 +w(\delta u^a u_b+u^a\delta u_b)+\delta p\,\delta^a_b.
\]
The derivative of every product is included in
\(\delta(\nabla_a T^a{}_b)\), including the two connection-variation
terms. For the metric use the exact variation of the connection
and curvature in the earlier implementation. For
\(Z_b=g^{ac}(\nabla_a h_{cb}-\nabla_b h_{ac}/2)\),
differentiate the inverse metric, connection and metric perturbation
separately to construct \(\nabla_a Z_b\).
The reduced Einstein rows are \(E_{ab}-\nabla_{(a}Z_{b)}
+g_{ab}\nabla_cZ^c/2\). The unreduced rows and gauge are retained
as separate diagnostics.

Use six spatial jets \(v,v_x,v_\theta,v_{xx},v_{x\theta},v_{\theta\theta}\)
and the exact temporal/azimuthal derivative factors \(-iW,im\).
At every spatial collocation point apply the operator to all 78 unit
jet directions. From evaluations at \(W=0,1,-1\) obtain the three
coefficient blocks of \(A(W)=A_0+WA_1+W^2A_2\).
A simultaneous nonpolynomial analytic perturbation excites each field;
the jet contraction recreates the local operator to \(1.18\times10^{-15}\).
Against the independent predecessor nested spatial differentiation
of this same perturbation, the finest derivative step .00625 gives
relative differences below \(2.9\times10^{-9}\) for the unreduced rows,
\(3.66\times10^{-7}\) for the reduced rows and \(2.92\times10^{-10}\)
for the Lorenz gauge. The metric samples and geometry helper are common;
this compares distinct product differentiation paths.

For the discrete rectangle use centered second-order differences
in both directions, with the mixed derivative the product of centered
first derivatives. All 13 field amplitudes are prescribed at its four
faces. On the 5,9,13 grids the assembled matrices have 325,1053,2197
unknowns. At \(W=.73+.12i,m=2\) manufacture the source by applying
the analytic perturbation jets at the interior points. This differs
from the discrete matrix applied to the sampled field. The purpose is
to validate the assembly and observe the error in its inverse on a
finite region. The manufactured source and prescribed amplitudes are
not independent stellar initial or boundary conditions.

| Model | Grid | Overall field relative error | Metric error | Displacement error | Analytic-sample residual |
|---|---:|---:|---:|---:|---:|
| BU0 | 5 | .002683 | .000108 | .009440 | .001476 |
| BU0 | 9 | .001590 | .000032 | .005719 | .000370 |
| BU0 | 13 | .000698 | .000015 | .002529 | .000165 |
| BU8 | 5 | .001539 | .000103 | .005408 | .001804 |
| BU8 | 9 | .001532 | .000030 | .005509 | .000453 |
| BU8 | 13 | .001528 | .000014 | .005536 | .000201 |

The analytic-sample residual falls by factors close to four and nine
when the spacing is halved and divided by three. The coordinate
metric errors and the reconstructed gauge field errors also decrease.
The BU8 displacement error stays around 0.55%, despite small sparse
linear-system residuals (maximum \(1.63\times10^{-13}\)).
With the same assembled polynomial, shifting \(W\) to \(.73+.5i\)
changes the finest displacement error to .001601, and the three grids
decrease from .004048 to .002498 to .001601. This diagnoses frequency
sensitivity of the inverse in the fluid sector. Robust fluid
convergence requires a discretization appropriate to its mixed
differential order and a separate conditioning estimate. Neither
forcing case describes an unforced unstable star.

## Descriptor and gauge discrimination

The imposed constant Dirichlet rows are algebraic. The monic
boundary block after permutation leaves the determinant equal to the
interior determinant. A full companion linearization has dimension
\(2N\); if the remaining interior highest coefficient is nonsingular,
the determinant degree is \(2N_{\rm int}\), and the algebraic
infinite multiplicity is \(2(N-N_{\rm int})\). On the 5-by-5 grid
\(N=325\) and \(N_{\rm int}=117\). The homogeneous generalized
eigenvalue calculation finds exactly 416 infinite and 234 finite
eigenvalues. Eliminating boundary unknowns removes all 416 infinities
and returns the same finite spectrum with maximum relative matching
difference \(1.15\times10^{-11}\) on BU0 and \(9.89\times10^{-13}\)
on BU8. The same count holds independently for BU8 \(m=0,1\) with
matching errors \(3.28\times10^{-13}\), \(1.87\times10^{-12}\).
Real background coefficient conjugacy
\(A_m(W)^*=A_{-m}(-W^*)\) holds exactly in the tested jets,
for \(m=0,1,2\).

For the twelve smallest-modulus finite roots at \(m=2\), normalized
coordinate-field vectors give reduced residuals of order \(10^{-12}\),
yet the original equation residual norms range from .0896 to .503,
with separate Lorenz norms .00527 to .0231.
This is the numerical manifestation of residual gauge/constraint
obligations even after an algebraically valid descriptor solve.
The coordinates and artificial boundaries determine these spectra.
They provide no stellar mode count or physical pole identification.

## Reproduction

From the repository root:
~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_global/interior_patch
python3 "$d/patch.py" "$G22_PACKET_ROOT" "$RUN/patch.json"
python3 "$d/azimuthal.py" "$G22_PACKET_ROOT" "$RUN/azimuthal.json"
cmp "$RUN/patch.json" "$d/results.json"
cmp "$RUN/azimuthal.json" "$d/azimuthal.json"
~~~

The moving surface and real/complex exterior matching remain separate
obligations for the stellar problem. The six spatial-jet operator
implementation enables subsequent domain assembly without duplicating
the Einstein or material derivation in disjoint region-specific code.
