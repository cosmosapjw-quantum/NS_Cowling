# Spherical axial metric contribution to the cubic frequency

Consider a smooth barotropic TOV star, a sheet-free surface, and the axial
Regge–Wheeler gauge for each spherical harmonic with \(\ell\ge2\).
Use \(x=r/R_0\), areal radius, asymptotic time, and phase
\(\exp(im\phi-i\omega_{\rm in}t)\). The coefficient measured here is one
partial derivative at a fixed spherical background and fixed leading axial
current variable \(U\). For \(\kappa=-\omega_{\rm co}/\Omega\) and
\(\eta=\Omega^2R_0^3/(GM_0)\), define \(z=(\omega_{\rm in}R_0/c)^2\).
Then \(dz/d\eta=C(m-\kappa_0)^2\) at zero spin. Both \(z\) and \(\eta\)
are dimensionless. The dimensional cubic term in \(\omega_{\rm co}\) is
\(-b R_0^3\Omega^3/(GM_0)\).

## Interior reduction and matching

Write \(h=h_{tA}\) for the radial amplitude, \(L=\ell(\ell+1)\),
\(S=\Phi'+\Lambda'\), \(a=x^2e^{-2\Phi}/(L-2)\), with primes denoting
\(d/dx\). The spherical odd Einstein equations have a radial flux \(Q\).
The angular momentum constraint supplies its radial divergence and the
radial axial equation eliminates the odd radial metric component in the
frequency domain. With the LFA normalization of the fluid variable these
two equations are
\[
 (1-za)Q=h'-2h/x,\qquad
 Q'+(2/x-S)Q=(L-2)e^{2\Lambda}h/x^2+4S(h+U)/x .
\]
The \(U+h\) factor is the covariant fluid current in this convention.
At \(z=0\), differentiation of \(h'-2h/x\) gives the static LFA metric
equation, including \(4S U/x\) on the right. With \(U=-h\), the current
vanishes. For \(F=e^{\Phi-\Lambda}\) the independent odd master equation is
\(F(FZ')'+(z-V)Z=0\), with
\(V=e^{2\Phi}[L/x^2-6m/(R_0x^3)+4\pi R_0^2(\epsilon-p)]\) in geometrized
matter units. Substitution of \(h=F(xZ)'\) gives
\(Q=(L-2)e^{\Phi+\Lambda}Z/x\). At each compactness the code checks both
flux identities for 60 arbitrary regular-point Cauchy data samples. This
checks the background signs and the coefficient multiplying \(z\).
[Static hybrid equations](https://arxiv.org/abs/gr-qc/0210102)

At the center \(h=O(x^{\ell+1})\). At \(x=1\), match \(h'=D(z)h\) using
the conservative exterior derivative derived in [the vacuum calculation](../relativistic/README.md).
For \(q=h'-2h/x\), the exact change in the bulk divergence is
\[
 \frac{za}{1-za}\{q'+(2/x-S)q\}+\frac{za'}{(1-za)^2}q .
\]
The generalized hybrid eigenproblem is solved at signed \(z\) with this
bulk term and the linearized exterior row. Refining the centered \(z\) step
and the radial/angular basis tests the derivative at zero. A second solver
uses a radial boundary-value problem for \(h,Q,\partial_z h,\partial_z Q\)
at fixed \(U\), then differentiates the original normalized hybrid residual
by constrained linear least squares. The two calculations use different
radial representations and different root estimators.

| \(C\) | Branch (\(m=2\)) | Bulk + exterior \(b\) | Flux BVP \(b\) |
|---|---|---:|---:|
| .150 | sectoral | −.00230617 | −.00230621 |
| .150 | secondary | −.00057642 | −.00057648 |
| .165 | sectoral | −.00282087 | −.00282459 |
| .165 | secondary | −.00074024 | −.00073962 |

The table uses \(\ell_{\max}=14\) and radial degree count 16. The largest
difference is \(3.73\times10^{-6}\) in \(b\). The flux solver's normalized
linearized hybrid residual ranges up to \(0.0045\) at this resolution.
The finite-difference output records the bulk and exterior derivatives
separately. Their first-order sum reproduces the combined response.
The two operators share the leading GR fluid equations; agreement tests
the metric derivative within this partition. Quadrupolar deformation,
mixed spin/frequency terms, other parity sectors and the moving surface
are required for a physical total. The vacuum-only value is already included.

## Replay

In the repository root run

~~~bash
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G21_cubic/metric_inertia
python3 "$d/interior.py" "$RUN/interior.json"
python3 "$d/flux_bvp.py" "$RUN/flux_bvp.json"
cmp "$d/results.json" "$RUN/interior.json"
cmp "$d/flux_bvp.json" "$RUN/flux_bvp.json"
~~~
