# Independent Darmois trace rows and surface gauge

The \(n=1\) rotating equilibria are the original G22 \(BU0\), \(BU4\),
and \(BU8\) packets. The coordinates are dimensionless
\(t'=ct/r_e,\ x=\bar r/r_e,\ \theta,\phi\). Let
\(s=x-R(\theta)\) flatten the material surface and
\(y^A=(t',\theta,\phi)\) be its coordinates. Both sides use the same
worldtube identification and orientation of the outward normal. We use
signature \((-+++)\), Fourier phase \(\exp(im\phi-iWt')\) and
\(W=\omega r_e/c=.73\), and write \(H_{ab}=h_{ab}+\mathcal L_\xi g_{ab}\)
for the metric perturbation pulled back to the unperturbed material
worldtube. Quantities in this calculation are regular jets of \(H\) at
\(s=0\), and their jumps are in the same chart.

## Six metric and six curvature rows

Write \(g_{AB}=q_{AB},\ g_{sA}=\beta_A,\ g_{ss}=N^2+\beta_Aq^{AB}\beta_B\)
in the flattened chart. The unit conormal is \(N\,ds\). Direct projection
of the covariant derivative of the normal, or elimination of
\(\Gamma^s{}_{AB}\), gives
\[
K_{AB}=\frac{\partial_s q_{AB}-D_A\beta_B-D_B\beta_A}{2N}.
\]
Here \(D\) is the Levi-Civita derivative of the timelike induced metric
\(q\). The determinant of \(q\) is nonzero and \(N^2>0\) on all sampled
points. For \(\delta q_{AB}=H_{AB},\ \delta\beta_A=H_{sA}\), its
linearization is
\[
\begin{aligned}
2N\,\delta N &=
  H_{ss}-2\beta^AH_{sA}+\beta^A\beta^BH_{AB},\\
2N\,\delta K_{AB} &=
  \partial_s H_{AB}-D_A H_{sB}-D_B H_{sA}
  +2\,\delta\Gamma^C{}_{AB}[q]\,\beta_C-2\,\delta N K_{AB}.
\end{aligned}
\]
The sign of the final term follows by differentiating \(2NK\).
In the absence of a surface stress layer, these give the twelve
Darmois jump rows \([\delta q_{AB}]=[\delta K_{AB}]=0\). Geometry on
the two sides in this numerical study comes from the same source
interpolant. The calculation therefore probes jumps of perturbation
jets on a common background.

For each \(m\) fix the two tangential derivatives
\(\partial_{t'}=-iW\) and \(\partial_\phi=im\).
The remaining pointwise jump-jet vector comprises
\(([H_{ab}],[\partial_s H_{ab}],[\partial_\theta H_{ab}])\).
Its map to the twelve rows is onto. The six \(H_{AB}\) entries can
assign any metric jump. With them fixed, the six \(\partial_s H_{AB}\)
entries assign any curvature jump via the block \(I_6/(2N)\).
The normal-index \(\partial_s H_{s\mu}\) entries have zero coefficients.
When the induced metric trace agrees as a function of \(\theta\),
its tangential derivative also agrees. Removing those six redundant
derivative differences gives a trace-consistent 24-column map with
the same rank twelve. The pointwise unconstrained 30-column map has
a larger kernel because it permits independent jumps in the
derivative of a continuous tangential trace.

For shared smooth \(H\) across \(s=0\), its tangential derivatives
already match. In that case equality of the six tangential slots of the
\(s\)-derivative suffices for Darmois. Shared \(H\) and its entire first
jet is another sufficient condition, with eight additional value or
normal-derivative agreements on this common chart. For Eulerian \(h\),
this conclusion uses a synchronized material pullback and the same
background first derivatives. Independent coordinates or displacements
must first be transformed to a common worldtube identification.

## Kernel on trace-consistent jets

On a fixed Fourier sector consider a gauge vector vanishing pointwise on
the worldtube with jet \(v=s\,a(y)+s^2 b(y)/2\). Independent point data
are \(a,\partial_\theta a,b\), each with four components. Because the
worldtube is pointwise fixed by the diffeomorphism, both its induced
metric and extrinsic curvature computed from \(g+\mathcal L_v g\) have
zero first-order change. This establishes the inclusion of these gauge
jets in the kernel without requiring a vacuum field equation.
The map to trace jets is injective. At \(s=0\),
\((\mathcal L_vg)_{sA}=g_{Aj}a^j\) and
\((\mathcal L_vg)_{ss}=2g_{sj}a^j\) recover \(a\). The same inverse
recovers \(\partial_\theta a\) from the corresponding tangential
derivatives after subtracting the known metric-derivative terms,
and recovers \(b\) from their \(s\)-derivatives after subtracting the
known \(a\) and tangential-derivative terms. These twelve gauge
parameters therefore span the twelve-dimensional trace-consistent
kernel. This is a local interface result. Transformations that
also preserve a bulk gauge and global radiation boundary require
additional differential constraints.

The experiment uses 36 cases over BU0_401, BU4_401, BU8_201 and
BU8_401, three off-axis colatitudes and \(m=0,1,2\).
It independently differentiates the earlier nonlinear unit-normal
traces by real centered differences of both parts of a complex
perturbation. SVD is evaluated in the stated, unscaled coordinate
jet basis.

| Quantity | Measured result |
|---|---:|
| Rank on full and trace-consistent jets | 12, 12 |
| Rank of explicitly constructed gauge jets | 12 |
| Smallest nonzero singular value of trace-consistent map | \(\ge 0.4139\) |
| Difference of gauge and kernel orthogonal projectors | \(\le 1.60\times10^{-15}\) |
| Normalized residual of gauge columns | \(\le 8.72\times10^{-18}\) |
| Relative difference against nonlinear-trace differentiation | \(\le 3.79\times10^{-10}\) |

## Physical vacuum

In the cold \(n=1\) polytrope use native density scaled to the
dimensionless radius and the associated scaled \(K\).
Then \(p=Kn^2,\ \epsilon=n+p,\ \mathcal H=\log(1+2Kn)\).
For fractional Lagrangian baryon compression \(D=\Delta n/n\),
\[
\Delta p=2pD,\qquad
\Delta\mathcal H=(1-e^{-\mathcal H})D
 =\frac{\Delta p}{\epsilon+p}.
\]
The background enthalpy has \(\mathcal H \sim \gamma d\) on the
interior, where \(d=-s\) and \(\gamma=-\partial_s\mathcal H>0\).
For bounded compression the **regular** free-surface limit
\(\Delta\mathcal H=0\) follows from the material equation. Then
\(\Delta p=O(d^2)\). If \(\Delta\mathcal H\) has a nonzero surface
limit, \(D\) instead grows as \(1/d\) although \(\Delta p=O(d)\)
still tends to zero. Thus setting the raw pressure perturbation
to zero at the endpoint alone cannot enforce regularity.
If the unknowns include independent Eulerian enthalpy and the
normal displacement in the flattened chart, their regular trace
relation is \(\delta\mathcal H+\xi^s\partial_s\mathcal H=0\).
Whether this supplies a separate numerical row depends on the
choice of unknowns and boundedness enforced at the surface.
The G22 profile finite-distance tests recover the corresponding
leading coefficients within 0.144% at \(d=2.5\times10^{-4}\).

## Replay

The script uses the original local G22 packet and manifest pairs,
validated by the previous loader. From repository root:

~~~sh
export PYTHONPATH=python_frontend OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=artifacts/full_gr/G23_transmission/junction
python3 "$d/trace_rank.py" "$G22_PACKET_ROOT" "$RUN/junction.json"
cmp "$d/results.json" "$RUN/junction.json"
~~~

The baseline moving-surface derivation and examples are in
[the previous oblate worldtube study](../../G23_global/surface/README.md).
