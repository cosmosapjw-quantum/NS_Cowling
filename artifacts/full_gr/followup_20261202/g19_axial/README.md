# KR3 axial empty disk and forced response

The control star has the KR energy-density EOS p=100 ε² in geometric km units, central mass-equivalent density 3×10^15 g/cm³ and ℓ=2. For the dimensionless frequency k=ωM_geom/c, the public wheel runs two retarded exterior methods over the empty disk centered at 0.44−0.2112i, radius .003. Both return numerical count zero. The seeded disk centered at .4115693162885251−.2112025752864397i with radius .006 returns one verified root. Each test is repeated after doubling the count order and changing interior controls. The two disks supply an occupied positive control and a finite empty-window control.

The independent frequency-domain response computation integrates the TOV mass and enthalpy in areal radius and solves logarithmic-derivative equations. With time dependence exp(−iωt), F=exp(Φ−Λ), d/dr*=F d/dr, and axial potential V=exp(2Φ)[ℓ(ℓ+1)/r²−6m/r³+4π(ε−p)], set U=r(dZ/dr*)/Z. The first-order equation is dU/dr=U/r+(r/F)[V−(ω/c)²−(U/r)²]. The regular center limit is (ℓ+1)exp(Φ_c). In the vacuum use the outgoing impedance on a complex ray with Im(k exp(iθ))>0. The interior and exterior surface slopes are converted to the common coordinate r*/R. Continuity of Z and the prescribed unit outward derivative jump give Z(R)=1/(U_out−U_in). This chart assumes that the chosen solutions remain nonzero where divided. The calculation tests two finite off-cut frequencies only. The exterior vacuum reduction and the fluid potential are described by [Ferrari and Gualtieri, Eq. 19](https://arxiv.org/abs/0709.0657).

The separate implementation uses only NumPy and SciPy. Three integrations change center cutoff, ray length, angle and integrator tolerance. At k=.15 and k=.2+.03i the two finest references move by less than 1.9e−12 in dimensionless amplitude. Across the two public exterior methods the largest absolute difference from the finest independent reference is 2.76e−12. A 1e−7 diagnostic tolerance was chosen for these amplitudes. The archived G19 input matrix sets no universal amplitude tolerance.

Run in an isolated wheel environment with the repository available as a separate input. From the repository root, set D=artifacts/full_gr/followup_20261202/g19_axial and execute the following.

```sh
python "$D/impedance.py" /tmp/axial-reference.json
python "$D/replay.py" "$PWD" /tmp/new-axial-case-runs /tmp/axial-installed.json
```

Each case is a separate request. The historical per-request operator limit is retained, and source/binary digests and actual costs are in installed.json.
