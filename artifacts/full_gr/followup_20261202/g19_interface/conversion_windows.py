"""Toggle each conversion law separately on the same two-interface star."""
import json
import math
from itertools import product

import numpy as np
from scipy.optimize import root

from css_polar import (
    C_KM, HERE, THETA, InterfaceLaw, SpectralWindow, Transfer,
    background, encode, line_distance, root_count,
)

WINDOW = SpectralWindow(.047+0j, .022, ell=2, parity="polar")
# Exploratory real-frequency seeds, dimensionless M omega/c; the disk/count
# is identical for all four models. Each pair is ordered center -> surface.
SEEDS = {
    ("slow", "slow"): (.038, .057),
    ("slow", "rapid"): (.052,),
    ("rapid", "slow"): (.045,),
    ("rapid", "rapid"): (),
}


def independent_residual(frame, laws, k):
    omega = k*C_KM/frame.b.mass_geom_km
    interior = frame.op.solve_layered(omega, laws, center_fraction=.0015, rtol=4e-11,
                                      max_step_fraction=.012, max_evaluations=90000)
    ext = frame.ext.collocation(omega, frame.b.radius_km, theta=THETA, points=112,
                                scale=34.)["state"].copy()
    ext[1] /= frame.b.compactness
    u = interior["master"]
    # Fixed nonzero projective component removes arbitrary phases from the
    # rectangular SVD; used only for local corrections, never for winding.
    if min(abs(u[0])/np.linalg.norm(u), abs(ext[0])/np.linalg.norm(ext)) < .02:
        raise RuntimeError("local projective chart is ill-conditioned")
    return u[1]/u[0] - ext[1]/ext[0], line_distance(u, ext), interior


def solve_pair(frame, laws, seed):
    def fun(t):
        k = complex(*t)
        if not WINDOW.contains(k):
            raise RuntimeError("local search left the common disk")
        value = np.linalg.det(frame.matrix(k, laws, "ray")[0])
        return [value.real, value.imag]
    found = root(fun, [seed, -1e-10], tol=5e-12)
    if not found.success:
        raise RuntimeError(found.message)
    k = complex(*found.x)
    # Discriminating check using adaptive enthalpy multiple shooting, explicit
    # interface displacements, no jump transfer matrices, independent exterior.
    z = k
    step = 2e-8
    history = []
    for _ in range(12):
        f, dist, interior = independent_residual(frame, laws, z)
        history.append(dict(k=z, line_distance=dist))
        if dist < 1e-9:
            break
        step = min(step, max(2e-10, dist*1e-6))
        g = independent_residual(frame, laws, z+step)[0]
        delta = f*step/(g-f)
        if abs(delta) > .001:
            raise RuntimeError("projective correction exceeded local neighborhood")
        z -= delta
    if history[-1]["line_distance"] >= 1e-9:
        raise RuntimeError(("multiple shooting root unresolved", history))
    j = max(max(r[name] for name in ("geometry_relative", "flux_relative", "fluid_relative"))
            for r in interior["interfaces"])
    assert j < 1e-8 and interior["surface"]["geometry_relative"] < 1e-8
    hz = C_KM/(2*math.pi*frame.b.mass_geom_km)
    assert abs(z.real-k.real)*hz < .5
    return dict(transfer_k=k, multiple_shooting_k=z, transfer_nfev=int(found.nfev),
                multiple_shooting_frequency_Hz=z.real*hz, frequency_difference_Hz=abs(z.real-k.real)*hz,
                multiple_shooting_history=history, interface_residual=j,
                surface_geometry=interior["surface"]["geometry_relative"], damping_status="DAMPING_UNRESOLVED")


def main():
    # Exact continuum outgoing Jost line is analytic in the wedge of this
    # upper ray away from k=0. Its fixed-endpoint truncated series and regular
    # transfers contain no variable-denominator projective normalization.
    assert (WINDOW.center*np.exp(1j*THETA)).imag > WINDOW.radius
    frame = Transfer(background(True), 128, .002, ray_length=1600.)
    result = dict(schema="G19_conversion_windows_v1", common_disk=WINDOW.record(),
                  controls=dict(cut=.002, steps_per_layer=128, ray_length=1600., ray_angle=THETA,
                                ray_order=16, archive_base="009827852fb78ef78b6fab1f71771df22aafb702"),
                  rows=[])
    for kinds in product(("slow", "rapid"), repeat=2):
        laws = [InterfaceLaw.from_background(frame.b, i, name) for i, name in enumerate(kinds)]
        def det(z):
            return np.linalg.det(frame.matrix(z, laws, "ray")[0])
        count = root_count(det, WINDOW, n=32, budget=132)
        roots = [solve_pair(frame, laws, seed) for seed in SEEDS[kinds]]
        assert count["status"] == "COUNT_STABLE_NUMERICALLY"
        assert count["zero_count"] == len(roots)
        assert len(roots) < 2 or abs(roots[0]["transfer_k"]-roots[1]["transfer_k"]) > .001
        result["rows"].append(dict(laws=kinds, count=count, roots=roots))
        print(kinds, count["zero_count"], [r["multiple_shooting_frequency_Hz"] for r in roots], flush=True)
        (HERE/"conversion_windows.json").write_text(json.dumps(result, indent=2, default=encode,
                                                               allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
