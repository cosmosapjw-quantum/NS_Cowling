"""Two-jump finite-density G19 polar determinant. Run from the repository root."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import root

from compose_modes.background import BackgroundEOS, solve_background
from compose_modes.contours import SpectralWindow, root_count
from compose_modes.exterior import ExteriorProblem, line_distance
from compose_modes.interfaces import InterfaceLaw, LayeredPolar, junction_matrix
from compose_modes.operators import C_KM
from compose_modes.polar import coefficients

HERE = Path(__file__).resolve().parent
MATRIX = Path("specs/full_gr/spherical_release_matrix.json")
REQUEST = next(r for r in json.loads(MATRIX.read_text())["diagnostics"] if r["id"] == "css_two_jump")
EYE = np.eye(4)
THETA = 1.0
RAY_LENGTH = 230.0
DISK_RADIUS = 0.001


def encode(obj):
    if isinstance(obj, complex):
        return [obj.real, obj.imag]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.generic):
        return obj.item()
    raise TypeError(str(type(obj)))


def background(refine=False):
    args = REQUEST["request"]["background"].copy()
    hc, step = args.pop("central_h"), args.pop("max_step_h")
    args.pop("kind")
    eos = BackgroundEOS.piecewise_css(**args)
    assert json.loads(json.dumps(eos.css)) == REQUEST["reference"]["model"]["css_parameters"]
    b = solve_background(eos, central_h=hc, max_step_h=step / (2 if refine else 1),
                            rtol=3e-11 if refine else 2e-9, atol=3e-13 if refine else 1e-11)
    reference = REQUEST["reference"]["background"]
    assert max(abs(b.mass_geom_km/reference["mass_geom_km"]-1), abs(b.radius_km/reference["radius_km"]-1)) < 1e-7
    return b


class Transfer:
    """Fixed log-radius RK4 on separate material intervals, with exact jump maps."""
    def __init__(self, b, n, center, *, ray_length=RAY_LENGTH):
        self.ray_length = ray_length
        self.b, self.n, self.center = b, n, center
        self.op = LayeredPolar(b, "equilibrated", 2)
        self.ext = ExteriorProblem.from_background(b, 2, "polar")
        self.grids = []
        self.interpolation_defect = 0.
        # From the LD coefficients, x dy/dx depends on w only through
        # w^-2, 1 and w^2. Recover the three matrix coefficients once per
        # RK node. Cross-check at a distinct, nonreal w.
        sample = np.array([0.5, 1., 2.])
        inv = np.linalg.inv(np.column_stack([1/sample, np.ones(3), sample]))
        bounds = [center*b.radius_km] + [b.state_at_enthalpy(h, side="high").r_km for h in b.crossings] + [b.radius_km]
        for segment, (lo, hi) in enumerate(zip(bounds, bounds[1:])):
            radius = np.geomspace(lo, hi, 2*n+1)
            radius[[0,-1]] = [lo, hi]
            blocks = []
            for j, r in enumerate(radius):
                side = ("low" if j == 0 and segment > 0 else
                        "high" if j == 2*n and segment < len(bounds)-2 else
                        "interior" if j == 2*n and r == b.radius_km else None)
                q = self.op.q(b.state_at_radius(float(r), side=side))
                def raw(w):
                    return coefficients(2, w, self.op.Hc, q, EYE)[0]
                terms = np.einsum("ab,bij->aij", inv, [raw(np.sqrt(s)) for s in sample])
                w = 0.64-0.02j
                direct = raw(w)
                check = terms[0]/w**2 + terms[1] + terms[2]*w**2
                defect = np.linalg.norm(check-direct)/np.linalg.norm(direct)
                self.interpolation_defect = max(self.interpolation_defect, defect)
                blocks.append(terms)
            self.grids.append((math.log(hi/lo)/n, np.stack(blocks)))
        assert self.interpolation_defect < 1e-12

    def matrix(self, k, laws, method):
        omega = k*C_KM/self.b.mass_geom_km
        w = self.op.frequency(omega)
        state = self.op.regular_basis(omega, self.center*self.b.radius_km)
        for j, (step, terms) in enumerate(self.grids):
            matrices = terms[:,0]/w**2 + terms[:,1] + terms[:,2]*w**2
            for i in range(self.n):
                a, mid, end = matrices[2*i:2*i+3]
                s1 = a@state
                s2 = mid@(state+step/2*s1)
                s3 = mid@(state+step/2*s2)
                s4 = end@(state+step*s3)
                state += step/6*(s1 + 2*s2 + 2*s3 + s4)
            if j < len(laws):
                state = junction_matrix(omega, self.op, laws[j]) @ state
        master = np.column_stack([self.op.surface_state_to_master(y[:2], omega) for y in state.T])
        if method == "ray":
            outgoing = self.ext.contour(omega, self.b.radius_km, theta=THETA,
                                        endpoint=self.ray_length, order=16, rtol=3e-10)["state"].copy()
        else:
            outgoing = self.ext.collocation(omega, self.b.radius_km, theta=THETA,
                                             points=96, scale=14.)["state"].copy()
        outgoing[1] /= self.b.compactness
        wedge = master[0]*outgoing[1] - master[1]*outgoing[0]
        return np.vstack([state[3], wedge]), master, outgoing


def solve(frame, kind, method, seed):
    laws = [InterfaceLaw.from_background(frame.b, i, kind) for i in range(2)]
    def det(z):
        return np.linalg.det(frame.matrix(z, laws, method)[0])
    def fun(t):
        v = det(complex(*t))
        return [v.real, v.imag]
    guess = root(fun, [seed.real, seed.imag], tol=5e-11)
    k = complex(*guess.x)
    if not guess.success or not 0 < k.real < .35 or k.imag >= 0:
        raise RuntimeError((kind, seed, guess.message, k))
    mat, master, outgoing = frame.matrix(k, laws, method)
    _, s, vh = np.linalg.svd(mat)
    a = vh[-1].conj()
    return dict(k=k, singular_ratio=s[-1]/s[0], outgoing=line_distance(master@a, outgoing),
                surface_X_row_residual=abs(mat[0]@a)/np.linalg.norm(mat[0]), calls=int(guess.nfev))


def main():
    basic, fine = Transfer(background(), 64, .004), Transfer(background(True), 128, .002)
    record = dict(schema="css_polar_followup_v1", seed_omega=REQUEST["request"]["omega"],
                  signed_frequency="exp(-i omega t); k=M_geom_km omega/c_km_s",
                  basis="regular ell=2 LD, sharp self-bound surface, X=0 plus outgoing Zerilli wedge",
                  controls=dict(per_layer_steps=[64,128], center_fraction=[.004,.002], angle=THETA,
                                ray_length=RAY_LENGTH, collocation_points=96, collocation_scale=14.),
                  radius_km=fine.b.radius_km, mass_geom_km=fine.b.mass_geom_km,
                  eos_id=fine.b.eos.identity, max_interpolation_defect=max(basic.interpolation_defect,fine.interpolation_defect),
                  rows=[])
    for kind in REQUEST["request"]["perturbation"]["conversion"]:
        seed = complex(*REQUEST["request"]["omega"])*basic.b.mass_geom_km/C_KM
        coarse = solve(basic, kind, "collocation", seed)
        result = solve(fine, kind, "ray", coarse["k"])
        k = result["k"]
        omega = k*C_KM/fine.b.mass_geom_km
        laws = [InterfaceLaw.from_background(fine.b, i, kind) for i in range(2)]
        interior = fine.op.solve_layered(omega, laws, center_fraction=.0015, rtol=1e-10,
                                         max_step_fraction=.012, max_evaluations=60000)
        _, _, ext = fine.matrix(k, laws, "collocation")
        block_mismatch = line_distance(interior["master"], ext)
        junctions = [{key:x[key] for key in ("fluid_relative","flux_relative","geometry_relative")}
                     for x in interior["interfaces"]]
        window = SpectralWindow(k, DISK_RADIUS, ell=2, parity="polar")
        count = root_count(lambda z:np.linalg.det(fine.matrix(z, laws, "ray")[0]), window, n=4, budget=20)
        diff_hz = abs(k-coarse["k"])*C_KM/(2*math.pi*fine.b.mass_geom_km)
        row = dict(law=kind, coarse=coarse, fine=result, frequency_hz=omega.real/(2*math.pi),
                   Im_omega_rad_per_s=omega.imag, complex_grid_shift_hz=diff_hz, junctions=junctions,
                   independent_layered_match=interior["match_relative"], layered_evaluations=interior["evaluations"],
                   independent_surface_geometry=interior["surface"]["geometry_relative"],
                   independent_outgoing_line_distance=block_mismatch,
                   winding=count, damping_status="DAMPING_UNRESOLVED")
        record["rows"].append(row)
        print(kind, k, diff_hz, block_mismatch, count["status"], flush=True)
        (HERE/"result.json").write_text(json.dumps(record, indent=2, default=encode, allow_nan=False)+"\n")
        assert result["outgoing"] < 1e-8 and result["surface_X_row_residual"] < 1e-8
        assert block_mismatch < 3e-6 and diff_hz < 1.
        assert max(max(z.values()) for z in junctions) < 1e-8
        assert interior["surface"]["geometry_relative"] < 1e-8
        assert count["status"] == "COUNT_STABLE_NUMERICALLY" and count["zero_count"] == 1


if __name__ == "__main__":
    main()
