"""Matched two-current laws on a fixed density coordinate in three GR stars."""
from copy import copy
import math
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, digest_obj, read_json
from compose_modes import same_star as ss
from compose_modes.joined import prepare_joined
from validation.reference import check_gr_refinement as extra, check_gr_tolerance as tol
from validation.reference import check_high_gr as high, check_gr_tangent as tangent
from validation.reference import gr_adjoint as adj
from validation.reference.kernel_experiment import DOC, Model, require

PARENT = DOC/"gr_conditional_20261228"
LABELS = high.LABELS
STARS = {"A": .55, "B": .50, "C": .525}
MESH = {"design": (1025, 2), "fine": (2049, 2), "ray": (1025, 1)}
SIGNS = {"minus": -1, "plus": 1}
LIMIT = 1e-6
# Centres fixed by a zero-rate pilot, independent of the design.
WINDOWS = {"A": high.WINDOWS}
for name, centers in (("B", (177.1, 72.2, 52.5, 40., 33.2)),
                      ("C", (174.2, 71.5, 52.8, 40.3, 33.3))):
    WINDOWS[name] = dict(zip(LABELS, zip(centers, (1., 1., 1., .7, .7)), strict=True))


def identity(script):
    paths = [Path(p) for p in (__file__, adj.__file__, tol.__file__, script,
                               PARENT/"endpoint.json", PARENT/"tangent.json", PARENT/"high.json")]
    files = {p.name: digest(p) for p in paths}
    previous = read_json(PARENT/"endpoint.json")
    require(files["endpoint.json"] ==
            "5c64ba0b29363ad49650e4bdcad71c0397f5b12d88d002489eff5983776085e5"
            and files["high.json"] == "a308a53e985ce299ca8acbdb31f531a12d5ea3e8372177aa65e17ec97caae570"
            and previous["inputs"] == extra.identity(PARENT), "historical endpoint changed")
    return files


def old_law():
    doc = read_json(PARENT/"endpoint.json")
    row, = [w for w in doc["linear"]["rows"]["16"]["curve"] if w["limit"] == LIMIT]
    tol.verify(read_json(PARENT/"tangent.json")["levels"][0]["projections"]["16"], LIMIT, row)
    return np.asarray(row["u"])


def star_case(nc, points, j):
    bg, profile, meta = prepare_joined(nc, response_points=points)
    gap = [[h, a+b] for h, a, b, _, _ in profile]
    eos = ss._SFHo(bg, gap, dict(meta["star"], response_sha256=ss.digest(gap)))
    eos.kind = "sfho_joined"
    eos.identity = ss.digest(dict(thermodynamics=eos.identity, kind=eos.kind, gap=gap))
    eos.breaks = tuple(float(h) for h in bg.eos.knots if h < bg.h_c)
    star = ss.solve_background(eos, central_h=bg.h_c, rtol=1e-10/(j+1),
                               max_step_h=.003/(j+1), r0_km=.001/(j+1))
    controls = dict(ss._CONTROLS[j], chart="V")
    require(abs(star.mass_geom_km/bg.mass_geom_km-1) < 2e-7
            and abs(star.radius_km/bg.radius_km-1) < 2e-7, "background disagreement")
    return bg, np.asarray(profile), meta, star, controls


def material(key, mesh):
    nc = STARS[key]
    bg, t, meta, star, controls = star_case(nc, *MESH[mesh])
    n = np.r_[0., meta["density_grid_fm3"]]
    require(n[-1] == nc and digest_obj(t.tolist()) == meta["profile_sha256"],
            "material mismatch")
    if key == "A":
        level = read_json(high.PRIOR)["levels"][{"design": 2, "fine": 3, "ray": 1}[mesh]]
        require(star.identity == level["gr_identity"] and level["controls"] == controls,
                "reference GR drift")
    if key == "B" and mesh != "fine":
        ref = read_json(DOC/"joined_controls_20261227.json")["cases"]["transfer"]
        require(all(meta[k] == ref[k] for k in ("profile_sha256", "matrix_sha256")),
                "transfer star drift")
    phi = tangent.basis(n, 16)
    shell = np.linspace(.16, .55, 17)[:-1] < nc
    require(np.array_equal(np.any(phi > 0, axis=0), shell), "shell support")
    info = dict(star=key, mesh=mesh, central_density_fm3=nc, controls=controls,
                gr_identity=star.identity, mass_msun=meta["star"]["mass_msun"],
                radius_km=star.radius_km, inputs=meta["star"]["inputs_sha256"],
                native=meta["star"]["native_sha256"], matrix_sha256=meta["matrix_sha256"],
                profile_sha256=meta["profile_sha256"], points=MESH[mesh][0],
                active=int(sum(shell)))
    return bg, t, phi, star, info


def validate(row, key, label, fraction):
    c, r = WINDOWS[key][label]
    f = complex(row["frequency_hz"], row["omega_imag_rad_s"]/math.tau)
    require((row["disk_center_hz"], row["radius_hz"]) == (c, r)
            and abs(f-c) < r and row["count"] == 1 and 0 <= row["svd_relative"] < 1e-7
            and 0 <= row["outgoing_mismatch"] < 2e-6
            and 0 <= row["moment_rank_ratio"] < 1e-4
            and all(0 <= row[k] < 1e-4 for k in
                    ("moment_spread_hz", "correction_hz", "roundoff_indicator_hz")),
            "unresolved pole")
    if fraction is not None:
        require(row["fraction"] == fraction and 0 <= row["stage_bound"] < 1
                and (fraction == 0 or f.imag < 0), "reaction fraction, stage or sign")
    return f


def sample(disk, key, label, fraction=1., *, repeat=False):
    row = dict(fraction=fraction, **disk.sample(fraction, label, window=WINDOWS[key][label]))
    f = validate(row, key, label, fraction)
    if repeat:
        # Re-evaluate even the common nodes of the two quadrature rules.
        disk.cache.clear()
        hz = disk.scale/math.tau
        window = ss.SpectralWindow(complex(disk.k0), row["radius_hz"]/hz, 2, "polar")
        k, rank, defect = ss._moment(disk.matrix, window, 32)
        g = k*hz
        require(g.imag < 0 and abs(g-f) < 1e-8, "32-node mismatch")
        row["repeat"] = dict(hz=[float(g.real), float(g.imag)], rank=float(rank),
                             defect=float(defect))
    return row


def shifted(disk, scale):
    """Share only fixed geometry. Shift the four atoms before mixing and reset caches."""
    require(scale.shape == (disk.left.size,) and np.all(abs(scale-1) < .05000001),
            "invalid rate multiplier")
    new = copy(disk)
    new.cache = {}
    new.k0 = None
    new.beta = disk.beta*scale[-1]
    for side in ("left", "right"):
        old = getattr(disk, side)
        grid = copy(old)
        grid.beta = old.beta*scale[old.parent]
        setattr(new, side, grid)
    return new


def compare(sides, key, *, repeat=False):
    roots = []
    for side in SIGNS:
        rows = sides[side]["rows"]
        require(set(rows) == set(LABELS), "missing mode")
        z = []
        for label in LABELS:
            row = rows[label]
            f = validate(row, key, label, 1.)
            if repeat:
                rec = row["repeat"]
                g = complex(*rec["hz"])
                require(g.imag < 0 and abs(g-f) < 1e-8 and 0 <= rec["rank"] < 1e-4
                        and 0 <= rec["defect"] < 1e-4, "repeat mismatch")
                f = g
            z.append(f)
        roots.append(z)
    a, b = np.asarray(roots)
    require(max(abs(b-a)) < .01, "pair displaced")
    logs = np.log([b.real/a.real, b.imag/a.imag])
    return dict(log_frequency=logs[0].tolist(), log_decay=logs[1].tolist(),
                max_lower=np.max(abs(np.expm1(logs[:, :4])), axis=1).tolist(),
                agrees=tol.lower_agreement(*logs, LIMIT), g5=float(np.expm1(logs[1, 4])))


def run_pair(key, t, phi, star, info, u, *, geometry=None, repeat=False):
    dx = tol.EPS*(phi@u)
    require(np.max(abs(dx)) < .05000001, "amplitude")
    sides = {}
    for side, sign in SIGNS.items():
        scale = 1+sign*dx
        profile = high.scaled(t, scale)
        disk = (high.gr.JoinedDisk(star, profile, info["controls"]) if geometry is None
                else shifted(geometry, scale))
        rows = {k: sample(disk, key, k, repeat=repeat) for k in LABELS}
        sides[side] = dict(profile_sha256=digest_obj(profile), rows=rows)
    result = compare(sides, key)
    print(key, info["mesh"], result["max_lower"], result["g5"], flush=True)
    return dict(sides=sides, comparison=result,
                repeat=compare(sides, key, repeat=True) if repeat else None)
