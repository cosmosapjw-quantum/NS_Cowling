"""Rebuild the material and audit conditional GR fits without new pole searches."""
import argparse
import math
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, digest_obj, read_json
from validation.reference import check_gr_direct as direct, check_shared_law as common
from validation.reference import check_shared_constraints as variants, gr_family as g
from validation.reference.check_modal_kernel import publish
from validation.reference.kernel_experiment import require

SHARED = ("AB", "ABC")
RAW = [f"{prefix}{k}_{m}.json" for k in g.STARS for m in g.MESH for prefix in ("", "shared_")]
RAW += [f"fit_{s}.json" for s in common.SETS]+["variants.json", "direct_B.json", "direct_C.json"]


def identity(directory):
    return dict(files={p: digest(directory/p) for p in RAW}, audit=digest(__file__),
                scripts={Path(p).name: digest(p) for p in
                         (direct.__file__, common.__file__, variants.__file__, g.__file__,
                          common.lp.__file__, common.transfer.__file__, g.tol.__file__,
                          g.adj.__file__)})


def check_mode(key, label, m):
    seed = m["seed"]
    require(seed["label"] == label and seed["signed_order"] == -int(label[1:])
            and not seed["mixed_nodes"] and seed["p_nodes"] == 0,
            "wrong signed order")
    f = g.validate(m["frozen"], key, label, None)
    ov = m["frozen"]["kinetic_overlap"]
    other = max(v for k, v in ov.items() if k != label)
    require(set(ov) == set(g.LABELS) and .97 < ov[label] <= 1+1e-13 and 0 <= other < .2,
            "overlap failed")
    z, h, y = [g.validate(row, key, label, frac)
               for row, frac in zip(m["branch"], (0., .5, 1.), strict=True)]
    require(abs(z.real-f.real) < .001 and max(abs(z.real-h.real), abs(z.real-y.real)) < .01
            and y.imag < h.imag < 0 and 0 <= m["slope_drift"] < 1e-5
            and max(abs(z.imag), abs(2*h.imag-z.imag-y.imag)) < .001*abs(y.imag),
            "unresolved continuation")
    return y, ov[label], other


def check_trial(trial, key, t, phi, u, baseline, repeat):
    sides = trial["sides"]
    dx = .05*(phi@u)
    require(set(sides) == set(g.SIGNS) and max(abs(dx)) <= .050000001, "signs or amplitude")
    errors = []
    for name, sign in g.SIGNS.items():
        side = sides[name]
        require(digest_obj(g.high.scaled(t, 1+sign*dx)) == side["profile_sha256"],
                "transferred law changed")
        for label in g.LABELS:
            row = side["rows"][label]
            z = g.validate(row, key, label, 1.)
            require(abs(z-baseline[label]) < .01 and ("repeat" in row) == repeat,
                    "local mode drift or wrong contour coverage")
            if repeat:
                y = complex(*row["repeat"]["hz"])
                errors.append([abs(z.real-y.real), abs(math.log(y.imag/z.imag))])
    x = g.compare(sides, key)
    require(x == trial["comparison"], "derived comparison changed")
    if repeat:
        y = g.compare(sides, key, repeat=True)
        require(y == trial["repeat"] and y["agrees"] == x["agrees"]
                and abs(y["g5"]-x["g5"]) < 1e-7, "unstable classification")
    else:
        require(trial["repeat"] is None, "unexpected contour result")
    return x, errors


def verify_fits(directory):
    doc = read_json(directory/"variants.json")
    require(doc["inputs"]["model"] == common.inputs(directory, "ABC")
            and doc["inputs"]["script"] == digest(variants.__file__)
            and doc["inputs"]["shared"] == digest(common.__file__)
            and doc["status"] == "LINEARIZED_ONLY", "ablation provenance")
    bounds = {}
    laws = {"original": g.old_law()}
    for stars in common.SETS:
        require(doc["inputs"]["fits"][stars] == digest(directory/f"fit_{stars}.json"),
                "fit fingerprint")
        u = common.direction(directory, stars)
        if stars in SHARED:
            laws[stars] = u
        cases = variants.analyze(directory, stars, doc["results"][stars])
        bounds[stars] = {}
        for policy in common.POLICIES:
            values = {k: row[policy]["lower"] for k, row in cases.items()}
            best = max(v for k, v in values.items() if k.startswith("+"))
            require(abs(values["+"*len(stars)]-best) < 1e-9, "another sign sector wins")
            bounds[stars][policy] = values
    for policy in common.POLICIES:
        x = {k: v[policy]["+"*len(k)] for k, v in bounds.items()}
        require(x["ABC"] <= x["AB"]+1e-9 and x["AB"] <= min(x[k] for k in "AB")+1e-9,
                "star nesting")
    return bounds, laws


def check_shared(directory, key, mesh, info):
    replay = read_json(directory/f"shared_{key}_{mesh}.json")
    expect = dict(model=g.identity(common.__file__),
                  calibration={s: digest(directory/f"fit_{s}.json") for s in SHARED},
                  reference=digest(directory/f"{key}_{mesh}.json"))
    require(replay["inputs"] == expect and replay["info"] == info
            and replay["policy"] == "reserve" and set(replay["trials"]) == set(SHARED),
            "wrong replay")
    return replay["trials"]


def check_direct(directory, key, t, phi, info, laws, base, trials):
    data = read_json(directory/f"direct_{key}.json")
    name = "AB" if key == "C" else "original"
    prefix = "shared_" if key == "C" else ""
    require(data["info"] == info and data["inputs"] == dict(
            model=g.identity(direct.__file__), replay=digest(directory/f"{prefix}{key}_fine.json"),
            direction=digest(directory/"fit_AB.json") if key == "C" else "archived"),
            "wrong direct control")
    result, errors = check_trial(data["trial"], key, t, phi, laws[name], base, True)
    checks = direct.check(data["trial"], trials[name], key)
    require(checks == data["sensitivity"] and not result["agrees"], "direct control")
    return checks, errors


def audit(directory):
    before = identity(directory)
    bounds, laws = verify_fits(directory)
    errors, overlaps, fresh, results = [], [], {}, {}
    for key in g.STARS:
        records, material = {}, {}
        for mesh, (points, j) in g.MESH.items():
            raw = common.read_case(directory, key, mesh)
            if points not in material:
                bg, t, phi, star, info = g.material(key, mesh)
                material[points] = t, phi, info, g.Model(bg, t, 4096).budget@phi
            t, phi, check, p = material[points]
            info = raw["info"]
            require(info["controls"] == dict(g.ss._CONTROLS[j], chart="V")
                    and info["active"] == {"A": 16, "B": 14, "C": 15}[key]
                    and (info == check if mesh != "ray" else
                         all(info[k] == check[k] for k in
                             ("profile_sha256", "matrix_sha256", "inputs", "central_density_fm3"))),
                    "wrong material, geometry or resolution")
            projection = common.projection(directory, key, mesh)
            require(np.allclose(p, projection["budget"], rtol=0, atol=1e-14), "budget drift")
            if key == "A":
                i = { "ray": 1, "design": 2, "fine": 3 }[mesh]
                branches = read_json(g.high.PRIOR)["levels"][i]["branches"]
                more = read_json(g.PARENT/"high.json")["levels"][i]["modes"]
                branches.update({k: m["baseline"] for k, m in more.items()})
                base = {k: g.validate(branches[k][-1], key, k, 1.) for k in g.LABELS}
            else:
                base = {}
                for label in g.LABELS:
                    y, own, other = check_mode(key, label, raw["modes"][label])
                    base[label] = y
                    overlaps.append([own, other])
            trials = dict(original=raw["trial"], **check_shared(directory, key, mesh, info))
            records[mesh] = {}
            for name, trial in trials.items():
                u = laws[name]
                repeat = (key == "A" if name == "original" else mesh == "ray")
                row, residuals = check_trial(trial, key, t, phi, u, base, repeat)
                errors.extend(residuals)
                budget = float(.1*p@u)
                expected = key == "A" if name == "original" else key in name
                require(row["agrees"] == expected, "lower-mode classification changed")
                if expected:
                    require(abs(budget) < g.LIMIT and row["g5"] > 1e-4,
                            "moment or fifth-mode contrast")
                difference = [float(max(abs(np.asarray(row["log_"+q])
                                            -.1*np.asarray(projection[q])@u)))
                              for q in ("frequency", "decay")]
                require(difference[0] < 1e-10 and difference[1] < 1e-6, "tangent drift")
                records[mesh][name] = dict(**row, budget=budget, tangent_error=difference)
            if mesh == "fine" and key != "A":
                fresh[key], residuals = check_direct(directory, key, t, phi, info, laws, base, trials)
                errors.extend(residuals)
            print(key, mesh, "verified", flush=True)
        for name in laws:
            x, y, z = [records[mesh][name]["g5"] for mesh in ("design", "fine", "ray")]
            require(abs(y-x)+abs(z-x) < .01*abs(y), "unstable contrast")
        results[key] = records
    require(before == identity(directory) and len(errors) == 110, "source or repeat coverage")
    return dict(schema="ns_cowling.gr_family_audit.v1", inputs=before, bounds=bounds,
                results=results, contour_poles=len(errors), contour_max=np.max(errors, axis=0).tolist(),
                fresh=fresh, min_overlap=min(x[0] for x in overlaps),
                max_competing_overlap=max(x[1] for x in overlaps),
                status="LOCAL_THREE_STAR_TEST", completeness="NOT_CERTIFIED")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    publish(args.output, lambda: audit(args.directory))
