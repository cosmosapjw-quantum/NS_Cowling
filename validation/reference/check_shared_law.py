"""Fit a common direction on two grids and replay it on each selected star."""
import argparse
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, read_json
from validation.reference import check_gr_transfer as transfer, gr_family as g, shared_law as lp
from validation.reference.check_modal_kernel import publish
from validation.reference.kernel_experiment import require

POLICIES = {"nominal": g.LIMIT, "reserve": g.LIMIT/2}
SETS = ("A", "B", "C", "AB", "ABC")
GRIDS = ("design", "fine")


def read_case(directory, key, mesh):
    path = directory/f"{key}_{mesh}.json"
    record = read_json(path)
    require(record["info"]["star"] == key and record["info"]["mesh"] == mesh
            and record["inputs"] == g.identity(transfer.__file__), "wrong star or input")
    return record


def projection(directory, key, mesh):
    if key == "A":
        index = {"design": 2, "fine": 3, "ray": 1}[mesh]
        data = read_json(g.PARENT/"tangent.json")
        row, = [q for q in data["levels"] if q["index"] == index]
        return row["projections"]["16"]
    return read_case(directory, key, mesh)["projection"]


def inputs(directory, stars):
    return dict(model=g.identity(__file__), lp=digest(lp.__file__),
                transfer=digest(transfer.__file__),
                records={k+"_"+m: digest(directory/f"{k}_{m}.json")
                         for k in stars if k != "A" for m in GRIDS})


def fit(directory, stars):
    before = inputs(directory, stars)
    blocks = lp.system([[projection(directory, k, m) for m in GRIDS] for k in stars])
    witnesses = {name: lp.solve(blocks, limit) for name, limit in POLICIES.items()}
    require(before == inputs(directory, stars), "fit source drift")
    return dict(schema="ns_cowling.shared_law.v1", seed=None, inputs=before, stars=stars,
                amplitude=.05, labels=list(g.LABELS), witnesses=witnesses)


def direction(directory, stars):
    rec = read_json(directory/f"fit_{stars}.json")
    require(rec["inputs"] == inputs(directory, stars) and rec["stars"] == stars
            and rec["amplitude"] == .05 and rec["labels"] == list(g.LABELS), "fit identity")
    blocks = lp.system([[projection(directory, k, m) for m in GRIDS] for k in stars])
    for name, limit in POLICIES.items():
        lp.verify(blocks, limit, rec["witnesses"][name])
    return np.asarray(rec["witnesses"]["reserve"]["u"])


def replay(directory, key, mesh):
    def identity():
        return dict(model=g.identity(__file__), calibration={s: digest(directory/f"fit_{s}.json")
                    for s in ("AB", "ABC")}, reference=digest(directory/f"{key}_{mesh}.json"))
    before = identity()
    _, t, phi, star, info = g.material(key, mesh)
    ref = read_case(directory, key, mesh)
    require(info == ref["info"], "material drift")
    trials = {}
    # On the alternate integration use fresh grids and a separate 32-node check.
    # Elsewhere reuse the two fixed geometry blocks, clearing every matrix cache.
    ray = mesh == "ray"
    base = None if ray else g.adj.GradientDisk(star, t.tolist(), info["controls"])
    for stars in ("AB", "ABC"):
        u = direction(directory, stars)
        trials[stars] = g.run_pair(key, t, phi, star, info, u, geometry=base, repeat=ray)
    require(before == identity(), "replay source drift")
    return dict(schema="ns_cowling.shared_replay.v1", seed=None, inputs=before, info=info,
                policy="reserve", trials=trials)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("stars", choices=SETS)
    parser.add_argument("--mesh", choices=g.MESH)
    args = parser.parse_args()
    if args.mesh is None:
        publish(args.directory/f"fit_{args.stars}.json", lambda: fit(args.directory, args.stars))
    elif args.stars in g.STARS:
        publish(args.directory/f"shared_{args.stars}_{args.mesh}.json",
                lambda: replay(args.directory, args.stars, args.mesh))
    else:
        parser.error("replay selects exactly one star")
