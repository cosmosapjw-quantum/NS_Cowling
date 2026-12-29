"""Disentangle the role of frequency, decay and the sign of the fifth-mode response."""
import argparse
from itertools import product
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, read_json
from validation.reference import check_shared_law as common, shared_law as lp
from validation.reference.check_modal_kernel import publish
from validation.reference.kernel_experiment import require


def cases(blocks):
    e, b, t = blocks
    # Per star the stacked block consists of 4 real and 4 decay rows,
    # one refined budget row, then 4 real and 4 decay rows on that grid.
    rows = b.reshape(len(e), 17, -1)
    for name, keep in (("budget", [8]), ("frequency", [0, 1, 2, 3, 8, 9, 10, 11, 12]),
                       ("decay", [4, 5, 6, 7, 8, 13, 14, 15, 16])):
        yield name, (e, rows[:, keep].reshape(-1, b.shape[1]), t)
    # A global sign flip is immaterial. Require consistent signs across grids.
    for rest in product((1, -1), repeat=len(e)-1):
        signs = (1, *rest)
        label = "".join("+" if x == 1 else "-" for x in signs)
        yield label, (e, b, np.repeat(signs, 2)[:, None]*t)


def analyze(directory, stars, stored=None):
    blocks = lp.system([[common.projection(directory, k, m) for m in common.GRIDS]
                        for k in stars])
    out = {}
    for label, system in cases(blocks):
        results = {}
        for policy, limit in common.POLICIES.items():
            w = lp.solve(system, limit) if stored is None else stored[label][policy]
            lp.verify(system, limit, w)
            results[policy] = w
        out[label] = results
    require(stored is None or set(stored) == set(out), "missing configurations")
    for policy in common.POLICIES:
        joint = out["+"*len(stars)][policy]["lower"]
        upper = [out[k][policy]["upper"] for k in ("budget", "frequency", "decay")]
        require(joint <= min(upper)+1e-9, "constraint nesting")
        parent = read_json(directory/f"fit_{stars}.json")["witnesses"][policy]
        require(abs(parent["lower"]-joint) < 1e-9, "fit and ablation disagree")
    return out


def generate(directory):
    def identity():
        return dict(model=common.inputs(directory, "ABC"), script=digest(__file__),
                    shared=digest(common.__file__),
                    fits={s: digest(directory/f"fit_{s}.json") for s in common.SETS})
    before = identity()
    results = {s: analyze(directory, s) for s in common.SETS}
    require(before == identity(), "source drift")
    return dict(schema="ns_cowling.shared_constraints.v1", inputs=before,
                status="LINEARIZED_ONLY", seed=None, results=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    publish(args.directory/"variants.json", lambda: generate(args.directory))
