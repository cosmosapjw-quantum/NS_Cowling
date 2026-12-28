"""Resolution and basis stress tests, including a second fixed finite pair."""
import argparse
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, digest_obj, read_json
from validation.reference import check_gr_conditional as pair
from validation.reference import check_high_gr as high, check_gr_tangent as tangent
from validation.reference import conditional_decay as lp
from validation.reference.kernel_experiment import require

COUNT = "16"


def replay(index, u):
    _, table, n, star, controls = high.background(index)
    offset = .05*(tangent.basis(n, len(u))@u)
    require(np.max(abs(offset)) <= .05000000001, "profile amplitude")
    trial = dict(amplitude=.05)
    for key, sign in (("minus", -1), ("plus", 1)):
        profile = high.scaled(table, 1+sign*offset)
        disk = high.gr.JoinedDisk(star, profile, controls)
        rows = {k: high.sample(disk, k, 1.) for k in high.LABELS}
        trial[key] = dict(profile_sha256=digest_obj(profile), rows=rows)
        print(index, key, [r["omega_imag_rad_s"] for r in rows.values()], flush=True)
    return dict(index=index, trials=dict(design=trial))


def identity(directory):
    return dict(parent=pair.identity(directory), script=digest(__file__))


def generate(directory):
    before = identity(directory)
    jets = read_json(directory/"tangent.json")
    primary = jets["levels"][0]["projections"][COUNT]
    witness = lp.bound(primary)
    u = np.asarray(witness["u"])
    levels = [replay(i, u) for i in (2, 1, 3)]
    coarse = tangent.level(0, read_json(directory/"high.json"))
    require(before == identity(directory), "source drift")
    return dict(schema="ns_cowling.gr_refinement.v1", seed=None, inputs=before,
                selected_shells=int(COUNT), witness=witness, levels=levels, coarse=coarse)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    high.study.publish(args.directory/"refinement.json", lambda: generate(args.directory))
