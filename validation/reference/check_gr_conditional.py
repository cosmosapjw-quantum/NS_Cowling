"""Freeze a GR design once. Re-solve all five poles with the original solver."""
import argparse
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, digest_obj, read_json
from validation.reference import check_high_gr as high, check_gr_tangent as tangent
from validation.reference import conditional_decay as lp
from validation.reference.kernel_experiment import require

DESIGN = "12"
TRIALS = {"design": .05, "half": .025, "probe": .05}
CASES = {2: ("design", "half", "probe"), 1: ("design",), 3: ("design",)}


def identity(directory):
    signed = directory/"high.json"
    jets = directory/"tangent.json"
    require(read_json(signed)["inputs"] == high.identity()
            and read_json(jets)["inputs"] == tangent.identity(signed), "different inputs")
    return dict(tangent=digest(jets), scripts={Path(f).name: digest(f)
                for f in (__file__, lp.__file__)})


def design(primary):
    return {k: dict(full=lp.bound(p), three=lp.bound(p, lower=3),
                    decay_only=lp.bound(p, frequency=False)) for k, p in primary.items()}


def vector(name, u):
    if name == "probe":
        # Independent of the fit. Exercise a common change including the centre
        # and an alternating component which has support in every shell.
        return .4, .6*(-1.)**np.arange(len(u))
    return 0., np.asarray(u)


def replay(index, u):
    _, table, n, star, controls = high.background(index)
    phi = tangent.basis(n, len(u))
    out = {}
    for name in CASES[index]:
        common, shape = vector(name, u)
        offset = TRIALS[name]*(common+phi@shape)
        require(np.max(abs(offset)) <= .05000000001, "profile amplitude")
        pair = {}
        for key, sign in (("minus", -1), ("plus", 1)):
            profile = high.scaled(table, 1+sign*offset)
            disk = high.gr.JoinedDisk(star, profile, controls)
            rows = {k: high.sample(disk, k, 1.) for k in high.LABELS}
            pair[key] = dict(profile_sha256=digest_obj(profile), rows=rows)
            print(index, name, key, [r["omega_imag_rad_s"] for r in rows.values()], flush=True)
        out[name] = dict(amplitude=TRIALS[name], **pair)
    return dict(index=index, trials=out)


def generate(directory):
    before = identity(directory)
    jets = read_json(directory/"tangent.json")
    require([r["index"] for r in jets["levels"]] == list(CASES)
            and jets["labels"] == list(high.LABELS), "calibration mismatch")
    certificates = design(jets["levels"][0]["projections"])
    u = certificates[DESIGN]["full"]["u"]
    print("direction", u, "target", certificates[DESIGN]["full"]["maximum"], flush=True)
    levels = [replay(index, u) for index in CASES]
    require(before == identity(directory), "source drift")
    return dict(schema="ns_cowling.gr_conditional.v1", seed=None, inputs=before,
                certificates=certificates, selected_shells=int(DESIGN), levels=levels)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    high.study.publish(args.directory/"pairs.json", lambda: generate(args.directory))
