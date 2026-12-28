"""Repeat selected pole extractions using 32 samples on each original contour."""
import argparse
import math
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, digest_obj, read_json
from validation.reference import check_high_gr as high, check_gr_refinement as extra
from validation.reference import check_gr_tangent as tangent
from validation.reference.kernel_experiment import require

FILES = ("pairs.json", "refinement.json")


def identity(directory):
    return dict(inputs=extra.identity(directory), script=digest(__file__),
                records={name: digest(directory/name) for name in FILES})


def repeat(star, controls, profile, rows, labels):
    """No cached matrices or previous estimates of the roots enter the contour."""
    disk = high.gr.JoinedDisk(star, profile, controls)
    disk.left.fraction = disk.right.fraction = 1.
    hz = disk.scale/math.tau
    out = {}
    for label in labels:
        r = rows[label]
        high.check_pole(r, label)
        require(0 <= r["stage_bound"] < 1 and r["fraction"] == 1., "stage checks")
        disk.cache.clear()
        disk.k0 = r["disk_center_hz"]/hz
        window = high.ss.SpectralWindow(complex(disk.k0), r["radius_hz"]/hz, 2, "polar")
        k, ratio, defect = high.ss._moment(disk.matrix, window, 32)
        f = k*hz
        old = complex(r["frequency_hz"], r["omega_imag_rad_s"]/math.tau)
        require(abs(f-old) < 1e-8 and f.imag < 0 and 0 <= ratio < 1e-4, "contour drift")
        out[label] = dict(hz=[float(f.real), float(f.imag)], rank_ratio=float(ratio),
                          defect=float(defect))
    return out


def generate(directory):
    before = identity(directory)
    original, refined = [read_json(directory/name) for name in FILES]
    require(original["inputs"] == before["inputs"]["parent"]
            and refined["inputs"] == before["inputs"], "incompatible records")
    checks = []
    for i in (3, 1, 2):
        _, table, n, star, controls = high.background(i)
        for rec in (original, refined):
            count = str(rec["selected_shells"])
            trial = next(x for x in rec["levels"] if x["index"] == i)["trials"]["design"]
            u = np.asarray(original["certificates"][count]["full"]["u"])
            dx = .05*(tangent.basis(n, len(u))@u)
            labels = high.LABELS if i == 3 or (i == 2 and count == "16") else ("g5",)
            result = {}
            for name, sign in (("minus", -1), ("plus", 1)):
                profile = high.scaled(table, 1+sign*dx)
                require(digest_obj(profile) == trial[name]["profile_sha256"], "profile drift")
                result[name] = repeat(star, controls, profile, trial[name]["rows"], labels)
                print(i, count, name, result[name]["g5"]["hz"], flush=True)
            checks.append(dict(index=i, count=count, **result))
    require(before == identity(directory), "source drift")
    return dict(schema="ns_cowling.gr_moments.v1", nodes=32, inputs=before, seed=None,
                checks=checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    high.study.publish(args.directory/"moments.json", lambda: generate(args.directory))
