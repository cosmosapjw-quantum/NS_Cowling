"""Retest the two failed transfers using fresh geometry on both sides."""
import argparse
import math
from pathlib import Path

from compose_cowling._run_io import digest, read_json
from validation.reference import gr_family as g, check_shared_law as common
from validation.reference.kernel_experiment import require
from validation.reference.check_modal_kernel import publish


def check(direct, cached, key):
    df, dg = [], []
    for name in g.SIGNS:
        lhs, rhs = [trial["sides"][name] for trial in (direct, cached)]
        require(lhs["profile_sha256"] == rhs["profile_sha256"], "different profile")
        for label in g.LABELS:
            a = complex(*lhs["rows"][label]["repeat"]["hz"])
            b = g.validate(rhs["rows"][label], key, label, 1.)
            df.append(abs(a.real-b.real))
            dg.append(abs(math.log(a.imag/b.imag)))
    require(max(df) < 1e-8 and max(dg) < 1e-7, "geometry or contour mismatch")
    return dict(max_frequency_hz=max(df), max_log_decay=max(dg))


def generate(directory, key):
    shared = key == "C"
    path = directory/(("shared_" if shared else "")+key+"_fine.json")

    def identity():
        return dict(model=g.identity(__file__), replay=digest(path),
                    direction=digest(directory/"fit_AB.json") if shared else "archived")
    before = identity()
    record = read_json(path)
    _, t, phi, star, info = g.material(key, "fine")
    require(info == record["info"], "material drift")
    trial = record["trials"]["AB"] if shared else record["trial"]
    u = common.direction(directory, "AB") if shared else g.old_law()
    direct = g.run_pair(key, t, phi, star, info, u, repeat=True)
    result = check(direct, trial, key)
    require(before == identity(), "source drift")
    return dict(schema="ns_cowling.gr_direct.v1", seed=None, inputs=before,
                info=info, trial=direct, sensitivity=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("key", choices=("B", "C"))
    args = parser.parse_args()
    publish(args.directory/f"direct_{args.key}.json", lambda: generate(args.directory, args.key))
