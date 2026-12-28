"""Independent pressure propagation of the two unused modes of both stars in the pair."""
import argparse
import math
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, read_json
from validation.reference import check_modal_kernel as study, check_kernel_holdout, matrix_pressure
from validation.reference.kernel_experiment import bumps, load_star, require


def check(cowling, holdout):
    def identity():
        return dict(cowling_sha256=digest(cowling), holdout_sha256=digest(holdout),
                    script=digest(__file__), pressure_script=digest(matrix_pressure.__file__),
                    model=study.identity())
    before = identity()
    reference, unused = read_json(cowling), read_json(holdout)
    require(unused["cowling_sha256"] == before["cowling_sha256"]
            and unused["model"] == before["model"]
            and unused["script"] == digest(check_kernel_holdout.__file__)
            and unused["status"] == "LOCAL_SIGNED_COMPARISON", "incompatible pair")
    bg, table, meta, ref = load_star("fine")
    level = unused["levels"][0]
    require(level["profile_sha256"] == ref["profile_sha256"], "wrong response")
    delta = bumps(np.r_[0., meta["density_grid_fm3"]])@reference["coefficients"]
    modes = {}
    for label in ("g4", "g5"):
        record = level["modes"][label]
        trials = {}
        for sign, key in ((-1, "minus"), (1, "plus")):
            profile = np.asarray(table).copy()
            profile[:, 3:] *= (1+sign*delta)[:, None]
            z = complex(*record[key]["hz"])
            p = matrix_pressure.pressure_root(bg, z, profile, interpolation="measure")
            require(abs(p-z) < 2e-5 and p.imag < 0 and abs(p.imag/z.imag-1) < 1e-5,
                    "pressure mismatch")
            trials[key] = dict(hz=[p.real, p.imag], difference_hz=abs(p-z))
        log = math.log(trials["plus"]["hz"][1]/trials["minus"]["hz"][1])
        error = abs(log-record["pair"]["log_decay"])
        print(label, log, error, trials, flush=True)
        require(error < 1e-6, "differential pressure mismatch")
        modes[label] = dict(roots=trials, log_decay=log, log_decay_defect=error)
    require(before == identity(), "source drift")
    return dict(schema="ns_cowling.pressure_pair.v1", status="LOCAL_PRESSURE_CHECKED",
                ell=2, m=0, seed=None, samples=32769, match=.44, rtol=2e-11,
                modes=modes, **before)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cowling", type=Path)
    parser.add_argument("holdout", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    study.publish(args.output, lambda: check(args.cowling, args.holdout))
