"""Reproduce the three-mode work kernels, sensitivity and inverse test."""
import argparse
import fcntl
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, write_json
from compose_modes.cowling_cli import _runtime
from validation.reference.kernel_experiment import (
    AMPLITUDE, BANDS, EDGES, LABELS, comparison, fingerprints, require,
)


def identity():
    return dict(scripts={**fingerprints(), Path(__file__).name: digest(__file__)},
                runtime=_runtime())


def generate():
    before = identity()
    primary, v = comparison("fine")
    require(abs(primary["budget_projection"]) < 1e-13
            and primary["pair"]["max_difference_hz"] < 1e-8, "calibrated pair")
    tests = dict(fine=primary)
    for name, key, cells, match in (("integration", "fine", 8192, .53),
                                    ("material", "finer", None, .68),
                                    ("other_star", "transfer", None, .68)):
        tests[name], _ = comparison(key, v, cells, match)
    for name, case in tests.items():
        require(case["fixed_budget"]["contrast"] > .05
                and case["fixed_budget"]["contrast_defect"] < 2e-6, "ramp comparison")
        if name != "other_star":
            require(abs(case["fixed_budget"]["contrast"]
                        -primary["fixed_budget"]["contrast"]) < .0001, "contrast drift")
    require(before == identity(), "source drift")
    return dict(schema="ns_cowling.modal_kernel.v1", seed=None, **before,
                status="LOCAL_COWLING_COMPARISON", ell=2, m=0, labels=list(LABELS),
                band_upper_fm3=BANDS[1:], edges_fm3=EDGES.tolist(), norm=AMPLITUDE,
                coefficients=v.tolist(), cases=tests)


def publish(path, generate_report):
    """One writer per output. Never overwrite an earlier experiment."""
    if not path.parent.is_dir():
        raise ValueError("choose an existing private output directory")
    with (path.parent/("."+path.name+".lock")).open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if path.exists() or path.is_symlink():
            raise FileExistsError(path)
        with np.errstate(over="raise", divide="raise", invalid="raise"):
            report = generate_report()
        write_json(path, report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    publish(parser.parse_args().output, generate)
