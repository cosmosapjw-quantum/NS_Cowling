"""Compute the GR tangent rows before choosing any deformation."""
import argparse
from pathlib import Path

import numpy as np
import scipy

from compose_cowling._run_io import digest, read_json
from validation.reference import check_high_gr as high, gr_adjoint as adj
from validation.reference.kernel_experiment import Model, require

SHELLS = (8, 12, 16)


def basis(n, count):
    """Disjoint C1 bumps on [0.16, 0.55] in baryons per cubic fm."""
    edge = np.linspace(.16, .55, count+1)
    x = (np.asarray(n)[:, None]-edge[:-1])/np.diff(edge)
    return np.where((x > 0) & (x < 1), np.sin(np.pi*x)**2, 0.)


def identity(source):
    return dict(parent=digest(source), scripts={Path(p).name: digest(p)
                for p in (__file__, adj.__file__)}, numpy=np.__version__, scipy=scipy.__version__)


def level(index, anchor):
    bg, table, n, star, controls = high.background(index)
    budget = Model(bg, table, 4096).budget
    disk = adj.GradientDisk(star, table.tolist(), controls)
    modes, jets = {}, []
    for label in high.LABELS:
        row = high.sample(disk, label, 1.)
        previous = (anchor["levels"][index]["modes"][label]["baseline"][-1]
                    if label in high.HIGH else
                    read_json(high.PRIOR)["levels"][index]["branches"][label][-1])
        require(all(row[k] == previous[k] for k in ("frequency_hz", "omega_imag_rad_s")),
                "gradient disk and reference differ")
        omega, jet, err = disk.derivative(row)
        jets.append((jet.real/omega.real, jet.imag/omega.imag))
        modes[label] = dict(slope_drift=err, uniform=[float(v.sum()) for v in jets[-1]])
        print(index, label, modes[label], flush=True)
    arrays = np.asarray(jets)
    projections = {}
    for count in SHELLS:
        phi = basis(n, count)
        require(np.all(budget@phi > 0), "unsupported shell")
        projections[str(count)] = dict(budget=(budget@phi).tolist(),
                                       frequency=(arrays[:, 0]@phi).tolist(),
                                       decay=(arrays[:, 1]@phi).tolist())
    return dict(index=index, modes=modes, projections=projections)


def generate(source):
    before = identity(source)
    anchor = read_json(source)
    require(anchor["inputs"] == high.identity(), "different solver or input")
    levels = [level(i, anchor) for i in (2, 1, 3)]
    require(before == identity(source) and anchor["inputs"] == high.identity(), "source drift")
    return dict(schema="ns_cowling.gr_tangent.v1", inputs=before, seed=None,
                labels=list(high.LABELS), levels=levels)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("signed", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    high.study.publish(args.output, lambda: generate(args.signed))
