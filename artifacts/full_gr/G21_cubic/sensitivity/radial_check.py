"""Vary radial degree and build a new test space at each physical or diagnostic operator."""

import argparse
import json
from pathlib import Path

from hybrid_dual import ProjectedPencil, make_background


def check(seed_path):
    seed = json.loads(seed_path.read_text())
    m = seed["m"]
    bg = make_background(0.165, 1)
    rows = []
    for alpha in [0, 1]:
        k = next(r["kappa"] for r in seed["rows"] if r["alpha"] == alpha and r["pairs"] == 14)
        for n, offset in ((14, -0.002), (16, 0.002), (18, -0.002)):
            p = ProjectedPencil(bg, m, "polar", 14, n, k + offset, linearization=alpha)
            r, _ = p.select(alpha, k, width=0.002)
            rows.append(
                dict(
                    m=m,
                    alpha=alpha,
                    n=n,
                    test_shift=k + offset,
                    kappa=r[0],
                    offgrid=r[2],
                    test_space_at_alpha=alpha,
                )
            )
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("seed", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    a.output.write_text(json.dumps(check(a.seed), indent=2) + "\n")
