"""Check localized adjoint kernels against paired local equation modifications."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import comb
from hybrid_dual import ProjectedPencil, make_background


def localized(matrix, blocks, x, target_l, j):
    localized_d = np.zeros_like(matrix)
    for ell, rows in blocks:
        if ell == target_l:
            w = comb(4, j) * x**j * (1 - x) ** (4 - j)
            localized_d[rows] = matrix[rows] * w[:, None]
    return localized_d


def check():
    bg = make_background(0.165, 1)
    data = []
    for m, seed in [(2, 0.42265), (3, 0.33790)]:
        p = ProjectedPencil(bg, m, "axial", 7, 15, seed + 0.0075)
        raw, _ = p.select(0, seed, width=0.002)
        _, predicted = p.dual(raw)
        dv = p.dv.copy()
        po, oa, ob, od, orb = p.off
        for ell, j in [(m + 1, 0), (m + 1, 2), (m + 1, 4), (m + 3, 2)]:
            p.dv = localized(dv, p.rows, p.x, ell, j)
            p.d = p.U.T @ p.dv
            p.off = (po, oa, ob, localized(od, orb, po.x, ell, j), orb)
            step = 0.01
            roots = [p.select(a, raw[0], raw[1], width=0.002)[0][0] for a in (-step, step)]
            slope = (roots[1] - roots[0]) / (2 * step)
            data.append(
                dict(
                    m=m,
                    l=ell,
                    bernstein_index=j,
                    step=step,
                    k_minus_plus=roots,
                    adjoint=predicted[str(ell)][j],
                    centered=slope,
                )
            )
    return data


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("output", type=Path)
    p = arg.parse_args()
    p.output.write_text(json.dumps(check(), indent=2, allow_nan=False) + "\n")
