"""Polar/axial parity continuation and left/right EOS-row sensitivity.

Launch at the repository root with PYTHONPATH=python_frontend and one BLAS
thread. No published relativistic frequency enters branch selection.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import eig, svd
from scipy.special import comb

from compose_modes.rotating_modes import Pencil, basis, sample_background

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "artifacts/full_gr/G23_development/g21_bridge"))
from third_harmonic import make_background
from uniform_bridge import grid


def assemble(bg, m, parity, pairs, n, x):
    # Use the same continuous Einstein and vorticity rows for either parity.
    # The two equally long towers are terminated at opposite parity.
    p = Pencil.__new__(Pencil)
    p.coeff, p.m, p.n, p.x, p.weighting = bg, m, n, x, "physical"
    polar_offset = int(parity == "axial")
    p.pol = tuple(m + polar_offset + 2 * i for i in range(pairs))
    p.ax = tuple(m + 1 - polar_offset + 2 * i for i in range(pairs))
    p.fields = tuple((k, l) for l in p.ax for k in ("U", "h")) + tuple(
        (k, l) for l in p.pol for k in ("W", "V")
    )
    p.sl = {f: slice(i * n, (i + 1) * n) for i, f in enumerate(p.fields)}
    p.cols = len(p.fields) * n
    p.samples = sample_background(bg, x)
    p.basis = {f: basis(x, n, f[1], f[0]) for f in p.fields}
    A, minusB, labels, scales = p.assemble()
    D = np.zeros_like(A)
    row_blocks = []
    for l in p.pol:
        rows = np.flatnonzero(np.array(labels) == f"continuity:{l}")
        weight = x * p.samples["H"] * p.samples["g"] / np.max(p.samples["H"]) / scales[rows]
        D[rows, p.sl["W", l]] = weight[:, None] * p.basis["W", l][0]
        row_blocks.append((l, rows))
    return p, A, -minusB, D, row_blocks


class ProjectedPencil:
    def __init__(self, bg, m, parity, pairs, n, center, linearization=0):
        self.x = grid(3 * n, 0.5)
        self.p, A, B, D, self.rows = assemble(bg, m, parity, pairs, n, self.x)
        self.off = assemble(bg, m, parity, pairs, n, grid(2 * n + 5, 0.37))
        # Freeze trial and test spaces for all alpha at a given background.
        cs = np.maximum(np.linalg.norm(A, axis=0), np.linalg.norm(B, axis=0))
        u, s, vh = svd((A + linearization * D - center * B) / cs, full_matrices=False)
        keep = s > 5e-13 * s[0]
        self.U = u[:, keep]
        self.V = vh[keep].T / cs[:, None]
        self.av, self.bv, self.dv = (a @ self.V for a in (A, B, D))
        self.a, self.b, self.d = (self.U.T @ av for av in (self.av, self.bv, self.dv))
        self.xp = np.linspace(0.005, 1.0, 101)
        self.F = {f: basis(self.xp, n, f[1], f[0])[0] for f in self.p.fields if f[0] != "h"}

    def candidates(self, alpha, lo, hi):
        val, left, right = eig(self.a + alpha * self.d, self.b, left=True, right=True)
        pool = []
        for i in np.flatnonzero(
            np.isfinite(val) & (np.abs(val.imag) < 1e-8) & (val.real > lo) & (val.real < hi)
        ):
            v = right[:, i].real
            full = self.V @ v
            pieces = [self.F[f] @ full[self.p.sl[f]] for f in self.F]
            amplitude = max(np.max(abs(x)) for x in pieces)
            shape = np.concatenate(pieces)
            po, a, b, d, _ = self.off
            err = (a + alpha * d - val[i].real * b) @ full
            pool.append(
                (
                    val[i].real,
                    shape / np.linalg.norm(shape),
                    max(abs(err)) / amplitude,
                    left[:, i].real,
                    v,
                )
            )
        return pool

    def select(self, alpha, seed, profile=None, width=0.02):
        candidates = self.candidates(alpha, seed - width, seed + width)
        usable = [v for v in candidates if v[2] < 0.015]
        if not usable:
            raise ValueError(f"No accurate root near {seed}: {[(c[0],c[2]) for c in candidates]}")
        if profile is None:
            row = min(usable, key=lambda c: abs(c[0] - seed))
            overlap = None
        else:
            row = max(usable, key=lambda c: abs(c[1] @ profile))
            overlap = float(abs(row[1] @ profile))
            if overlap < 0.8:
                raise ValueError(f"Lost profile overlap: {overlap}")
        return row, overlap

    def dual(self, root):
        _, _, _, left, right = root
        bnorm = left @ self.b @ right
        full_left = self.U @ left
        pointwise = full_left * (self.dv @ right) / bnorm
        weights = np.array([comb(4, j) * self.x**j * (1 - self.x) ** (4 - j) for j in range(5)])
        response = {str(l): list(weights @ pointwise[rows]) for l, rows in self.rows}
        return float(left @ self.d @ right / bnorm), response


def continuation(m, parity, pairs, n, index, include_dual):
    # Newtonian frequencies from LFA, Table IV. For the sectoral axial mode use
    # the universal Newtonian r-mode value; no finite-C targets used below.
    root_seeds = {
        (2, "polar"): [1.2319, 1.1000],
        (3, "polar"): [1.0532, 0.9049],
        (2, "axial"): [0.4669, 0.5173],
        (3, "axial"): [0.3779, 0.4126],
    }
    seeds = [root_seeds[m, parity][index]]
    if parity == "axial":
        seeds.append(2 / (m + 1))
    histories = [[] for _ in seeds]
    fields = [None] * len(seeds)
    steps = [0.001, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.139, 0.15, 0.165]
    for C in steps:
        bg = make_background(C, index)
        for j, history in enumerate(histories):
            seed = seeds[j]
            if history:
                seed = history[-1]["kappa"]
            if len(history) >= 2:
                r1, r2 = history[-2:]
                seed += (C - r2["C"]) * (r2["kappa"] - r1["kappa"]) / (r2["C"] - r1["C"])
            p = ProjectedPencil(bg, m, parity, pairs, n, seed + 0.0075)
            row, overlap = p.select(0, seed, fields[j], width=0.035)
            result = dict(C=C, kappa=row[0], offgrid=row[2], overlap=overlap)
            fields[j] = row[1]
            if C in (0.15, 0.165):
                derivative, kernel = p.dual(row)
                end, _ = p.select(1, row[0], row[1], 0.01)
                result.update(
                    dk_dalpha=derivative,
                    kappa_alpha1=end[0],
                    alpha1_offgrid=end[2],
                    alpha1_overlap=abs(row[1] @ end[1]),
                )
                if include_dual:
                    h = 0.005
                    close = [p.select(t, row[0], row[1], 0.002)[0][0] for t in (-h, h)]
                    mid, _ = p.select(0.5, row[0], row[1], 0.01)
                    dmid, _ = p.dual(mid)
                    dend, _ = p.dual(end)
                    result.update(
                        bernstein_harmonic_sensitivity=kernel,
                        centered_dk=(close[1] - close[0]) / (2 * h),
                        simpson_shift=(derivative + 4 * dmid + dend) / 6,
                    )
            history.append(result)
    return dict(m=m, parity=parity, pairs=pairs, n=n, polytropic_index=index, branches=histories)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--pairs", type=int, default=5)
    parser.add_argument("--degree-count", type=int, default=11)
    parser.add_argument("--index", type=int, choices=(0, 1), default=1)
    parser.add_argument("--m", type=int, choices=(2, 3), default=2)
    parser.add_argument("--parity", choices=("polar", "axial"), default="polar")
    parser.add_argument("--dual", action="store_true")
    a = parser.parse_args()
    result = continuation(a.m, a.parity, a.pairs, a.degree_count, a.index, a.dual)
    a.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
