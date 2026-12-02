"""Angular-cutoff check at C=.165 with a physical profile overlap and omitted rows."""

import argparse
import json
from pathlib import Path

import numpy as np

from hybrid_dual import ProjectedPencil, assemble, grid, make_background, sample_background


def component_fields(p, c):
    v = p.V @ c[-1]
    return {f: p.F[f] @ v[p.p.sl[f]] for f in p.F}


def track_dot(first, other, d):
    total = 0.0
    for kind, l in sorted(first.keys() & other.keys()):
        weight = d["e2l"] if kind == "W" else l * (l + 1)
        total += np.trapezoid(
            weight * d["H"] * np.exp(d["la"] - d["phi"]) * first[kind, l] * other[kind, l]
        )
    return total


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("seed_file", type=Path)
    arg.add_argument("output", type=Path)
    args = arg.parse_args()
    seed = json.loads(args.seed_file.read_text())
    m, index, parity = seed["m"], seed["polytropic_index"], seed["parity"]
    k0 = seed["branches"][0][-1]["kappa"]
    bg = make_background(0.165, index)
    histories = []
    for alpha in [0, 1]:
        last = k0 if alpha == 0 else seed["branches"][0][-1]["kappa_alpha1"]
        previous = None
        # Fixed radial degree 16 during the final angular comparison.
        for pairs, n in [
            (7, 15),
            (8, 16),
            (9, 16),
            (10, 16),
            (11, 16),
            (12, 16),
            (13, 16),
            (14, 16),
        ]:
            p = ProjectedPencil(bg, m, parity, pairs, n, last + 0.006)
            cand = [c for c in p.candidates(alpha, last - 0.018, last + 0.018) if c[2] < 0.002]
            d = sample_background(bg, p.xp)

            def overlap(c):
                now = component_fields(p, c)
                return abs(track_dot(previous, now, d)) / np.sqrt(
                    track_dot(now, now, d) * track_dot(previous, previous, d)
                )

            if previous is None:
                c = min(cand, key=lambda w: abs(w[0] - last))
                ol = None
            else:
                c = max(cand, key=overlap)
                ol = overlap(c)
            now = component_fields(p, c)
            unit = max(max(abs(v)) for v in now.values())
            xp = grid(2 * n + 5, 0.37)
            tail, ac, bc, dc, names = assemble(bg, m, parity, pairs + 1, n, xp)
            vec = np.zeros(tail.cols)
            old = p.V @ c[-1]
            for f in p.p.fields:
                vec[tail.sl[f]] = old[p.p.sl[f]]
            res = abs((ac + alpha * dc - c[0] * bc) @ vec) / unit
            labels = np.array(tail.assemble()[2])
            newls = {tail.ax[-1], tail.pol[-1]}
            mask = [int(label.split(":")[1]) in newls for label in labels]
            histories.append(
                dict(
                    pairs=pairs,
                    n=n,
                    alpha=alpha,
                    kappa=c[0],
                    offgrid=c[2],
                    tail=float(np.max(res[mask])),
                    overlap=ol,
                    adjacent_candidate_kappas=[r[0] for r in cand],
                )
            )
            last = c[0]
            previous = now
    args.output.write_text(
        json.dumps(dict(m=m, parity=parity, index=index, rows=histories), indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
