"""Track the secondary branch on three independent equilibrium grids."""
import argparse
import json
from pathlib import Path
import numpy as np

from compose_modes.background_adapters import EquilibriumAdapter
from matched_branches import HERE, references, template
from inertial_ritz import calc, points
from spin_sequence import RATIOS


def main(packets):
    index = json.loads((HERE.parent / "equilibria/index.json").read_text())
    rows = []
    fits = []
    for compactness in (150, 165):
        zero = EquilibriumAdapter.load(packets / f"C{compactness}_N401_q1000000.json",
                                       interpolation="parity_even")
        pencil, modes, _ = references(zero.hc)
        k0, eigenfunction = modes[0]
        for grid, degree, quadrature in [(101, 4, 32), (201, 4, 32), (401, 4, 32), (401, 6, 44)]:
            batch = []
            for ratio in RATIOS:
                name = f"C{compactness}_N{grid}_q{ratio:06d}"
                item = next((r for r in index if r["model"] == name), None)
                if not item or item["eta"] <= 0:
                    continue
                pt = points(packets / (name + ".json"), quadrature)
                profile = template(zero, pt, pencil, eigenfunction, 1)
                top = calc(pt, degree, True, template_fields=profile)["candidates"][:2]
                rows.append(dict(model=name, eta=item["eta"], C=compactness/1000, grid=grid,
                                 degree=degree, quadrature=quadrature, leading_k=k0, top=top))
                batch.append(rows[-1])
            for eta_limit in (.003, .009, .018, .04):
                selected = [r for r in batch if r["eta"] < eta_limit]
                spins = [r["eta"] for r in selected]
                frequencies = [r["top"][0]["kappa"] for r in selected]
                for order in (1, 2):
                    if len(selected) > order:
                        coefficients = np.polynomial.polynomial.polyfit(spins, frequencies, order)
                        fits.append(dict(C=compactness/1000, grid=grid, degree=degree,
                                         eta_limit=eta_limit, order=order, n=len(selected),
                                         coefficients=coefficients.tolist()))
    result = dict(family="secondary", rows=rows, fits=fits)
    (HERE / "branch_mesh.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("packets", type=Path)
    main(parser.parse_args().packets)
