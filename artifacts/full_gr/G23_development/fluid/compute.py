"""Recompute the m=0 pressure-led Ritz candidates on three G22 equilibria."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular

from compose_modes.axisymmetric_fluid import axisymmetric_cowling_block
from compose_modes.background_adapters import EquilibriumAdapter, sha

# Gaertig & Kokkotas 0809.0629v1, Tables II-III (kHz converted to Hz).
# References are accessed only after eigenpair selection by kinetic character.
REFERENCE = {"BU0": [2679,1890], "BU4": [2539,1875], "BU8": [2426,1613]}


def solve(bg, degree, quadrature, step):
    block = axisymmetric_cowling_block(bg, degree, quadrature=quadrature, gradient_step=step)
    vals, vectors = block.modes()
    overlaps = block.template_fractions(vectors)
    selected = np.argmax(overlaps, axis=0)
    if len(set(selected)) != 2:
        raise ValueError("Affine fields identify the same candidate")
    return block, vals[selected], vectors[:, selected], overlaps[selected, [0,1]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packets", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[4]
    index = {r["model_id"]: r for r in json.loads(
        (root/"artifacts/full_gr/G22/packet_index.json").read_text())}
    rows = []
    for model, reference in REFERENCE.items():
        for resolution in (101,201,401):
            name = f"id_{model}_{resolution}"
            path = args.packets/(name+".json")
            if sha(path) != index[name]["manifest_sha256"]:
                raise ValueError("Unrecognized G22 manifest: "+name)
            bg = EquilibriumAdapter.load(path, interpolation="parity_even")
            jobs = [(6,48,1e-5)]
            if resolution == 401:
                jobs += [(d,64,1e-5) for d in (2,4,6,8,10,12)] + [(10,80,3e-6)]
            coarse = None
            for d,q,step in jobs:
                block, vals, vecs, overlaps = solve(bg,d,q,step)
                freq = block.frequency_hz(vals)
                row = dict(model=name, packet_sha256=bg.manifest["packet_sha256"],
                           degree=d, quadrature=q, derivative_step=step, f_hz=freq.tolist(),
                           template_fraction=overlaps.tolist(),
                           reference_difference_hz=(freq-np.array(reference)).tolist(),
                           kinetic_factor_condition=float(np.linalg.cond(block.basis_factor)))
                if d == 10 and q == 64:
                    coarse = (solve_triangular(block.basis_factor,vecs),vals)
                if d == 12:
                    # All lower-degree polynomial pairs appear first in this basis.
                    coeffs, old_vals = coarse
                    trial = block.basis_factor[:,:len(coeffs)] @ coeffs
                    defect = block.stiffness @ trial - trial*old_vals
                    row["degree10_richer_test_relative_residual"] = (
                        np.linalg.norm(defect,axis=0)/(old_vals*np.linalg.norm(trial,axis=0))).tolist()
                rows.append(row)
    report = dict(scope="axisymmetric, even, uniform n=1, fixed metric, F and quadrupolar f candidates",
                  selection="maximum squared kinetic overlap with (R,z) and (R,-2z)",
                  order=["F","quadrupolar_f"], runtime="G=c=Munit=1; frequencies in Hz",
                  reference=dict(arxiv="0809.0629v1", tables=["II","III"], values_Hz=REFERENCE,
                        pdf_sha256="3efaf3d361e0a52493afc83a7e4096aced8a28ebcadf095d460d3d0c98e9eea9"),
                  rows=rows)
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
