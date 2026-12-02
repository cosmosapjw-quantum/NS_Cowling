"""Check six locked-spin fits, branch identity and a live finite-spin replay."""
import argparse
import json
from pathlib import Path
import sys
import tempfile

import numpy as np

from inertial_ritz import calc, points
from newtonian_limit import equilibrium, lmo_cowling

HERE = Path(__file__).resolve().parent


def main(archive):
    tracked = json.loads((HERE / "matched_branches.json").read_text())
    for model in tracked:
        for family in ("sectoral", "secondary"):
            rows = [r for r in model["rows"] if r["axial_sign"] == 1 and
                    r["degree"] == 6 and r["family"] == family]
            assert len(rows) == 3
            spins = [r["eta"] for r in rows]
            frequencies = [r["top"][0]["kappa"] for r in rows]
            k0, b, _ = np.polynomial.polynomial.polyfit(spins, frequencies, 2)
            assert min(r["top"][0]["overlap_sq"] for r in rows) > .997
            assert abs(k0 - rows[0]["leading_k"]) < 3.0e-5
            print(f"C={model['C']:.3f} {family}  k0={k0:.8f} b={b:.8f}")
    spins = [.0005, .001, .002]
    ks = [calc(equilibrium(s, 32), 2)["candidates"][0]["kappa"] for s in spins]
    b = np.polynomial.polynomial.polyfit(spins, ks, 2)[1]
    expected = lmo_cowling()["b"]
    assert abs(b-expected) < 1.e-6
    print(f"live Newtonian 2D cubic b={b:.9f}, LMO Cowling integral={expected:.9f}")
    if archive:
        sys.path.insert(0, str(HERE.parent / "equilibria"))
        from build_fields import load_inputs, run, sha, SPECS
        with tempfile.TemporaryDirectory() as workdir:
            directory = Path(workdir)
            binaries, models = load_inputs(archive, directory)
            spec = SPECS / "rotating_mode_matrix.json"
            length = np.sqrt(json.loads(spec.read_text())["model"]["K_km2"] / 100)
            row = run((models[0], 401, .9945), directory, binaries, length, sha(spec))
            ledger = json.loads((HERE / "spin_sequence.json").read_text())["rows"]
            saved = next(r for r in ledger if r["model"] == row["model"] and r["basis"] == 4)
            assert row["packet"] == saved["packet"]
            got = calc(points(directory / (row["model"] + ".json"), 32), 4, True)["candidates"][0]
            assert abs(got["kappa"] - saved["candidates"][0]["kappa"]) < 1.e-7
            print(f"live N401 RNSID {row['model']}, kappa={got['kappa']:.9f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path, help="original G22 source/build archive")
    main(parser.parse_args().archive)
