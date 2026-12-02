"""Track the canonical leading-order fluid families into the Cowling limit."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar

from spherical_limit import pencil, ROOT, RestMassPolytrope, solve_background, SlowRotationBackground
from compose_modes.rotating_modes import Pencil

HERE = Path(__file__).resolve().parent


def main():
    cfg = json.loads((ROOT/"specs/full_gr/rotating_mode_matrix.json").read_text())["model"]
    models = json.loads((ROOT/"artifacts/full_gr/G23_development/spin/sequence_response.json").read_text())
    rows = []
    for record, full_seeds in zip(models["models"], ((.43319, .59017), (.42265, .57911))):
        h = record["background"]["h"]
        bg = solve_background(RestMassPolytrope(cfg["K_km2"]), central_h=h, rtol=2e-11, max_step_h=.003)
        rot = SlowRotationBackground.solve(bg, rtol=3e-11, step=.02)
        n, L = 14, 12
        x = (1-np.cos(np.pi*(np.arange(3*n)+.5)/(3*n)))/2
        reference = Pencil(rot, 2, L, n, x)
        cow = pencil(rot, n, L, x)
        p = Pencil(rot, 2, L, n, x)
        for family, root in zip(("secondary","sectoral"),full_seeds):
            old_root, old_fluid = root, None
            for step, fraction in enumerate(np.linspace(1, 0, 25)):
                # Only the h_l and H1_l responses to the same fluid source are scaled.
                # Static metric constraints and baryon reconstruction are otherwise unchanged.
                p.D0 = fraction*reference.D0 + (1-fraction)*cow.D0
                p.D1 = fraction*reference.D1 + (1-fraction)*cow.D1
                p.T = fraction*reference.T + (1-fraction)*cow.T
                center = root if step < 2 else root+(root-old_root)
                width = .003 if step < 2 else .0009
                k = minimize_scalar(lambda v:p.fit(v)[0], method="bounded",
                                    bounds=(center-width,center+width), options={"xatol":2e-13}).x
                err,vec,_ = p.fit(k)
                values = p.profile(vec,np.linspace(.02,1,50))
                fluid = np.concatenate([values[field] for field in p.fields if field[0] != "h"])
                fluid /= np.linalg.norm(fluid)
                overlap = None if old_fluid is None else abs(float(old_fluid @ fluid))
                rows.append(dict(C=bg.compactness, family=family, metric_feedback=fraction,
                                 kappa=k, fit=err, consecutive_fluid_overlap=overlap))
                old_root,root,old_fluid = root,k,fluid
    (HERE/"branch_connection.json").write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
    for C in sorted(set(r["C"] for r in rows)):
        for family in ("secondary","sectoral"):
            series=[r for r in rows if r["C"]==C and r["family"]==family]
            print(C,family,series[0]["kappa"],series[-1]["kappa"],
                  min(r["consecutive_fluid_overlap"] for r in series[1:]),flush=True)


if __name__ == "__main__":
    main()
