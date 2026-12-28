"""Audit the stored nonlinear differences without repeating the eigensolves."""
import argparse
import math
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, digest_obj, read_json
from compose_eos.artifact import build_key, sha256
from compose_eos.stellar_cowling_native import _native_library
from validation.reference import check_modal_kernel as study, check_kernel_gr as gr
from validation.reference import check_kernel_holdout as hold, check_kernel_pressure as press
from validation.reference.kernel_experiment import (
    AMPLITUDE, EDGES, LABELS, WEIGHTS, Model, bumps, gate, load_star, require,
)


def close(x, y, tol=1e-12):
    require(np.allclose(x, y, atol=tol, rtol=0.), "inconsistent records")


def pair(left, right, shift):
    a, b = complex(*left["hz"]), complex(*right["hz"])
    require(a.imag < 0 and b.imag < 0, "invalid damping")
    close(b-a, complex(*shift["difference_hz"]))
    log = math.log(b.imag/a.imag)
    close(log, shift["log_decay"])
    close(sum(shift["band_log_decay"]), log, 2e-7)
    return log


def audit(directory):
    files = [directory/(k+".json") for k in ("experiment", "gr", "holdout", "pressure")]
    fingerprints = {f.name:digest(f) for f in files}
    c, g, h, p = map(read_json, files)
    parent = study.identity()
    require(c["labels"] == g["labels"] == list(LABELS)
            and c["runtime"] == parent["runtime"] and c["scripts"] == parent["scripts"]
            and all(r["model"] == parent and r["cowling_sha256"] == fingerprints["experiment.json"]
                    for r in (g, h, p))
            and p["holdout_sha256"] == fingerprints["holdout.json"]
            and g["gr_sources"] == {Path(q).name:digest(q) for q in (
                gr.__file__, gr.gr.__file__, gr.gr.gr.__file__, gr.PRIOR)}
            and h["script"] == digest(hold.__file__) and p["script"] == digest(press.__file__)
            and p["pressure_script"] == digest(press.matrix_pressure.__file__),
            "parent or source changed")
    close(c["edges_fm3"], EDGES)
    cal = c["cases"]["fine"]["calibration"]
    v = np.array(c["coefficients"])
    close(np.linalg.norm(v), AMPLITUDE)
    mat = np.asarray(cal["matrix"])/np.asarray(cal["row_norms"])[:, None]
    close(mat@v, 0., 1e-13)
    close(np.linalg.svd(mat, compute_uv=False), cal["singular_values"])
    w = np.asarray(read_json(WEIGHTS)["weights"])
    weights = {}
    for key, row in c["cases"].items():
        stats = row["pair"]
        changes = [pair(*triple) for triple in zip(stats["minus"], stats["plus"],
                                                    stats["shifts"], strict=True)]
        close(w@changes, stats["contrast"])
        weights[key] = changes
        close(max(abs(complex(*s["difference_hz"])) for s in stats["shifts"]),
              stats["max_difference_hz"])
        moved = row["fixed_budget"]
        close(w@np.array([pair(*triple) for triple in zip(row["baseline"], moved["modes"],
              moved["shifts"], strict=True)]), moved["contrast"])
        for x in row["baseline"]:
            close(sum(x["band_fraction"]), 1.)
            z, var = complex(*x["hz"]), x["variance"]
            mean = complex(*var["mean"])
            close(mean.real-z.imag/z.real*mean.imag-abs(mean)**2, var["total"], 2e-14)
    prior = read_json(gr.PRIOR)
    for key, case in (("fine", "fine"), ("finer", "material")):
        bg, table, meta, _ = load_star(key)
        n = np.r_[0., meta["density_grid_fm3"]]
        model = Model(bg, table, 4096)
        level = g["levels"][key]
        dx = bumps(n)@v
        close(model.budget@dx, c["cases"][case]["budget_projection"])
        close(model.budget@gate(n), c["cases"][case]["budget_ratio_before"])
        anchor = prior["levels"][level["reference_level"]]["branches"]
        def rates(rows):
            require(len(rows) == 3 and all(x["count"] == 1 and x["omega_imag_rad_s"] < 0
                                           for x in rows), "invalid GR sample")
            return np.array([-x["omega_imag_rad_s"] for x in rows])
        decay = {}
        for k, scale in (("minus", 1-dx), ("plus", 1+dx),
                         ("fixed_budget", gate(n)/c["cases"][case]["budget_ratio_before"])):
            rows = np.asarray(table).copy()
            rows[:, 3:] *= scale[:, None]
            saved = level["records"][k]
            require(digest_obj(rows.tolist()) == saved["profile_sha256"], "GR rate drift")
            decay[k] = rates(saved["rows"])
        close(w@np.log(decay["plus"]/decay["minus"]), level["pair"]["contrast"])
        close(w@np.log(decay["fixed_budget"]/rates([anchor[k][-1] for k in LABELS])),
              level["fixed_budget"]["contrast"])
    for i, level in enumerate(h["levels"]):
        for label in ("g4", "g5"):
            m = level["modes"][label]
            require(m["frozen"]["signed_order"] == -int(label[1]), "wrong branch")
            log = pair(m["minus"], m["plus"], m["pair"])
            if i == 0:
                r = p["modes"][label]["roots"]
                close(math.log(r["plus"]["hz"][1]/r["minus"]["hz"][1]), log, 1e-6)
            weights["material" if i == 2 else "integration" if i else "fine"].append(log)
    require([len(weights[k]) for k in ("fine", "integration", "material")] == [5]*3
            and max(abs(x) for x in weights["material"][:3]) < 1e-5
            and all(l[4] > .007 and l[3] > .0001 for l in (
                weights["material"], weights["integration"], weights["fine"])), "mode separation")
    lib = Path(_native_library()._name)
    require(parent == study.identity() and fingerprints == {f.name:digest(f) for f in files},
            "source drift")
    return dict(schema="ns_cowling.kernel_audit.v1", script=digest(__file__),
                files=fingerprints, native_at_replay=build_key(lib), library_sha256=sha256(lib),
                coefficients=v.tolist(), log_decay_ratios=weights,
                status="LOCAL_RECORDS_CHECKED")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    study.publish(args.output, lambda: audit(args.directory))
