"""Verify the GR experiment from the material, pole and optimization records."""
import argparse
import math
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, digest_obj, read_json
from validation.reference import check_gr_conditional as pair, check_gr_refinement as extra
from validation.reference import check_gr_tangent as tangent, check_high_gr as high
from validation.reference import conditional_decay as lp, check_gr_moments as moments
from validation.reference.kernel_experiment import bumps, load_star, require

FILES = ("high.json", "tangent.json", "pairs.json", "refinement.json", "moments.json")
SIGNS = ("minus", "plus")


def pole(row, label, fraction):
    high.check_pole(row, label)
    require(row["fraction"] == fraction and 0 <= row["stage_bound"] < 1
            and (fraction == 0 or row["omega_imag_rad_s"] < 0), "rate or sign")
    return complex(row["frequency_hz"], row["omega_imag_rad_s"]/math.tau)


def indicator(row):
    return math.tau*sum(row[k] for k in ("moment_spread_hz", "correction_hz",
                                         "roundoff_indicator_hz"))/abs(row["omega_imag_rad_s"])


def identified(m, label):
    seed = m["seed"]
    require(seed["label"] == label and seed["signed_order"] == -int(label[1:])
            and seed["p_nodes"] == 0 and not seed["mixed_nodes"], "mode order")
    ref = m["frozen"]
    high.check_pole(ref, label)
    ov = ref["kinetic_overlap"]
    require(ov.keys() == high.HIGH.keys() and .99 < ov[label] <= 1+1e-13
            and all(0 <= v < .2 for k, v in ov.items() if k != label), "frozen identification")
    z = pole(m["baseline"][0], label, 0.)
    require(abs(z.real-ref["frequency_hz"]) < .001, "frozen cross-check")
    roots = {}
    for name in ("baseline", *SIGNS):
        rows = m[name][1:] if name == "baseline" else m[name]
        h, y = [pole(r, label, f) for r, f in zip(rows, (.5, 1.), strict=True)]
        require(y.imag < h.imag < 0 and max(abs(h.real-z.real), abs(y.real-z.real)) < .01
                and max(abs(z.imag), abs(2*h.imag-z.imag-y.imag)) < .001*abs(y.imag),
                "unresolved rate steps")
        roots[name] = y
    return roots


def check_transfer(levels, label):
    rows = [l["modes"][label] for l in levels]
    roots = [identified(m, label) for m in rows]
    for name in ("baseline", *SIGNS):
        c, a, b, d = [r[name] for r in roots]
        require(abs(d.real-b.real) < abs(b.real-c.real)
                and abs(d.real-b.real)+abs(a.real-b.real) < .001
                and abs(d.imag-b.imag)+abs(a.imag-b.imag) < .001*abs(d.imag),
                "discretization sensitivity")
    diff = [math.log(r["plus"].imag/r["minus"].imag) for r in roots]
    err = max(sum(indicator(m[s][-1]) for s in SIGNS) for m in rows)
    change = abs(diff[3]-diff[2])+abs(diff[1]-diff[2])
    require(min(diff) > 0 and abs(diff[3]-diff[2]) < abs(diff[2]-diff[0])
            and change+err < .05*diff[3], "unresolved signed difference")
    z = roots[-1]["baseline"]
    return dict(frequency_hz=z.real, decay_s_inv=-math.tau*z.imag,
                log_ratio=diff, step_sum=change, indicator=err)


def resolution(coarse, jets):
    results = {}
    for count in map(str, tangent.SHELLS):
        p, q, r, c = [row["projections"][count] for row in [*jets, coarse]]
        fine = lp.drift(p, r)
        ray = lp.drift(p, q)["norm"]
        coarse_step = lp.drift(p, c)["norm"]
        require(ray < fine["norm"] < coarse_step, "unstable refinement")
        results[count] = dict(coarse=coarse_step, ray=ray, material=fine["norm"],
                              smallest=fine["smallest"],
                              separated=fine["smallest"] > fine["norm"]+ray,
                              refit=lp.bound(r)["maximum"])
    return results


def check_design(projections, records):
    require(set(projections) == set(records) == set(map(str, tangent.SHELLS)), "shell counts")
    for k, p in projections.items():
        row = records[k]
        require(len(p["budget"]) == int(k), "basis mismatch")
        lp.verify(p, row["full"])
        lp.verify(p, row["three"], lower=3)
        lp.verify(p, row["decay_only"], frequency=False)
        require(row["full"]["maximum"] <= min(row[x]["maximum"] for x in
                                                ("three", "decay_only"))+1e-10,
                "nested feasible sets")
    require(records["8"]["full"]["upper"] < 1e-9
            and records["8"]["three"]["maximum"] > 1e-3, "saturation control")


def check_trial(trial, name, jet, u, n, table, reference):
    eps = trial["amplitude"]
    require(eps == pair.TRIALS[name], "different amplitude")
    p = jet["projections"][str(len(u))]
    common, shape = pair.vector(name, u)
    dx = eps*(common+tangent.basis(n, len(u))@shape)
    roots = []
    for key, sign in zip(SIGNS, (-1, 1), strict=True):
        side = trial[key]
        require(digest_obj(high.scaled(table, 1+sign*dx)) == side["profile_sha256"]
                and set(side["rows"]) == set(high.LABELS), "profile or label mismatch")
        roots.append([pole(side["rows"][label], label, 1.) for label in high.LABELS])
    a, b = np.asarray(roots)
    require(np.max(abs(np.asarray(roots)-reference)) < .01, "local branch drift")
    # Compare centred derivatives using the same normalization as the tangent.
    measured = np.column_stack(((b-a).real/reference.real, (b-a).imag/reference.imag))/(2*eps)
    uniform = np.asarray([jet["modes"][k]["uniform"] for k in high.LABELS])
    predicted = common*uniform+np.column_stack([np.asarray(p[k])@shape
                                               for k in ("frequency", "decay")])
    errors = np.max(abs(measured-predicted), axis=0)
    log = np.log(b.imag/a.imag)
    require(errors[0] < 2e-10 and errors[1] < 5e-7, "finite slope mismatch")
    result = dict(log_ratio=log.tolist(), delta_hz=(b-a).real.tolist(),
                  derivative_error=errors.tolist(), predicted_log_ratio=(2*eps*predicted[:, 1]).tolist(),
                  budget_difference=float(2*eps*(common+np.asarray(p["budget"])@shape)))
    if name == "probe":
        error = float(np.max(abs(measured/predicted-1)))
        require(error < 1e-5, "componentwise probe mismatch")
        result["relative_error"] = error
    else:
        require(max(abs(log[:-1])) < .02*log[-1] and abs(result["budget_difference"]) < 1e-6
                and max(abs((b-a).real[:-1])) < 1e-8, "lower-mode leakage")
    return result


def check_moments(data, studies):
    require(data["nodes"] == 32 and len(data["checks"]) == 6, "missing repeats")
    seen = set()
    errors = []
    for r in data["checks"]:
        i, count = r["index"], r["count"]
        trial = studies[count][i]["design"]
        labels = high.LABELS if i == 3 or (i == 2 and count == "16") else ("g5",)
        seen.add((i, count))
        for side in SIGNS:
            require(set(r[side]) == set(labels), "missing mode")
            for label in labels:
                val = r[side][label]
                z = complex(*val["hz"])
                old = pole(trial[side]["rows"][label], label, 1.)
                require(z.imag < 0 and 0 <= val["rank_ratio"] < 1e-4 and abs(z-old) < 1e-8,
                        "32-node check")
                errors.append((abs(z.real-old.real), abs(math.log(z.imag/old.imag))))
    require(seen == {(i, k) for k in studies for i in pair.CASES}, "repeat coverage")
    return dict(poles=len(errors), max_frequency_hz=max(e[0] for e in errors),
                max_log_decay=max(e[1] for e in errors))


def verify_inputs(directory, signed, jets, original, refined, repeats):
    require(signed["inputs"] == high.identity()
            and signed["inputs"]["files"]["audit.json"] ==
            "ed5298ae85edb739acf590c5fa0dcd47109541cecc7d14512d14b0ee7f5aa5bf"
            and signed["inputs"]["files"][high.PRIOR.name] ==
            "d5d80640df34aae42c92a43644d9e833724910bc61765348fba1175fba30e907"
            and jets["inputs"] == tangent.identity(directory/FILES[0])
            and original["inputs"] == pair.identity(directory)
            and refined["inputs"] == extra.identity(directory)
            and repeats["inputs"] == moments.identity(directory), "source mismatch")
    require(signed["ell"] == 2 and signed["m"] == 0
            and signed["completeness"] == "NOT_CERTIFIED"
            and signed["frozen_damping"] == "UNRESOLVED"
            and [r["index"] for r in signed["levels"]] == [0, 1, 2, 3]
            and jets["labels"] == list(high.LABELS) and refined["coarse"]["index"] == 0
            and all([r["index"] for r in obj["levels"]] == [2, 1, 3]
                    for obj in (jets, original, refined))
            and (original["selected_shells"], refined["selected_shells"]) == (12, 16),
            "invalid mode, mesh or design")
    for j in [refined["coarse"], *jets["levels"]]:
        require(set(j["modes"]) == set(high.LABELS)
                and all(0 <= m["slope_drift"] < 1e-5 for m in j["modes"].values()),
                "slope check")


def audit(directory):
    def identity():
        return dict(files={name: digest(directory/name) for name in FILES}, script=digest(__file__))
    before = identity()
    signed, jets, original, refined, repeats = [read_json(directory/name) for name in FILES]
    verify_inputs(directory, signed, jets, original, refined, repeats)
    levels = signed["levels"]
    certificates = original["certificates"]
    check_design(jets["levels"][0]["projections"], certificates)
    require(certificates["16"]["full"] == refined["witness"], "direction changed")
    rank = resolution(refined["coarse"], jets["levels"])
    require(rank["16"]["separated"], "insufficient rank separation")
    transfer = {k: check_transfer(levels, k) for k in high.HIGH}
    studies = {str(doc["selected_shells"]): {r["index"]: r["trials"] for r in doc["levels"]}
               for doc in (original, refined)}
    precision = check_moments(repeats, studies)
    previous = read_json(high.PRIOR)["levels"]
    old = np.asarray(read_json(high.BASE/"experiment.json")["coefficients"])
    anchors = read_json(high.BASE/"holdout.json")["levels"]
    checks = {k: {} for k in studies}
    material = {}
    for i, (key, _) in enumerate(high.CASES):
        if key not in material:
            _, table, meta, _ = load_star(key)
            material[key] = np.asarray(table), np.r_[0., meta["density_grid_fm3"]]
        table, n = material[key]
        expected = {name: digest_obj(high.scaled(table, 1+s*(bumps(n)@old)))
                    for name, s in (("baseline", 0), ("minus", -1), ("plus", 1))}
        require(levels[i]["profile_hashes"] == expected
                and levels[i]["controls"] == previous[i]["controls"]
                and levels[i]["gr_identity"] == previous[i]["gr_identity"], "parent mismatch")
        if not i:
            continue
        anchor = anchors[2 if i == 3 else 0]
        require(all(levels[i]["modes"][k]["seed"] == anchor["modes"][k]["frozen"]
                    for k in high.HIGH), "different signed mode")
        base = {**previous[i]["branches"],
                **{k: levels[i]["modes"][k]["baseline"] for k in high.HIGH}}
        ref = np.array([pole(base[k][-1], k, 1.) for k in high.LABELS])
        jet = next(r for r in jets["levels"] if r["index"] == i)
        for count, trials in studies.items():
            names = pair.CASES[i] if count == "12" else ("design",)
            require(set(trials[i]) == set(names), "missing controls")
            u = certificates[count]["full"]["u"]
            checks[count][str(i)] = {
                name: check_trial(trials[i][name], name, jet, u, n, table, ref) for name in names}
    for count, values in checks.items():
        ray, fit, fine = [values[k]["design"]["log_ratio"][-1] for k in ("1", "2", "3")]
        require(abs(fine-fit)+abs(ray-fit)+2*precision["max_log_decay"] < .05*fit,
                "unstable g5 split")
    fit = checks["12"]["2"]
    require(abs(2*fit["half"]["log_ratio"][-1]/fit["design"]["log_ratio"][-1]-1) < .001,
            "nonlinear drift")
    require(before == identity(), "records changed during audit")
    return dict(schema="ns_cowling.gr_audit.v1", status="LOCAL_CONDITIONAL_COMPARISON",
                **before, transfer=transfer, resolution=rank, finite=checks, moments=precision,
                completeness="NOT_CERTIFIED", frozen_damping="UNRESOLVED")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    high.study.publish(args.output, lambda: audit(args.directory))
