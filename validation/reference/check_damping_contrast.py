"""Test removal of a common damping normalization alongside join sensitivity."""
import argparse
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, read_json, write_json
from compose_modes.cowling_cli import _runtime


from compose_modes import prepare_joined, same_star as ss
from validation.reference import check_joined_gr as gr, check_gr_projection
from validation.reference.check_joined import GR


LABELS = ("g1", "g2", "g3")
FRACTIONS = (.25, .5, .75, 1.)
CALIBRATION = ("low", "high")
NULL = ("fine", "inner", "outer", "transfer_join", "transfer")
ALTERNATE = ("midway", "crossed", "crossed2", "transfer_rate", "transfer_both", "held")
ENDS = dict(low=.11, high=.12, inner=.1125, outer=.1175, crossed=.1125,
            crossed2=.1175, transfer_join=.1175, transfer_both=.1175, held=.1175)


def require(ok):
    if not ok:
        raise ValueError("incompatible local mode records")


def load(r, key, runtime):
    m = r["source_model"]
    require(r["runtime"] == runtime and r["status"] == "LOCAL_REACTION_PATH_CHECKED"
            and m["composition_partition_fm3"] == [.10, ENDS.get(key,.115)]
            and m["mobility_partition_fm3"] == [.16, .205 if key in ALTERNATE else .22]
            and m["star"]["density_fm3"] == (.5 if key.startswith("transfer") else .55)
            and m["response_points"] == (2049 if key == "held" else 1025)
            and r["response"]["interpolation"] == "linear_positive_measure")
    samples = r["paths"][-1]["samples"]
    require(tuple(s["fraction"] for s in samples) == FRACTIONS)
    values = []
    for s in samples:
        b = {t["frozen_label"]: t for t in s["branches"]}
        require(len(s["branches"]) == 3 and set(b) == set(LABELS))
        values.append([-b[g]["imag_hz"] for g in LABELS])
    values = np.array(values)
    require(np.isfinite(values).all() and np.all(values > 0.))
    return values


def weights(low, high):
    d = np.log(high / low)
    require(abs(d[1]-d[2]) > 1e-8)
    b = (d[0]-d[2])/(d[1]-d[2])
    w = np.array([1., -b, b-1])
    require(abs(w.sum()) < 1e-14 and abs(w@d) < 1e-14)
    return w


def radiating(directory, w, parents):
    """Hold Cowling weights fixed. Reuse the g1 tests, then solve g2 and g3."""
    source = directory/"grtransfer.json"
    tag = digest(source)
    runs = read_json(source)
    base = read_json(GR)
    ref = base["levels"][2]
    require(runs["reference"][GR.name] == digest(GR)
            and runs["sources_sha256"] == base["sources_sha256"] == _runtime()["sources_sha256"]
            and all(runs["reference"][Path(f).name] == digest(f) for f in
                    (gr.__file__, gr.gr.__file__, check_gr_projection.__file__)))
    def rates(branches):
        a = np.array([[-branches[k][j]["omega_imag_rad_s"] for k in LABELS] for j in (1,2)])
        require(np.isfinite(a).all() and np.all(a>0))
        return a
    pivot = rates(ref["branches"])
    results = {}
    for key, e in runs["variants"].items():
        bg, profile, meta = prepare_joined(.55,response_points=1025,join_end=e["join_end"],
                                          rate_end=e["rate_end"])
        require(meta == read_json(parents[key])["source_model"]
                and meta["profile_sha256"] == e["profile_sha256"])
        gap = [[h,d1+d2] for h,d1,d2,_,_ in profile]
        eos = ss._SFHo(bg,gap,dict(meta["star"],response_sha256=ss.digest(gap)))
        eos.kind = "sfho_joined"
        eos.identity = ss.digest(dict(thermodynamics=eos.identity,kind=eos.kind,gap=gap))
        eos.breaks = tuple(float(h) for h in bg.eos.knots if h<bg.h_c)
        star = ss.solve_background(eos,central_h=bg.h_c,rtol=1e-10/3,max_step_h=.001,r0_km=.001/3)
        require(abs(star.mass_geom_km/bg.mass_geom_km-1)<2e-7 and abs(star.radius_km/bg.radius_km-1)<2e-7)
        disk = gr.JoinedDisk(star,profile,dict(ss._CONTROLS[2],chart="V"))
        branches = {"g1":e["samples"]}
        for label in ("g2", "g3"):
            branches[label] = [dict(fraction=k, **disk.sample(k,label,window=gr.WINDOWS[label]))
                               for k in gr.FRACTIONS]
        for label, rows in branches.items():
            require(tuple(a["fraction"] for a in rows) == gr.FRACTIONS)
            for a in rows:
                require(a["count"] == 1 and 0 <= a["stage_bound"] < 1
                        and 0 <= a["outgoing_mismatch"] < 2e-6 and 0 <= a["svd_relative"] < 1e-7
                        and 0 <= a["moment_rank_ratio"] < 1e-4
                        and abs(a["frequency_hz"]-gr.WINDOWS[label][0]) < .8)
            z,h,y = [a["omega_imag_rad_s"] for a in rows]
            require(y<h<0 and abs(z)<.001*abs(y) and abs(2*h-z-y)<.001*abs(y))
        v = np.log(rates(branches)[:,None,:]/pivot[None,:,:])@w
        results[key] = dict(full=float(v[-1,-1]), minimum=float(v.min()), maximum=float(v.max()),
                            decays_s_inv=rates(branches).tolist(),
                            max_mismatch=max(a["outgoing_mismatch"] for rows in branches.values() for a in rows))
        print(key, results[key], flush=True)
    require(digest(source) == tag and set(results) == {"inner","outer","midway","crossed2"})
    return dict(parent_sha256=tag, scripts=runs["reference"], fractions=[.5,1.],
                base_decays_s_inv=pivot.tolist(), values=results)


def study(directory):
    runtime = _runtime()
    files = {k:directory/(k+".json") for k in CALIBRATION+NULL+ALTERNATE}
    hashes = {k:digest(p) for k,p in files.items()}
    script = digest(__file__)
    data = {k:load(read_json(p), k, runtime) for k,p in files.items()}
    w = weights(data["low"][-1], data["high"][-1])
    values = {}
    for k, block in data.items():
        anchor = "transfer" if k.startswith("transfer") else "fine"
        # Independent rate multipliers for the comparison and its reference.
        z = np.log(block[:,None,:]/data[anchor][None,:,:])@w
        values[k] = dict(full=float(z[-1,-1]), minimum=float(z.min()), maximum=float(z.max()),
                         scale_drift=float(np.max(abs(z[:,-1]-z[-1,-1]))))
    leakage = max(max(abs(values[k][t]) for t in ("minimum", "maximum")) for k in NULL)
    signal = min(values[k]["minimum"] for k in ALTERNATE)
    grtest = radiating(directory, w, files)
    controls = {}
    for k in ("fine","transfer","transfer_both","crossed2"):
        a = read_json(directory/("scale_"+k+".json"))
        require(a["parent_sha256"] == hashes[k] and a["factor"] == 1.1)
        y = {m["frozen_label"]:-m["imag_hz"] for m in a["modes"]}
        controls[k] = float(np.log([y[g] for g in LABELS]/data[k][-1])@w)
    matched = read_json(directory/"matched_fine.json")
    require(matched["parent_sha256"] == hashes["fine"])
    one = {m["label"]:-m["control_hz"][1] for m in matched["shifts"]}
    modulation = float(np.log(data["fine"][-1]/[one[g] for g in LABELS])@w)
    require(runtime == _runtime() and digest(__file__) == script
            and all(digest(files[k]) == sha for k,sha in hashes.items()))
    return dict(schema="ns_cowling.three_damping_contrast.v1", seed=None, script_sha256=script,
                sources_sha256=runtime["sources_sha256"], parents=hashes, labels=LABELS,
                weights=w.tolist(), fractions=FRACTIONS, calibration=CALIBRATION,
                join_only=NULL, mobility_changed=ALTERNATE, values=values,
                max_null_magnitude=leakage, min_alternative=signal,
                radiating=grtest, scale_110_percent=controls, two_minus_one=modulation,
                separated_on_samples=signal > leakage)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.is_symlink() or args.output.exists():
        parser.error("choose a fresh output")
    report = study(args.directory)
    write_json(args.output, report)
    print(report["weights"], report["max_null_magnitude"], report["min_alternative"])
    raise SystemExit(int(not report["separated_on_samples"]))
