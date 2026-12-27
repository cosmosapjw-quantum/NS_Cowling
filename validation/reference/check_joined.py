"""Reproduce fixed-star and held-out composition/rate controls in one directory."""
import argparse
import math
from pathlib import Path
import subprocess
import sys

from compose_cowling._run_io import digest, read_json, write_json
from compose_eos.artifact import digest as value_hash
from compose_modes import prepare_joined
from compose_modes.cowling_cli import _runtime
from validation.reference import check_matched_rates as pair
from validation.reference import check_gr_projection, check_rate_scale, matrix_pressure
from validation.reference.check_matched_rates import require


# points, core rows, native samples, composition end, mobility end, n_c, intervals, steps
def case(q=1025, c=129, t=8193, j=.115, r=.22, n=.55, i=2048, s=2):
    return q, c, t, j, r, n, i, s


CASES = dict(coarse=case(257), ref=case(513), fine=case(), finer=case(2049),
             eq65=case(c=65), tov=case(t=32769), dense=case(i=4096,s=4),
             low=case(j=.11), high=case(j=.12), early=case(r=.19),
             inner=case(j=.1125), outer=case(j=.1175), midway=case(r=.205),
             crossed=case(j=.1125,r=.205), crossed2=case(j=.1175,r=.205),
             held=case(q=2049,j=.1175,r=.205), transfer=case(n=.50),
             transfer_join=case(j=.1175,n=.50), transfer_rate=case(r=.205,n=.50),
             transfer_both=case(j=.1175,r=.205,n=.50), repeat=case())
LABELS = ["g3", "g2", "g1"]
GR = Path(__file__).resolve().parents[2]/"docs/production/joined_gr_20261227.json"


def generate(directory):
    for k, (q, c, t, j, r, n, i, s) in CASES.items():
        subprocess.run([sys.executable, "-m", "compose_modes.cli", "sfho-joined",
                        "--window-hz", "44", "190", "--density-fm3", str(n),
                        "--response-points", str(q), "--core-points", str(c),
                        "--native-samples", str(t), "--join-end", str(j),
                        "--rate-end", str(r), "--base-intervals", str(i), "--steps", str(s),
                        "--output", directory/(k+".json")], check=True)
    for k in ("ref", "fine", "finer"):
        subprocess.run([sys.executable, pair.__file__, directory, k], check=True)
    subprocess.run([sys.executable, check_rate_scale.__file__, directory], check=True)
    subprocess.run([sys.executable, check_gr_projection.__file__, directory/"grtransfer.json"], check=True)


def inspect(path, expected, runtime):
    r = read_json(path)
    survey = r["seed_window"]["survey"]
    model = r["source_model"]
    star = model["star"]
    profile = r["response"]["profile"]
    actual = (model["response_points"], star["core_points"], star["tov"]["native_samples"],
              model["composition_partition_fm3"][1], model["mobility_partition_fm3"][1],
              star["density_fm3"], survey["base_intervals"], r["steps"])
    require(actual == expected and r["status"] == "LOCAL_REACTION_PATH_CHECKED"
            and r["runtime"] == runtime and r["seed"] is None and star["entropy_kB"] == .08
            and r["completeness"] == "NOT_CERTIFIED" and survey["window_hz"] == [44.,190.]
            and (survey["ell"],survey["m"],survey["initial_step_hz"]) == (2,0,2.)
            and r["response"]["interpolation"] == "linear_positive_measure"
            and model["profile_sha256"] == r["response"]["profile_sha256"] == value_hash(profile)
            and [[h,a+b] for h,a,b,_,_ in profile] == survey["inverse_gap"],
            f"incompatible record {path.name}")
    defects = []
    for trial, times in zip(r["paths"], (r["steps"], 2*r["steps"]), strict=True):
        require([a["fraction"] for a in trial["samples"]] == [(i+1)/times for i in range(times)],
                "incomplete path")
        for point in trial["samples"]:
            require([m["frozen_label"] for m in point["branches"]] == LABELS, "branch mismatch")
            for m in point["branches"]:
                require(m["imag_hz"] < 0 and 0 <= m["matching"] < 1e-9 and m["overlap"] > .97
                        and 0 <= m["work_relative_error"] < .001, "mode diagnostic")
                defects.append(m["work_relative_error"])
        for m in trial["samples"][-1]["branches"]:
            checks = m["contour"]["checks"]
            require([c["samples"] for c in checks] == [12,24] and
                    all(abs(c["turns"]-1)<1e-6 and c["max_step_rad"]<math.pi/2 for c in checks),
                    "unresolved contour")
    for m, b in zip(r["modes"], r["paths"][-1]["samples"][-1]["branches"], strict=True):
        require(m["refinement_overlap"] > .999 and
                all(m[k] == b[k] for k in ("frozen_label","real_hz","imag_hz")), "bad final mode")
    return dict(settings=expected, sha256=digest(path), profile_sha256=model["profile_sha256"],
                matrix_sha256=model["matrix_sha256"], mass_msun=star["mass_msun"],
                radius_km=star["radius_km"], max_work_defect=max(defects),
                modes=[[m["real_hz"],m["imag_hz"]] for m in r["modes"]])


def contrast(modes, ref, slope):
    values = []
    for m, base, k in zip(modes, ref, slope, strict=True):
        x, y = [math.log(v/w) for v,w in zip(m,base,strict=True)]
        values.append(dict(log_frequency=x, log_decay=y, projected=y-k*x))
    return dict(modes=values, g1_minus_g3=values[2]["projected"]-values[0]["projected"])


def slopes(a, b):
    out = []
    for u, v in zip(a,b,strict=True):
        x,y = [math.log(i/j) for i,j in zip(u,v,strict=True)]
        require(abs(x)>1e-6, "ill-conditioned projection")
        out.append(y/x)
    return out


def study(directory):
    runtime = _runtime()
    scripts = (Path(__file__), Path(pair.__file__), Path(matrix_pressure.__file__),
               Path(check_rate_scale.__file__), Path(check_gr_projection.__file__), GR)
    hashes = {p.name:digest(p) for p in scripts}
    cases = {k:inspect(directory/(k+".json"), spec, runtime) for k, spec in CASES.items()}
    require(cases["fine"] == cases["repeat"], "nonidentical replay")
    for k, v in cases.items():
        if k not in ("eq65", "tov"):
            parent = cases["transfer" if k.startswith("transfer") else "fine"]
            require(all(v[f] == parent[f] for f in ("mass_msun","radius_km")), "TOV changed")
    result = dict(schema="ns_cowling.joined_controls.v1", labels=LABELS, ell=2, m=0, seed=None,
                  window_hz=[44,190], python=runtime["python"], sources_sha256=runtime["sources_sha256"],
                  scripts=hashes, cases=cases, controls={}, projection={}, gr_projection={},
                  settings_order=["response_points","core_points","native_samples","join_end","rate_end",
                                  "density_fm3","base_intervals","steps"], completeness="NOT_CERTIFIED")
    piv = cases["fine"]["modes"]
    slope = slopes(cases["low"]["modes"],cases["high"]["modes"])
    result["slopes"] = slope
    for key, v in cases.items():
        ref = cases["transfer"]["modes"] if key.startswith("transfer") else piv
        result["projection"][key] = contrast(v["modes"],ref,slope)
    for key in ("fine","crossed2","transfer","transfer_both"):
        scale = read_json(directory/("scale_"+key+".json"))
        require(scale["parent_sha256"] == cases[key]["sha256"] and scale["factor"] == 1.1
                and scale["script_sha256"] == hashes["check_rate_scale.py"]
                and [m["frozen_label"] for m in scale["modes"]] == LABELS, "scale control mismatch")
        modes = [[m["real_hz"],m["imag_hz"]] for m in scale["modes"]]
        result["projection"]["scale_"+key] = dict(**contrast(modes,cases[key]["modes"],slope),
                                                  scaled_hz=modes, factor=scale["factor"])
    for key in ("ref","fine","finer"):
        r = read_json(directory/("matched_"+key+".json"))
        require(r["parent_sha256"] == cases[key]["sha256"]
                and r["script_sha256"] == hashes["check_matched_rates.py"]
                and [m["label"] for m in r["shifts"]] == LABELS, "control mismatch")
        for a,b in zip(cases[key]["modes"], r["shifts"], strict=True):
            require([a[i]-b["control_hz"][i] for i in (0,1)] == [b["real_hz"],b["imag_hz"]],
                    "incorrect paired difference")
        result["controls"][key] = r
    gr = read_json(GR)
    ref = gr["levels"][2]
    require(ref["response_points"] == 1025 and ref["profile_sha256"] == cases["fine"]["profile_sha256"]
            and gr["sources_sha256"] == runtime["sources_sha256"], "GR parent")
    baseline = ref["branches"]["g1"][-1]
    hold = read_json(directory/"grtransfer.json")
    require(hold["reference"][GR.name] == hashes[GR.name]
            and hold["reference"]["check_gr_projection.py"] == hashes["check_gr_projection.py"]
            and hold["sources_sha256"] == runtime["sources_sha256"]
            and set(hold["variants"]) == {"inner","outer","midway","crossed2"}, "GR controls")
    for key,v in hold["variants"].items():
        require(all(v[k] == cases[key][k] for k in ("profile_sha256","matrix_sha256")), "GR material")
        final = v["samples"][-1]
        x, y = [math.log(final[k]/baseline[k]) for k in ("frequency_hz","omega_imag_rad_s")]
        result["gr_projection"][key] = dict(log_frequency=x,log_decay=y,projected=y-slope[-1]*x)
    result["gr_transfer"] = hold
    print(result["slopes"],result["gr_projection"],flush=True)
    bg, profile, model = prepare_joined(.55,response_points=1025)
    require(model == read_json(directory/"fine.json")["source_model"], "material replay mismatch")
    result["convergence"] = {}
    for j,(label,z) in enumerate(zip(LABELS,piv,strict=True)):
        z = complex(*z)
        p = matrix_pressure.pressure_root(bg,z,profile,interpolation="measure")
        delta = {name:complex(*cases[name]["modes"][j])-z for name in ("ref","finer","eq65","tov","dense")}
        real = max(abs(v.real) for k,v in delta.items() if k!="ref")
        imag = max(abs(v.imag/z.imag) for k,v in delta.items() if k!="ref")
        require(abs(p-z)<1e-5 and abs((p-z).imag/z.imag)<1e-5 and real<.001 and imag<.001
                and abs(delta["finer"].real)<abs(delta["ref"].real), "mesh or pressure discrepancy")
        result["convergence"][label] = dict(pressure_hz=[p.real,p.imag],pressure_defect_hz=abs(p-z),
                                           max_axis_real_hz=real,max_axis_relative_imag=imag)
        print(label,result["convergence"][label],flush=True)
    require(runtime == _runtime() and all(digest(p)==hashes[p.name] for p in scripts), "source drift")
    result["status"] = "LOCAL_JOINED_COMPARISONS_CHECKED"
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--generate",action="store_true")
    args = parser.parse_args()
    if args.output.exists() or args.output.is_symlink():
        parser.error("choose a new output")
    if args.generate:
        args.directory.mkdir(exist_ok=False)
        generate(args.directory)
    write_json(args.output,study(args.directory))
