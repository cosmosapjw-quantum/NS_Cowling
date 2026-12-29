"""Close the endpoint checks and test the archived law on two other central densities."""
import argparse
from pathlib import Path

import numpy as np

from validation.reference import gr_family as g
from validation.reference.kernel_experiment import require
from validation.reference.check_modal_kernel import publish


def identify(bg, t, star, info):
    gap = [[h, a+b] for h, a, b, _, _ in t.tolist()]
    seeds, profiles = {}, {}
    for window, step, orders in (([29., 45.], .5, [-5, -4]), ([46., 185.], 2., [-3, -2, -1])):
        survey = g.ss.identify_stratified(bg, window, inverse_gap=gap, step_hz=step,
                                          keep_profiles=True, base_intervals=2048)
        require(survey["status"] == "SIGNED_WINDOW_CHECKED"
                and [m["signed_order"] for m in survey["modes"]] == orders, "ambiguous orders")
        for m in survey["modes"]:
            profiles[m["label"]] = m.pop("profile")
            seeds[m["label"]] = m
    disk = g.ss._Disk(star, "frozen_composition", **info["controls"])
    key = info["star"]
    for label in g.LABELS:
        r = disk.locate(*g.WINDOWS[key][label], profiles)
        g.validate(r, key, label, None)
        ov = r["kinetic_overlap"]
        print("frozen", key, label, ov[label], flush=True)
        require(ov[label] > .97 and max(v for k, v in ov.items() if k != label) < .2,
                "confused mode identity")
        seeds[label] = dict(seed=seeds[label], frozen=r)
    return seeds


def compute(key, mesh):
    before = g.identity(__file__)
    bg, t, phi, star, info = g.material(key, mesh)
    u = g.old_law()
    if key == "A":
        result = g.run_pair(key, t, phi, star, info, u, repeat=True)
        require(result["comparison"]["agrees"] and result["repeat"]["agrees"],
                "one part per million not reproduced")
        original = g.read_json(g.PARENT/"endpoint.json")["levels"][int(mesh == "fine")]
        for side, x in result["sides"].items():
            ref = original["trials"]["design"][side]
            require(x["profile_sha256"] == ref["profile_sha256"], "archived profile")
            if mesh != "ray":
                for label in g.LABELS:
                    require(abs(g.validate(x["rows"][label], key, label, 1.) -
                                g.validate(ref["rows"][label], key, label, 1.)) < 1e-9,
                            "archived root")
        extra = {}
    else:
        modes = identify(bg, t, star, info)
        disk = g.adj.GradientDisk(star, t.tolist(), info["controls"])
        rows = []
        for label in g.LABELS:
            m = modes[label]
            z, h, y = [g.sample(disk, key, label, f) for f in (0., .5, 1.)]
            a, b, c = [q["omega_imag_rad_s"] for q in (z, h, y)]
            require(c < b < 0 and max(abs(a), abs(2*b-a-c)) < .001*abs(c)
                    and abs(m["frozen"]["frequency_hz"]-z["frequency_hz"]) < .001
                    and abs(z["frequency_hz"]-y["frequency_hz"]) < .01, "rate continuation")
            omega, jet, drift = disk.derivative(y)
            rows.append([jet.real@phi/omega.real, jet.imag@phi/omega.imag])
            m.update(branch=[z, h, y], slope_drift=drift)
        p = g.Model(bg, t, 4096).budget@phi
        matrix = np.asarray(rows)
        active = info["active"]
        require(np.all(p[:active] > 0) and not p[active:].any()
                and not matrix[:, :, active:].any(), "missing or spurious support")
        projection = dict(budget=p.tolist(), frequency=matrix[:, 0].tolist(),
                          decay=matrix[:, 1].tolist())
        extra = dict(modes=modes, projection=projection)
        result = g.run_pair(key, t, phi, star, info, u, geometry=disk)
    require(before == g.identity(__file__), "source drift")
    return dict(schema="ns_cowling.gr_transfer.v1", seed=None, inputs=before,
                info=info, trial=result, **extra)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key", choices=g.STARS)
    parser.add_argument("mesh", choices=g.MESH)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    publish(args.directory/f"{args.key}_{args.mesh}.json", lambda: compute(args.key, args.mesh))
