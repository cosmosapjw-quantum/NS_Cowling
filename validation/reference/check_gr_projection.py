"""Transfer a Cowling nuisance projection to independent radiating g1 disks."""
import argparse
from pathlib import Path

from compose_cowling._run_io import digest, read_json, write_json
from compose_modes import prepare_joined, same_star as ss
from compose_modes.cowling_cli import _runtime
from validation.reference import check_joined_gr as gr
from validation.reference import radiative_reactions as rr


def evaluate(join, rate):
    bg, profile, meta = prepare_joined(.55, response_points=1025, join_end=join, rate_end=rate)
    gap = [[h, u+v] for h, u, v, _, _ in profile]
    eos = ss._SFHo(bg, gap, dict(meta["star"], response_sha256=ss.digest(gap)))
    eos.kind = "sfho_joined"
    eos.identity = ss.digest(dict(thermodynamics=eos.identity, kind=eos.kind, gap=gap))
    eos.breaks = tuple(float(h) for h in bg.eos.knots if h < bg.h_c)
    star = ss.solve_background(eos, central_h=bg.h_c, rtol=1e-10/3, max_step_h=.001,
                               r0_km=.001/3)
    ss._require(abs(star.mass_geom_km/bg.mass_geom_km-1) < 2e-7 and
                abs(star.radius_km/bg.radius_km-1) < 2e-7, "TOV disagreement")
    disk = gr.JoinedDisk(star, profile, dict(ss._CONTROLS[2], chart="V"))
    samples = []
    for fraction in gr.FRACTIONS:
        r = disk.sample(fraction, "g1", window=gr.WINDOWS["g1"])
        ss._require(r["count"] == 1 and 0 <= r["stage_bound"] < 1
                    and 0 <= r["outgoing_mismatch"] < 2e-6
                    and 0 <= r["svd_relative"] < 1e-7 and 0 <= r["moment_rank_ratio"] <= 1e-4
                    and abs(r["frequency_hz"]-171.59) < .8, "unstable disk")
        samples.append(dict(fraction=fraction, **r))
    z, h, y = (r["omega_imag_rad_s"] for r in samples)
    ss._require(y < h < 0 and abs(z) < .001*abs(y) and abs(2*h-z-y) < .001*abs(y),
                "unresolved damping")
    return dict(join_end=join, rate_end=rate, profile_sha256=meta["profile_sha256"],
                matrix_sha256=meta["matrix_sha256"], samples=samples)


def run():
    ref = Path(__file__).resolve().parents[2]/"docs/production/joined_gr_20261227.json"
    files = (Path(__file__), Path(gr.__file__), Path(rr.__file__), ref)
    hashes = {p.name: digest(p) for p in files}
    runtime = _runtime()
    base = read_json(ref)
    ss._require(base["sources_sha256"] == runtime["sources_sha256"]
                and base["status"] == "LOCAL_JOINED_POLES_CHECKED"
                and all(hashes[k] == v for k,v in base["scripts"].items()), "GR reference mismatch")
    variants = {}
    for key, j, r in (("inner", .1125, .22), ("outer", .1175, .22),
                      ("midway", .115, .205), ("crossed2", .1175, .205)):
        variants[key] = evaluate(j, r)
        a = variants[key]["samples"][-1]
        print(key, a["frequency_hz"], a["omega_imag_rad_s"], flush=True)
    ss._require(runtime == _runtime() and all(digest(p) == hashes[p.name] for p in files),
                "input drift")
    return dict(reference=hashes, sources_sha256=runtime["sources_sha256"],
                python=runtime["python"], variants=variants, seed=None,
                ell=2, m=0, branch="g1", controls=2, response_points=1025)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    path = parser.parse_args().output
    if path.is_symlink() or path.exists():
        parser.error("choose a fresh output")
    write_json(path, run())
