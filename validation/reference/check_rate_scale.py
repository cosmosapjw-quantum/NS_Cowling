"""Controls for a common uncertainty in all proper reaction rates."""
import argparse
from pathlib import Path

from compose_cowling._run_io import digest, read_json, write_json
from compose_eos.artifact import digest as profile_hash
from compose_modes import continue_matrix, prepare_joined
from compose_modes.cowling_cli import _runtime
from validation.reference.check_matched_rates import require


def run(directory, key, factor):
    runtime = _runtime()
    path = directory/(key+".json")
    ref = digest(path)
    script = digest(__file__)
    base = read_json(path)
    meta = base["source_model"]
    bg, profile, src = prepare_joined(meta["star"]["density_fm3"], response_points=1025,
                                      join_end=meta["composition_partition_fm3"][1],
                                      rate_end=meta["mobility_partition_fm3"][1])
    require(runtime == base["runtime"] and meta == src and profile == base["response"]["profile"],
            "inconsistent base")
    shifted = [[h, d1, d2, factor*b1, factor*b2] for h, d1, d2, b1, b2 in profile]
    result = continue_matrix(bg, [44.,190.], profile=shifted, interpolation="measure")
    require(result["status"] == "LOCAL_REACTION_PATH_CHECKED" and
            result["seed_window"] == base["seed_window"], "changed frozen seeds")
    require(digest(path) == ref and digest(__file__) == script and _runtime() == runtime, "drift")
    return dict(parent=key, parent_sha256=ref, factor=factor, profile_sha256=profile_hash(shifted),
                script_sha256=script, modes=result["modes"], seed=None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    directory = parser.parse_args().directory
    for key in ("fine", "crossed2", "transfer", "transfer_both"):
        path = directory/("scale_"+key+".json")
        if path.exists() or path.is_symlink():
            parser.error("choose fresh outputs")
        result = run(directory, key, 1.1)
        print(key, result["modes"][-1], flush=True)
        write_json(path, result)
