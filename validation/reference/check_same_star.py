"""Recompute two local SFHo pole comparisons into a new JSON receipt."""
import argparse
from pathlib import Path

from compose_cowling._run_io import digest, write_json
from compose_modes.cowling_cli import _runtime
from compose_modes.same_star import compare_sfho_poles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    target = parser.parse_args().output
    if target.exists():
        parser.error("use a new receipt path")
    runtime = _runtime()
    script = digest(__file__)
    results = {key: compare_sfho_poles(key) for key in ("equilibrated", "frozen_composition")}
    if _runtime() != runtime or digest(__file__) != script:
        raise RuntimeError("source or runtime changed during comparison")
    write_json(target, dict(schema="ns_cowling.same_star_review.v1", seed=None,
                            sources_sha256=runtime["sources_sha256"], python=runtime["python"],
                            script_sha256=script, results=results))
    for key, result in results.items():
        print(key, result["status"], result["reason"])
    return int(any(q["status"] != "LOCAL_FREQUENCIES_CHECKED" for q in results.values()))


if __name__ == "__main__":
    raise SystemExit(main())
