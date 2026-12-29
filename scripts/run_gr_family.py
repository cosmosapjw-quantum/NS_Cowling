"""Run, resume or verify the pinned three-star outgoing GR experiment."""
import argparse
import fcntl
import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    # Prefer the package over the adjacent legacy compose_cowling.py launcher.
    sys.path[:0] = [str(ROOT/"python_frontend"), str(ROOT),
                    str(ROOT/"python_frontend/tests/full_gr")]

import numpy as np

from compose_cowling._run_io import digest, digest_obj, read_json, write_json
from compose_eos.artifact import build_key, python_identity
from compose_eos.stellar_cowling_native import _native_library
from validation.reference import audit_shared_law as audit, check_gr_direct as direct
from validation.reference import check_gr_transfer as transfer, check_shared_constraints as variants
from validation.reference import check_shared_law as shared, gr_family as g
from validation.reference.kernel_experiment import require


def identity():
    lib = Path(_native_library()._name)
    scripts = [Path(__file__), *(Path(p.__file__) for p in
               (audit, direct, transfer, variants, shared, shared.lp, g, g.tol, g.adj))]
    star = read_json(g.high.PRIOR)["star"]
    sources = {p.name: digest(p) for p in scripts}
    sources.update({k: digest(ROOT/k) for k in star["inputs_sha256"]})
    return digest_obj(dict(sources=sources, parent=g.identity(__file__), python=python_identity(),
                           native=build_key(lib), library=digest(lib), seed=None))


def checkpoint(path, key, make):
    """A published file and its matching receipt are both required for reuse."""
    lock = path.with_name("."+path.name+".lock")
    receipt = path.with_name("."+path.name+".verified")
    with os.fdopen(os.open(lock, os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW, 0o600), "r+") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        require(not path.is_symlink() and not receipt.is_symlink(), "indirect result path")
        if path.exists():
            require(path.is_file() and receipt.is_file() and
                    read_json(receipt) == dict(key=key, sha256=digest(path)), "stale checkpoint")
            read_json(path)
            return "reused"
        with TemporaryDirectory(dir=path.parent, prefix=".stage-") as tmp:
            result = make()
            staged = Path(tmp)/path.name
            write_json(staged, result)
            require(read_json(staged) == result, "serialization mismatch")
            # A crash before publication leaves no successful result. The
            # receipt can be regenerated if its corresponding file is absent.
            write_json(receipt, dict(key=key, sha256=digest(staged)))
            os.link(staged, path)
            fd = os.open(path.parent, os.O_DIRECTORY | os.O_RDONLY)
            try:
                os.fsync(fd)
            finally:
                os.close(fd)
        return "created"


def plan(d):
    for key in g.STARS:
        for mesh in g.MESH:
            yield f"{key}_{mesh}.json", lambda k=key, m=mesh: transfer.compute(k, m)
    for stars in shared.SETS:
        yield f"fit_{stars}.json", lambda s=stars: shared.fit(d, s)
    yield "variants.json", lambda: variants.generate(d)
    for key in g.STARS:
        for mesh in g.MESH:
            yield f"shared_{key}_{mesh}.json", lambda k=key, m=mesh: shared.replay(d, k, m)
    for key in ("B", "C"):
        yield f"direct_{key}.json", lambda k=key: direct.generate(d, k)
    yield "audit.json", lambda: audit.audit(d)


def run(directory):
    start = identity()
    chain = {}
    for name, make in plan(directory):
        def checked():
            result = make()
            require(identity() == start and all(digest(directory/k) == h for k, h in chain.items()),
                    "execution inputs changed")
            return result
        key = digest_obj(dict(source=start, name=name, files=chain))
        status = checkpoint(directory/name, key, checked)
        chain[name] = digest(directory/name)
        print(status, name, chain[name], flush=True)
    require(identity() == start and all(digest(directory/k) == h for k, h in chain.items()),
            "inputs changed during resume")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("run", "verify"))
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    d = args.directory.resolve(strict=True)
    require(d.is_dir(), "choose an existing directory")
    with np.errstate(over="raise", divide="raise", invalid="raise"):
        if args.action == "run":
            require(not d.is_relative_to(ROOT), "use a private directory outside the checkout")
            run(d)
        else:
            report = audit.audit(d)
            require(report == read_json(d/"audit.json"), "archived audit mismatch")
            print(report["status"], digest(d/"audit.json"))


if __name__ == "__main__":
    main()
