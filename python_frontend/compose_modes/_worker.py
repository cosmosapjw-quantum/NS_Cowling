"""One isolated physical case. Parent verifies result and byte identities."""
import sys,resource
from pathlib import Path
from .api import execute_case
from .contracts import load_json,canonical_bytes
from .provenance import runtime_identity,environment_identity
from compose_cowling._run_io import write_json

def main():
    resource.setrlimit(resource.RLIMIT_AS,(2**31,2**31))
    req=load_json(Path(sys.argv[1]).read_bytes())
    if runtime_identity()!=req["source"] or environment_identity()!=req["environment"]:
        raise RuntimeError("worker source/environment drift")
    r=execute_case(req["case"],req["build"])
    if runtime_identity()!=req["source"]:raise RuntimeError("source changed during worker")
    write_json(sys.argv[2],r.as_dict())
    return 0
if __name__=="__main__":raise SystemExit(main())
