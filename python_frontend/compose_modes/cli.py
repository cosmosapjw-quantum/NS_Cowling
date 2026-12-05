"""Local full-GR research CLI, separate from compose-cowling v1."""
import argparse,json,sys
from pathlib import Path
from .contracts import ContractError
from .run import run_request,resume_run,inspect_run
from .provenance import checkout_receipt,BuildError
from compose_cowling._run_io import write_json

def main(argv=None):
    p=argparse.ArgumentParser(prog="compose-modes");sub=p.add_subparsers(dest="cmd",required=True)
    q=sub.add_parser("run");q.add_argument("--config",required=True);q.add_argument("--output-dir",required=True)
    for cmd in ("resume","inspect"):
        q=sub.add_parser(cmd);q.add_argument("--run-dir",required=True)
    q=sub.add_parser("source-receipt");q.add_argument("--output",required=True)
    a=p.parse_args(argv)
    try:
        if a.cmd=="source-receipt":
            v=checkout_receipt();write_json(a.output,v);print(json.dumps(v,allow_nan=False));return 0
        v=run_request(a.config,a.output_dir) if a.cmd=="run" else resume_run(a.run_dir) if a.cmd=="resume" else inspect_run(a.run_dir)
        print(json.dumps(v,allow_nan=False));return v["exit_code"]
    except (ContractError,BuildError,OSError,ValueError) as e:
        print(json.dumps(dict(status="INVALID_CONTRACT_OR_ENV",reason=str(e)),allow_nan=False),file=sys.stderr);return 3
if __name__=="__main__":raise SystemExit(main())
