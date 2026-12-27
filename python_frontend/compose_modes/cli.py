"""Local full-GR and finite-window Cowling research CLI."""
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
    from . import cowling_cli
    cowling_cli.add_arguments(sub.add_parser("cowling", allow_abbrev=False, help="Finite-window Cowling survey"))
    from . import sfho_spectrum as sfho
    sfho.add_arguments(sub.add_parser("sfho",allow_abbrev=False,help="Pinned SFHo cold npe spectra"))
    from . import reactive_cli
    reactive_cli.add_arguments(sub.add_parser("sfho-reactive",allow_abbrev=False,
                                                help="Finite-rate SFHo mode continuation"))
    reactive_cli.add_arguments(sub.add_parser("sfho-npemu",allow_abbrev=False,
                                                help="Isentropic two-channel SFHo modes"),
                               multicomponent=True)
    joined = sub.add_parser("sfho-joined", allow_abbrev=False,
                            help="Fixed equilibrium with a quadratic composition extension")
    reactive_cli.add_arguments(joined, multicomponent=True)
    joined.add_argument("--join-end", type=float, default=.115, help="Composition join end in fm^-3")
    joined.add_argument("--rate-end", type=float, default=.22, help="Mobility join end in fm^-3")
    a=p.parse_args(argv)
    if a.cmd in ("cowling","sfho","sfho-reactive","sfho-npemu","sfho-joined"):
        try:
            if a.cmd in ("sfho-reactive","sfho-npemu","sfho-joined"):
                return reactive_cli.run(a)
            return cowling_cli.run(a) if a.cmd=="cowling" else sfho.run(a)
        except (OSError,ValueError,RuntimeError,ArithmeticError) as e:
            print(json.dumps(dict(status="INVALID_CONTRACT_OR_ENV",reason=str(e)),allow_nan=False),file=sys.stderr)
            return 3
    try:
        if a.cmd=="source-receipt":
            v=checkout_receipt();write_json(a.output,v);print(json.dumps(v,allow_nan=False));return 0
        v=run_request(a.config,a.output_dir) if a.cmd=="run" else resume_run(a.run_dir) if a.cmd=="resume" else inspect_run(a.run_dir)
        print(json.dumps(v,allow_nan=False));return v["exit_code"]
    except (ContractError,BuildError,OSError,ValueError) as e:
        print(json.dumps(dict(status="INVALID_CONTRACT_OR_ENV",reason=str(e)),allow_nan=False),file=sys.stderr);return 3
if __name__=="__main__":raise SystemExit(main())
