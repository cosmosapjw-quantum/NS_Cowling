"""Local, content-addressed research entry points. All outputs default to references."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
from compose_eos.api import normalize_artifact
from compose_eos.artifact import atomic_json,admit_large
from .solver import cell_artifact,CELL_DEFAULTS

def parse_namelist(path):
    """Read the archived one-assignment-per-line cell_solve precision format.
    Reject unfamiliar syntax rather than silently discarding a physical option.
    """
    fields={}
    lines=Path(path).read_text().strip().splitlines()
    if lines[0].strip().lower()!="&precision" or lines[-1].strip()!="/":
        raise ValueError("Expected precision namelist")
    for line in lines[1:-1]:
        if not line.strip():continue
        key,sep,value=line.strip().partition("=")
        key=key.strip().lower();value=value.strip().rstrip(",")
        if not sep or key in fields:raise ValueError("Ambiguous namelist entry: "+line)
        if key in ("table_path","task"):
            if not (value.startswith("'") and value.endswith("'")):raise ValueError(line)
            fields[key]=value[1:-1];continue
        if key not in CELL_DEFAULTS:raise ValueError("Unsupported archived option: "+key)
        default=CELL_DEFAULTS[key]
        if isinstance(default,bool):
            if value.lower() not in (".true.",".false."):raise ValueError(line)
            v=value.lower()==".true."
        elif isinstance(default,str):
            if not (value.startswith("'") and value.endswith("'")):raise ValueError(line)
            v=value[1:-1]
        elif isinstance(default,int):v=int(value)
        elif isinstance(default,list):v=[float(x.replace("D","E").replace("d","e")) for x in value.split(",")]
        else:v=float(value.replace("D","E").replace("d","e"))
        fields[key]=v
    return fields

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=["normalize","coefficients","star","spectrum","shot","mode"])
    p.add_argument("input",type=Path,help="CompOSE directory for normalize; normalized CSV or CompOSE directory for cells")
    g=p.add_mutually_exclusive_group()
    g.add_argument("--options",type=Path,help="JSON with native cell options")
    g.add_argument("--namelist",type=Path,help="Archived precision namelist; table_path and task replaced by explicit arguments")
    p.add_argument("--receipt",type=Path,help="Optional small JSON reference file")
    p.add_argument("--order",type=int,help="Radial order for mode, 0=f, n>0=p_n")
    p.add_argument("--bracket-hz",type=float,nargs=2,metavar=("LOW","HIGH"))
    a=p.parse_args(argv)
    if a.stage=="mode":
        if a.order is None or a.bracket_hz is None:
            p.error("mode requires --order and --bracket-hz LOW HIGH")
    elif a.order is not None or a.bracket_hz is not None:
        p.error("--order and --bracket-hz are exclusive to mode")
    opts=json.loads(a.options.read_text()) if a.options else parse_namelist(a.namelist) if a.namelist else {}
    opts.pop("table_path",None);opts.pop("task",None)
    if a.stage=="normalize":
        if opts:raise ValueError("normalize has no cell options")
        art=normalize_artifact(a.input)
    else:
        table=a.input;upstream=None
        if table.is_dir():
            raw=normalize_artifact(table);table=raw.path/"normalized.csv";upstream=raw.manifest["key"]
        art=cell_artifact(table,a.stage,opts,upstream,order=a.order,bracket_hz=a.bracket_hz)
    result={"stage":art.manifest["stage"],"key":art.manifest["key"],"reused":art.reused,
            "manifest":str(art.path/"manifest.json"),"files":{k:art.ref(k) for k in art.manifest["files"]}}
    if a.stage=="mode":
        result["mode"]=json.loads((art.path/"result.json").read_text())["mode"]
    if a.receipt:atomic_json(a.receipt,result)
    print(json.dumps(result,indent=2))
    return 0

if __name__=="__main__":raise SystemExit(main())
