"""Construct additional independent 401x201 backgrounds at the three locked spins."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from build_fields import ROOT, SPECS, load_inputs, run, sha


def main(archive,work,out):
    exes,models=load_inputs(archive,work)
    matrix=SPECS/"rotating_mode_matrix.json"
    spec=json.loads(matrix.read_text())
    L=math.sqrt(spec["model"]["K_km2"]/100)
    native=json.loads((Path(__file__).parent/"index.json").read_text())
    exact=work/"matched"
    exact.mkdir(exist_ok=True)
    def solve(args):
        model,target=args
        rows=sorted((r for r in native if r["model"].startswith(f"C{round(1000*model['compactness'])}_N401_")),key=lambda r:r["eta"])
        a=max((r for r in rows if r["eta"]<target),key=lambda r:r["eta"])
        b=min((r for r in rows if r["eta"]>target),key=lambda r:r["eta"])
        q0,e0=float(a["model"].split("_q")[1])/1e6,a["eta"]
        q1,e1=float(b["model"].split("_q")[1])/1e6,b["eta"]
        with TemporaryDirectory(dir=work) as tmp:
            path=Path(tmp)
            for i in range(10):
                q=q1+(target-e1)*(q1-q0)/(e1-e0)
                rec=run((model,401,q),path,exes,L,sha(matrix))
                if abs(rec["eta"]-target)<target*2e-7:
                    for ext in (".json",".npz"):
                        (path/(rec["model"]+ext)).replace(exact/(rec["model"]+ext))
                    return dict(**rec,target=target,axis_ratio=q,iterations=i+1)
                q0,q1,e0,e1=q1,q,e1,rec["eta"]
        raise RuntimeError(("unresolved spin",model["compactness"],target,e1))
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows=list(pool.map(solve,[(m,e) for m in models for e in spec["spins_eta"]]))
    out.write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("work",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    main(args.archive,args.work,args.output)
