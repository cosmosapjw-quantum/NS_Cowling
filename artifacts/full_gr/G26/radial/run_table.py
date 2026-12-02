"""Blind solver stage for Model A. Only physical coefficient arrays are inputs.

Use --variant radius with independently reconstructed 12.2 km inputs for
the radius sensitivity. Original comparison targets enter only in score_table.
"""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from compose_modes.superfluid_radial import CounterflowProfile,counterflow_fem


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("coeff_dir",type=Path)
    ap.add_argument("output",type=Path)
    ap.add_argument("--variant",choices=("nominal","radius"),default="nominal")
    args=ap.parse_args()
    rows=[]
    samples=0
    for T in (0,31600000,60000000):
        src=args.coeff_dir/f"model_A_T{T}.npz"
        with np.load(src) as data:
            if int(data["T"])!=T:
                raise ValueError("temperature mismatch")
            profile=CounterflowProfile(*(data[key] for key in ("x","h","B","Phi","Lambda")),
                                       outer="thermal" if data["thermal_edge"] else "crust")
            R=float(data["R_km"])
        for cells in ((64,128,256) if args.variant=="nominal" else (256,)):
            sol=counterflow_fem(profile,2,cells=cells,modes=3)
            samples+=6*cells
            rows.append(dict(T=T,cells=cells,dataset_sha256=sha256(src.read_bytes()).hexdigest(),
                             R_km=R,x_outer=profile.x[-1],outer=profile.outer,k=sol["k"].tolist(),
                             f_hz=(sol["k"]*299792.458/(2*np.pi*R)).tolist(),
                             x=sol["x"].tolist() if cells==256 else None,
                             U=sol["U"].T.tolist() if cells==256 else None,
                             interior_nodes=[int(np.count_nonzero(v[1:]*v[:-1]<0)) for v in sol["U"].T]))
            print(T,cells,sol["k"],flush=True)
    args.output.write_text(json.dumps(dict(variant=args.variant,quadrature_points=samples,cases=rows),
                                      indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
