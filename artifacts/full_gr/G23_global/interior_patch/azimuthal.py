"""Additional finite-patch azimuthal sectors and frequency reversal identity."""
import argparse
import json
from pathlib import Path
import numpy as np

from patch import old, Point, assemble


def main(packets,output):
    bg=old.Background(old.load_packet(packets,"id_BU8_401"))
    X=np.array([.37,.83])
    W=.73+.12j
    step=.0125
    p=Point(bg,X,step)
    rows=[]
    for m in (0,1,2):
        pos=p.blocks(W,m)
        neg=p.blocks(-W.conjugate(),-m)
        rel=[float(np.linalg.norm(a.conj()-b)/max(1.,np.linalg.norm(a))) for a,b in zip(pos,neg)]
        row=dict(m=m,reversal_relative=rel)
        if m<2:
            row["patch"]=assemble(bg,5,m,W,step,diagnostic=True)
        rows.append(row)
        print(m,rel,flush=True)
    output.write_text(json.dumps(dict(scope="BU8 finite interior rectangle; real background Fourier sign reversal, m=0,1 descriptor controls",rows=rows),
                                indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();main(a.packets,a.output)
