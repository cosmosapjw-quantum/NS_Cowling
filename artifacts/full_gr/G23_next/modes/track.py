"""Compare independent spin-continuation tracks and near-Kepler grid effects."""
import argparse
import json
from pathlib import Path

from pressure import one, shape, defect, geometry, EquilibriumAdapter, sha, C_LIGHT, ROOT
import numpy as np


def pathlist(packets, generated, receipt):
    records = json.loads(receipt.read_text())
    index = {r["model_id"]:r["manifest_sha256"] for r in json.loads(
        (ROOT/"artifacts/full_gr/G22/packet_index.json").read_text())}
    known = ["id_BU0_401","rns_slow1_401","rns_slow2_401","id_BU4_401","id_BU8_401"]
    paths = [(packets/(k+".json"),index[k]) for k in known]
    paths.extend((generated/(r["model"]+".json"),r["manifest"]) for r in records)
    for p,digest in paths:
        if sha(p)!=digest: raise ValueError("manifest identity mismatch: "+str(p))
    return paths


def main(packets, generated, receipt, output):
    paths = pathlist(packets,generated,receipt)
    mainseq=[]; controls=[]
    for p,_ in paths:
        source=json.loads(p.read_text())
        q=source["globals"]["axis_ratio"]
        n=source["shape"][0]
        if n==401: mainseq.append((q,p))
        else: controls.append((q,n,p))
    mainseq.sort(reverse=True)
    rows=[]
    tracks={}
    for degree,q in [(8,44),(10,50),(12,56)]:
        prev=None; configs={}
        for ratio,path in mainseq:
            bg=EquilibriumAdapter.load(path,interpolation="parity_even")
            result,modes,pt=one(bg,degree,q,prev)
            if prev is not None:
                result["spin_transport_overlap_sq"]=[x["overlap_sq"] for x in result["modes"]]
            prev=[r["profile"] for r in modes]
            configs[ratio]=(result,modes,pt)
            rows.append(dict(model=path.stem,axis_ratio=ratio,resolution=401,
                spin_hz=bg.Oc*C_LIGHT/(2*np.pi*bg.L),
                manifest_sha256=sha(path),packet_sha256=bg.manifest["packet_sha256"],**result))
            if (ratio <= .65) or ratio==1:
                print(degree,ratio,[round(x["inertial_hz"],3) for x in result["modes"]],
                      [round(x["overlap_sq"],4) for x in result["modes"]],flush=True)
        tracks[degree]=configs
    for ratio,n,p in sorted(controls):
        bg=EquilibriumAdapter.load(p,interpolation="parity_even")
        pt=geometry(bg,50)
        previous=tracks[10][ratio][1]
        prev=[shape(pt,r["coeff"],10) for r in previous]
        result,modes,pt=one(bg,10,50,prev)
        rows.append(dict(model=p.stem,axis_ratio=ratio,resolution=n,
                spin_hz=bg.Oc*C_LIGHT/(2*np.pi*bg.L),
                manifest_sha256=sha(p),packet_sha256=bg.manifest["packet_sha256"],**result))
    output.write_text(json.dumps(dict(scope="same central density and physical EOS, branch profile transport, finite Cowling",
        rows=rows),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("packets","generated","receipt","output"):p.add_argument(n,type=Path)
    a=p.parse_args(); main(a.packets,a.generated,a.receipt,a.output)
