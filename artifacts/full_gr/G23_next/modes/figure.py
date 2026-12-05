"""Recover the BU frequency sequence directly from the vector source of GK08."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
import numpy as np
from pressure import sha

PDF_SHA = "3efaf3d361e0a52493afc83a7e4096aced8a28ebcadf095d460d3d0c98e9eea9"


def read_paths(pdf):
    if sha(pdf)!=PDF_SHA:
        raise ValueError("wrong Gaertig-Kokkotas arXiv PDF")
    with tempfile.TemporaryDirectory() as work:
        svg=Path(work)/"page14.svg"
        subprocess.run(["mutool","draw","-F","svg","-o",Path(work)/"page%d.svg",pdf,"14"],
            check=True,capture_output=True)
        root=ET.parse(svg).getroot()
    # Fig.11 left absolute frequencies. BU is black circles. Identify the
    # two centerline polylines rather than the surrounding Bezier markers.
    paths=[]
    for p in root.iter():
        d=p.get("d","")
        if p.get("stroke")!="#000000" or p.get("transform")!="matrix(196.31124,0,0,-196.31124,63.792,364.45)":
            continue
        if not re.fullmatch(r"M[0-9. ]+",d) or len(d)<100:
            continue
        coords=np.array([float(x) for x in d[1:].split()]).reshape(-1,2)
        if len(coords)!=17 or np.any(np.diff(coords[:,0])<=0):
            continue
        paths.append(coords)
    if len(paths)!=2:
        raise ValueError("could not identify two BU centerlines")
    # Tick axes given in original normalized source coordinates:
    # x=.15,.4,.65,.9,1.15 -> spin=0,.5,1,1.5,2 kHz;
    # y=.15,.325,.5,.675,.85 -> f=0,1,2,3,4 kHz.
    paths.sort(key=lambda p:p[-1,1],reverse=True)  # counter, co
    if not np.array_equal(paths[0][:,0],paths[1][:,0]):
        raise ValueError("different sampled spin sequences")
    return np.column_stack(((paths[0][:,0]-.15)*2000.,
        (paths[0][:,1]-.15)*4000./.7,(paths[1][:,1]-.15)*4000./.7))


def main(pdf, pressure, track, output):
    p=read_paths(pdf)
    rows=[]
    # Compare all five locked equilibria to literature data after selection.
    for model in json.loads(pressure.read_text())["rows"]:
        spin=model["spin_hz"]
        vals=np.array([r["sigma_hz"] for r in model["runs"][-1]["modes"]])
        data=np.interp(spin,p[:,0],p[:,1])
        ref=np.array((-data,np.interp(spin,p[:,0],p[:,2])))
        rows.append(dict(model=model["model"],spin_hz=spin,
            computed_sigma_hz=vals.tolist(),reference_sigma_hz=ref.tolist(),
            difference_hz=(vals-ref).tolist(),
            reference_inertial_hz=(ref+2*spin).tolist()))
    # The prograde transport has competing branches. Keep all degree tracks.
    for r in json.loads(track.read_text())["rows"]:
        if r["axis_ratio"] not in (.6,.62,.64) or r["resolution"]!=401:
            continue
        spin=r["spin_hz"]
        vals=np.array([x["sigma_hz"] for x in r["modes"]])
        ref=np.array((-np.interp(spin,p[:,0],p[:,1]),np.interp(spin,p[:,0],p[:,2])))
        rows.append(dict(model=r["model"],degree=r["degree"],spin_hz=spin,
            computed_sigma_hz=vals.tolist(),reference_sigma_hz=ref.tolist(),
            difference_hz=(vals-ref).tolist()))
    out=dict(source="Gaertig & Kokkotas, arXiv:0809.0629v1 Fig.11 absolute-frequency BU black circle centerlines, sampled 17 points",
        pdf_sha256=PDF_SHA,coordinate_rounding_hz={"spin":.2,"frequency":4./7},
        source_points_hz=p.tolist(),comparison=rows)
    output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(rows[:5])


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    for n in ("pdf","pressure","track","output"):a.add_argument(n,type=Path)
    r=a.parse_args();main(r.pdf,r.pressure,r.track,r.output)
