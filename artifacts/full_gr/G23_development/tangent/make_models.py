"""Run hash-locked G22 RNSID observers for an axis-ratio derivative at BU4."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
RATIOS = (.792, .796, .798, .800, .802, .804, .808)


def make(scratch, source, meshes=(201,401)):
    source = Path(source).resolve()
    scratch = Path(scratch).resolve()
    scratch.mkdir(exist_ok=True,parents=True)
    receipts=json.loads((HERE.parents[1]/"G22"/"run_receipts.json").read_text())["rows"]
    def run(pair):
        ns,ratio=pair
        nm=(ns+1)//2
        exe=source/f"id_{ns}_{nm}"/"rnsid"
        expected=next(row for row in receipts if row["id"]==f"id_BU4_{ns}")
        sha=lambda content: hashlib.sha256(content).hexdigest()
        assert sha(exe.read_bytes())==expected["binary_sha256"]
        job=scratch/f"BU4_{ns}_{ratio:.3f}"
        job.mkdir(exist_ok=True)
        argv=["-r",".00128","-a",f"{ratio:.3f}","-k","100","-g","2","-e","1e-10","-u"]
        proc=subprocess.run([exe,*argv],cwd=job,stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                            timeout=120,check=True)
        lines=proc.stdout.splitlines(); assert lines.count(b"G22ID_END")==1
        glob=next(line.split()[1:] for line in lines if line.startswith(b"G22ID_GLOBAL "))
        arr=np.array([line.split()[1:] for line in lines if line.startswith(b"G22ID_GRID ")],dtype=float)
        assert arr.shape==(ns*nm,11)
        arr=arr.reshape(ns,nm,11);g=np.array(glob,float)
        assert abs(g[2]-ratio)<1e-12 and g[5]>0 and g[7]>0
        np.savez_compressed(job/"mesh.npz",fields=arr[:,:,2:],s=arr[:,0,0],mu=arr[0,:,1],globals=g)
        return dict(ns=ns,nm=nm,axis_ratio=ratio,raw_sha256=sha(proc.stdout),
                    binary_sha256=expected["binary_sha256"],argv=argv,
                    global_values=g.tolist())
    with ThreadPoolExecutor(max_workers=2) as pool:
        rows=list(pool.map(run,[(ns,q) for ns in meshes for q in RATIOS]))
    (scratch/"runs.json").write_text(json.dumps(rows,indent=2)+"\n")

if __name__=="__main__":
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument("build",type=Path);args.add_argument("scratch",type=Path)
    p=args.parse_args();make(p.scratch,p.build)
