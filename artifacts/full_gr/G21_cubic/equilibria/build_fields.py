"""Generate the physical G21 finite-rotation families with frozen RNSID."""
import argparse
import hashlib
import json
import math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tarfile

import numpy as np

from compose_modes.background_adapters import SCHEMA, FIELDS, UNIT, GAUGE, sha


ROOT = Path(__file__).resolve().parents[4]
SPECS = ROOT / "specs/full_gr"
ARCHIVE_SHA = "d69a60e8982f0eb04badb6c10c18672a2418a9c02f26546719391ac794cae657"
RATIOS = (.9945,.9985,.9996,.989,.978,.96,.92,.99725,.99925,1.)
MESHES = (401,201,101)


def load_inputs(archive, work):
    if sha(archive) != ARCHIVE_SHA:
        raise ValueError("unrecognized equilibrium archive")
    runs = json.loads((ROOT/"artifacts/full_gr/G22/run_receipts.json").read_text())["rows"]
    exes = {}
    with tarfile.open(archive) as tar:
        for ns in MESHES:
            name = f"id_{ns}_{(ns+1)//2}/rnsid"
            sha_exp = next(r["binary_sha256"] for r in runs if r["id"] == f"id_BU4_{ns}")
            data = tar.extractfile("build/"+name).read()
            if hashlib.sha256(data).hexdigest() != sha_exp:
                raise ValueError(name)
            exe = work/f"rnsid_{ns}"
            exe.write_bytes(data)
            exe.chmod(0o700)
            exes[ns] = (exe,sha_exp)
    models = json.loads((ROOT/"artifacts/full_gr/G23_development/spin/sequence_response.json").read_text())
    return exes, [m["background"] for m in models["models"]]


def run(case, out, exes, length, mat_hash):
    model, ns, ratio = case
    rho0c = math.expm1(model["h"])/200.
    stem = f"C{round(1000*model['compactness'])}_N{ns}_q{round(ratio*1e6):06}"
    exe, exe_sha = exes[ns]
    argv = ["-r",str(rho0c),"-a",str(ratio),"-k","100","-g","2","-e","1e-10","-u"]
    proc = subprocess.run([exe,*argv],capture_output=True,timeout=120,check=True,cwd=exe.parent)
    lines = proc.stdout.splitlines()
    assert lines.count(b"G22ID_END")==1
    g = list(map(float,next(x for x in lines if x.startswith(b"G22ID_GLOBAL ")).split()[1:]))
    ec,hc,q,re,Re,M,Mb,J,om,ok,oe,tw = g
    assert abs(hc-model["h"])<1e-12 and abs(q-ratio)<1e-12
    nm = (ns+1)//2
    raw = np.loadtxt((x[11:] for x in lines if x.startswith(b"G22ID_GRID "))).reshape(ns,nm,11)
    fields = {"s":raw[:,0,0],"mu":raw[0,:,1],**dict(zip(FIELDS, raw.transpose(2,0,1)[2:]))}
    assert np.max(abs(fields["Omega_local"]-om))<1e-12
    packet=out/(stem+".npz")
    np.savez_compressed(packet,**fields)
    meta = dict(schema=SCHEMA,model_id=stem,provider="RNSID",units=UNIT,gauge=GAUGE,
                radius_definition="isotropic_equatorial_coordinate_radius", shape=[ns,nm],
                length_unit_km=length,K=100.,rho0_c=rho0c,central_h=hc,law="uniform",Ahat=None,
                packet=packet.name,packet_sha256=sha(packet),source_commit="50c2da7098657c94234cd4d791dc6cf8a38c2964",
                source_raw_sha256=hashlib.sha256(proc.stdout).hexdigest(),binary_sha256=exe_sha,
                matrix_sha256=mat_hash,argv=argv,
                globals=dict(M=M,Mb=Mb,J=J,Re=Re,re=re,Omega=om,Omega_c=om,Omega_e=om,OmegaK=ok,
                             TW=tw,Qraw=None,grv2=None,grv3=None,axis_ratio=q),
                spherical_C=model["compactness"], spherical_radius_km=model["radius_km"],
                eta=(om*model["radius_km"]/length)**2/model["compactness"])
    result=out/(stem+".json")
    result.write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")
    print(stem,meta["eta"],flush=True)
    return dict(model=stem,packet=meta["packet_sha256"],manifest=sha(result),
                raw=meta["source_raw_sha256"],eta=meta["eta"])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("work",type=Path)
    parser.add_argument("--index",type=Path)
    args=parser.parse_args()
    args.work.mkdir(exist_ok=True,parents=True)
    out=args.work/"packets"
    out.mkdir(exist_ok=True)
    exes,models=load_inputs(args.archive,args.work)
    filename=SPECS/"rotating_mode_matrix.json"
    length=math.sqrt(json.loads(filename.read_text())["model"]["K_km2"]/100)
    cases=[(model,ns,q) for ns in MESHES for q in RATIOS for model in models]
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows=list(pool.map(lambda c:run(c,out,exes,length,sha(filename)),cases))
    if args.index:
        args.index.write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
