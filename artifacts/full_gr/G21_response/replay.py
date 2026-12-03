"""Regenerate G21 research receipts from the two source datasets and one paper PDF."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
EQUILIBRIA = HERE.parent/"G21_cubic/equilibria"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def replay(archive, lfa, jc, run):
    run.mkdir(parents=True,exist_ok=False)
    env = dict(os.environ, PYTHONPATH=str(ROOT/"python_frontend"), OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    generated = run/"generated"
    def execute(script,args,log):
        with log.open("w") as stream:
            subprocess.run([sys.executable,script,*args],cwd=ROOT,env=env,stdout=stream,
                           stderr=subprocess.STDOUT,check=True)
    def compare(expected, actual):
        a,b = digest(expected),digest(actual)
        if a != b:
            raise ValueError(f"replay differs for {expected.relative_to(ROOT)}: {a} {b}")
        return {"file":str(expected.relative_to(ROOT)),"sha256":b}

    if digest(lfa)!="4ebe88a67d650637f95f2abaddf3cf0cbd3f566743e4a4c886c7743b13384dc4":
        raise ValueError("unrecognized LFA source")
    if digest(jc)!="ad68c0384f431cb9388d67f4d7050af749a266d83b5def41c1d1abc1fb0f7ad7":
        raise ValueError("unrecognized Chirenti–Jasiulek PDF")
    execute(EQUILIBRIA/"build_fields.py",[archive,generated,"--index",run/"index.json"],run/"build.log")
    receipts = [compare(EQUILIBRIA/"index.json",run/"index.json")]

    # Each task compares its output immediately. Dependent readers within a group
    # consume receipts whose identity was just checked against the checkout.
    groups = [
        [("centrifugal/circulation.py","response",[generated/"packets"]),
         ("centrifugal/kinetic.py","kinetic",[]),("centrifugal/joint.py","joint",[]),
         ("spectrum/weak_response.py","cubic_control",[])],
        [("centrifugal/pullback_check.py","pullback",[generated/"packets"])],
        [("spectrum/variational.py","results",[]),("spectrum/figure_projection.py","projected_figure",[lfa])],
        [("profile/invert_vorticity.py","results",[lfa]),("scalar/compliance.py","results",[])],
        [("metric/curvature.py","results",[]),("metric/mode_trace.py","trace",[]),
         ("metric/axial_projection.py","projection",[])],
        [("newtonian/euler_poisson.py","results",["--output"])],
        [("version/volume_sequence.py","results",[generated]),
         ("version/matched_volume.py","matched",[generated,run/"volume-work"]),
         ("version/figure_curves.py","figure",[jc,run/"version/matched.json"])]]
    def group(tasks):
        checked=[]
        for rel,label,inputs in tasks:
            directory=Path(rel).parent
            out=run/directory/(label+".json")
            out.parent.mkdir(exist_ok=True)
            execute(HERE/rel,[*inputs,out],out.with_suffix(".log"))
            checked.append(compare(HERE/directory/out.name,out))
        return checked
    with ThreadPoolExecutor(max_workers=4) as pool:
        for items in pool.map(group,groups):
            receipts.extend(items)
    (run/"replayed.json").write_text(json.dumps(receipts,indent=2)+"\n")
    print(f"{len(receipts)} JSON files reproduced byte-for-byte")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("g22_archive","lfa_source","jc_pdf","fresh_output"):
        parser.add_argument(name,type=Path)
    a=parser.parse_args()
    replay(a.g22_archive.resolve(),a.lfa_source.resolve(),a.jc_pdf.resolve(),a.fresh_output.resolve())
