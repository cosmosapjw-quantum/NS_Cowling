"""Generate intermediate points of the same central-density BU sequence."""
import argparse
import json
from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent/"G21_cubic/equilibria"))
from build_fields import load_inputs, run
from compose_modes.background_adapters import sha

RATIOS = (.95,.90,.85,.75,.70,.66,.64,.62,.61,.605)
EXTRA_BU8_MESHES = (101,201)


def main(archive, known_packets, work, output):
    work.mkdir(parents=True,exist_ok=True)
    folder = work/"packets"
    folder.mkdir(exist_ok=True)
    exes,_ = load_inputs(archive,work)
    m = json.loads((known_packets/"id_BU0_401.json").read_text())
    C = m["globals"]["M"]/m["globals"]["Re"]
    model = dict(h=m["central_h"],compactness=C,
        radius_km=m["globals"]["Re"]*m["length_unit_km"])
    jobs = [(model,401,q) for q in RATIOS]
    jobs += [(model,ns,q) for ns in EXTRA_BU8_MESHES for q in (.62,.61,.605,.6)]
    with ThreadPoolExecutor(max_workers=2) as pool:
        rows = list(pool.map(lambda case: run(case,folder,exes,m["length_unit_km"],m["matrix_sha256"]),jobs))
    output.write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("archive","known_packets","work","output"):
        p.add_argument(n,type=Path)
    a=p.parse_args(); main(a.archive,a.known_packets,a.work,a.output)
