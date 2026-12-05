"""Read back the saved center solution using the identical versioned background."""
import argparse,json,hashlib,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"G23_center"))
import audit_center as ac
from audit_center import c,cap,m
from regular_background import RegularBackground

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def decode(a):return np.array(a["real"])+1j*np.array(a["imag"])

def run(packets,folder,out):
    files=[p for p in sorted(folder.glob("BU?_L*_p*.json")) if not p.stem.endswith("_exterior")]
    assert len(files)==3
    load0,source0=cap.load_packet,c.source_map
    cache={}
    for p in files:
        d=json.loads(p.read_text());n=d["packet"]
        if n not in cache:cache[n]=RegularBackground(load0(packets,n),24,5)
        assert d["interpolation_identity"]==cache[n].identity
    def load(p,n):
        assert Path(p)==packets
        return cache[n]
    def source(bg,n,L,p):
        d=next(json.loads(f.read_text()) for f in files if json.loads(f.read_text())["packet"]==n and json.loads(f.read_text())["L"]==L)
        f=folder/d["exterior_path"];e=json.loads(f.read_text())
        assert sha(f)==d["exterior_sha256"] and bg.identity==d["interpolation_identity"]==e["interpolation_identity"]
        op=e["row"]["operators"]
        return dict(T=decode(op["corrected_inner_DtN"]),H=decode(op["inner_constraint_basis"]),
               TH=decode(op["restricted_inner_DtN"]),C=decode(op["projected_inner_gauge_map"]),modes=e["row"]["modes_order"])
    # Negative control: same packet hash but wrong interpolation identity.
    rejected=False
    try:
        old=load0(packets,"id_BU8_401")
        source(old,"id_BU8_401",4,None)
    except AssertionError:rejected=True
    assert rejected
    try:
        cap.load_packet=load;c.source_map=source
        # Prior direct evaluation routine; not the assembled residual matrices.
        rows=[];backgrounds={};controls=None
        for f in files:
            ac.check(packets,folder,out,pattern=f.name)
            v=json.loads(out.read_text());rows+=v["rows"];backgrounds.update(v["backgrounds"]);controls=v["polynomial_controls"]
        out.write_text(json.dumps(dict(rows=rows,backgrounds=backgrounds,polynomial_controls=controls),indent=2,allow_nan=False)+"\n")
    finally:
        cap.load_packet=load0;c.source_map=source0;c.chart_at=m.DEFAULT_CHART
    d=json.loads(out.read_text());d["old_identity_rejected"]=rejected
    d["identities"]={k:v.identity for k,v in cache.items()}
    out.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    q=argparse.ArgumentParser(description=__doc__)
    q.add_argument("packets",type=Path);q.add_argument("folder",type=Path);q.add_argument("output",type=Path)
    z=q.parse_args();run(z.packets,z.folder,z.output)
