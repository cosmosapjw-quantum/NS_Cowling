"""Rebuild finite tensor exterior and center/collar on one versioned background."""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"G23_center"))
import center as m
from center import cap,c
from regular_background import RegularBackground

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def decode(a):return np.array(a["real"])+1j*np.array(a["imag"])

def run(packets,name,out,L,n,p,cut):
    base=cap.load_packet(packets,name);bg=RegularBackground(base,24,5)
    label=out.stem;exterior=out.with_name(label+"_exterior.json")
    row=cap.shell(bg,"star",m.AZ,L,21,3.5,m.W,save_operators=True)
    data=dict(packet=name,packet_sha256=bg.manifest["packet_sha256"],interpolation_identity=bg.identity,
              base_identity=base.identity,parameters=bg.params,step=.006,row=row)
    exterior.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    print("new exterior",name,L,bg.identity,row["corrected_boundary"]["offgrid_two_sided"],flush=True)
    op=row["operators"]
    ext=dict(T=decode(op["corrected_inner_DtN"]),H=decode(op["inner_constraint_basis"]),
             TH=decode(op["restricted_inner_DtN"]),C=decode(op["projected_inner_gauge_map"]),
             modes=row["modes_order"],source="fresh same-identity regular background exterior")
    # Inject only the two data dependencies of the locked center driver.
    # No original module files or default adapter are modified.
    load0,source0=cap.load_packet,c.source_map
    def load(p0,n0):
        assert Path(p0)==packets and n0==name
        return bg
    def source(b0,n0,L0,path):
        assert b0 is bg and n0==name and L0==L
        assert json.loads(exterior.read_text())["interpolation_identity"]==b0.identity
        return ext
    try:
        cap.load_packet=load;c.source_map=source
        m.run(packets,name,L,n,p,out,cut)
    finally:
        cap.load_packet=load0;c.source_map=source0;c.chart_at=m.DEFAULT_CHART
    d=json.loads(out.read_text())
    d.update(interpolation_identity=bg.identity,base_identity=base.identity,parameters=bg.params,
             exterior_path=exterior.name,exterior_sha256=sha(exterior),
             note="Same manufactured target and inherited residual weights; changed metric interpolant and self-consistently recomputed sources and exterior.")
    out.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
    # Actual saved raw coefficients and the exterior matrix relation.
    with np.load(out.with_suffix(".npz"),allow_pickle=False) as z:
        y=z["collar_gap"];K=ext["T"].shape[0]
        _,D,_=cap.cheb(n,0.,1.)
        U=y[-n*K:].reshape(n,K);u=U[-1];du=D[-1]@U/c.DEPTH
        a0=ext["H"].conj().T@u
        check=dict(trace=float(np.linalg.norm(u-ext["H"]@a0)),
                   derivative=float(np.linalg.norm(du-ext["TH"]@a0)),
                   projector=float(np.linalg.norm(ext["C"]@ext["H"])),
                   restricted_map=float(np.linalg.norm(ext["T"]@ext["H"]-ext["TH"])))
    d["same_identity_exterior_readback"]=check
    out.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
    print("same identity readback",name,L,check,flush=True)

if __name__=="__main__":
    q=argparse.ArgumentParser(description=__doc__)
    q.add_argument("packets",type=Path);q.add_argument("packet");q.add_argument("output",type=Path)
    q.add_argument("--L",type=int,required=True);q.add_argument("--n",type=int,required=True);q.add_argument("--p",type=int,required=True)
    q.add_argument("--cut",type=float)
    z=q.parse_args();run(z.packets,z.packet,z.output,z.L,z.n,z.p,z.cut)
