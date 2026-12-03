"""Fixed predecessor traces: test regular-core continuation at fixed angular cutoff."""
import argparse,json
from pathlib import Path
import numpy as np
import center as m
from center import a,c,cap
from audit_center import direct_core

def run(packets,out):
    name="id_BU8_401";L=4;n=7
    bg=cap.load_packet(packets,name)
    ext=c.source_map(bg,name,L,m.HERE.parent/"G23_tensor_cap/BU8_L8.json")
    st=a.state(bg,L,n,ext,20)
    p0=m.HERE.parent/"G23_closure/id_BU8_401_driven_L4_n7_ablation.npz"
    results=[];raw={}
    for p in (4,6):
        cs=m.core_state(st,p);op,rhs=m.core_collect(cs,m.MMS(L));trace=m.traces(cs)
        U,C0,C1,B0,B1=trace;B=np.vstack([B0,B1]);G=m.cut_map(st)
        zero={k:np.zeros(A.shape[0],complex) for k,A in op.items()}
        R,f=m.core_objective(op,zero,trace)
        LD,d0,di=m.response(B0,R,f);LC,d1,ci=m.response(B,R,f)
        with np.load(p0,allow_pickle=False) as z:
            for drive in ("fluid","metric"):
                for tag in ("reference","closed","fixed_inner_euler"):
                    y=z[drive+"_"+tag];q=cs["Q"];t=G@y
                    x=LD@t[:q]+d0;xx=LC@t+d1
                    row=dict(p=p,drive=drive,tag=tag,
                         dirichlet_residual=m.norm(R@x),cauchy_residual=m.norm(R@xx),
                         relative_derivative_mismatch=m.rel(B1@x,t[q:]),
                         dirichlet_trace_error=m.norm(B0@x-t[:q]),
                         cauchy_trace_error=m.norm(B@xx-t),
                         core_field_norm=m.norm(op["metric"]@xx),
                         source_free_core_test=direct_core(cs,xx,None),
                         dirichlet_response=di,cauchy_response=ci)
                    results.append(row);raw[f"p{p}_{drive}_{tag}_dirichlet"]=x;raw[f"p{p}_{drive}_{tag}_cauchy"]=xx
                    print(p,drive,tag,row["relative_derivative_mismatch"],row["dirichlet_residual"],row["cauchy_residual"],row["source_free_core_test"],flush=True)
    out.write_text(json.dumps(dict(packet=name,packet_sha256=bg.manifest["packet_sha256"],
         scope="Finite regular-core approximation to fixed predecessor Cauchy traces with zero bulk sources; not a continuum no-go theorem.",
         rows=results),indent=2,allow_nan=False)+"\n")
    np.savez_compressed(out.with_suffix(".npz"),**raw)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("output",type=Path);q=p.parse_args();run(q.packets,q.output)
