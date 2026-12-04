"""Independent coefficient-space field error and nonzero trace diagnostics."""
import argparse,json
from pathlib import Path
import numpy as np
import physical as p
from physical import cap,c,m,norm,rel
from audit_center import poly_radial

def run(packets,folder,out):
    rows=[]
    for file in sorted(folder.glob("BU*.json")):
        r=json.loads(file.read_text())
        if r.get("schema")!="G23.physical_radius.v1":continue
        bg,ext,_,_=p.load(packets,r["packet"],r["L"])
        st=p.make_state(bg,r["L"],r["p"],r["n"],r["nq"],ext,r["cut"])
        ell=st["ell"];K,Q,pp=st["K"],st["Q"],st["p"]
        th,wg,*_=cap.angular(p.AZ,st["L"],st["nq"]+5)
        _,V,*_=c.fluid_angular(p.AZ,st["L"],th)
        shapes=[c.full_surface(bg,t) for t in th]
        chart=m.spherical_chart(st["cut"]) if st["cut"] is not None else m.DEFAULT_CHART
        cuts=[st["cut"] if st["cut"] is not None else sh[0]-c.DEPTH for sh in shapes]
        with np.load(file.with_suffix(".npz"),allow_pickle=False) as z:
            x=z["surface_projected"];ref=z["reference"]
            def xi(x):
                coef=x[K*pp:Q*pp].reshape(Q-K,pp)
                values={}
                for label,ss in (("core",(.073,.233,.413,.697,.917)),("fluid",(-.827,-.573,-.239))):
                    v=[]
                    for s in ss:
                        for j,t in enumerate(th):
                            r0=cuts[j]*s if label=="core" else chart(shapes[j],0,s)[0]
                            rv=poly_radial(ell[K:],pp,r0,c.INNER)[0]
                            v.append(np.sqrt(wg[j]/len(ss))*V[j]@np.einsum("jp,jp->j",rv,coef))
                    values[label]=np.array(v)
                return values
            x0=xi(x);x1=xi(ref)
            u=z["trace_map"]@x;u0=z["trace_map"]@ref
            du=z["derivative_map"]@x;du0=z["derivative_map"]@ref
            row=dict(case=file.name,fluid_displacement_errors={k:rel(x0[k],x1[k]) for k in x0},
                outer_trace_norm=norm(u),target_outer_trace_norm=norm(u0),outer_trace_abs_error=norm(u-u0),
                outer_derivative_norm=norm(du),target_outer_derivative_norm=norm(du0),outer_derivative_abs_error=norm(du-du0),
                outer_projected_constraint=norm(ext["C"]@u),outer_DtN=norm(du-ext["T"]@u),
                enrichment_abs_error=norm(x[Q*pp:]-ref[Q*pp:]),target_enrichment_norm=norm(ref[Q*pp:]))
            rows.append(row);print(row,flush=True)
    out.write_text(json.dumps(dict(rows=rows),indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    q=argparse.ArgumentParser();q.add_argument("packets",type=Path);q.add_argument("folder",type=Path);q.add_argument("out",type=Path);z=q.parse_args();run(z.packets,z.folder,z.out)
