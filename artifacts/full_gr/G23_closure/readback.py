"""Read back the solved coefficients, without applying assembled residual matrices."""
import argparse,json
from pathlib import Path
import numpy as np
from numpy.polynomial.chebyshev import chebfit,chebval,chebder
import closure as a
from closure import c,cap,old,Point,NormalizedPoint,W,AZ,N,M

def direct(st,x,s,side,t,P,Pt,Ptt,V,Vt,Vtt,kind,mms):
    nodes=st["nodes"][side];u=x[st["ids"][side]]
    scale=2/(nodes[-1]-nodes[0])
    coeff=chebfit(scale*(nodes-nodes[0])-1,u,len(nodes)-1)
    v=scale*(s-nodes[0])-1
    jet=np.array([chebval(v,chebder(coeff,d))*scale**d for d in range(3)])
    shape=c.full_surface(st["bg"],t);r,chart=c.chart_at(shape,side,s)
    point=(NormalizedPoint if side==0 else Point)(st["maps"][side],np.array([r,t]),c.STEP)
    B,_=c.physical_basis(point,r,t,P,Pt,Ptt,V if side==0 else None,Vt if side==0 else None,Vtt if side==0 else None,chart)
    h=np.einsum("dkij,dj->ki",B,jet)
    data=np.zeros((6,N),complex);data[:,:h.shape[1]]=h
    E,T,*_=cap.frame_jets(r,t);invE=np.linalg.inv(E);invT=np.linalg.inv(T)
    k=np.array([0.,1.,-shape[1],0.]);nu=point.inv@k/np.sqrt((k@point.inv@k).real)
    Fbg=old.einstein(point.g,point.dg,point.ddg)-8*np.pi*point.bg.stress(point.x)
    args=(nu,invE,invT,side==0,kind=="surface",side==0 and kind!="cut",Fbg)
    out=a.eval_local(point,data,*args)
    target=a.eval_local(point,mms.data(point,side),*args) if mms else {k:np.zeros_like(v) for k,v in out.items()}
    return out,target

def check(st,x,mms):
    ang=cap.angular(AZ,st["L"],len(st["ang"][0])+5)
    th,wg,_,P,Pt,Ptt=ang
    _,V,Vt,Vtt=c.fluid_angular(AZ,st["L"],th)
    values={}
    def store(key,v,w):values.setdefault(key,[]).append(w*v)
    def field(side,s,j,kind):
        return direct(st,x,s,side,th[j],P[j],Pt[j],Ptt[j],V[j],Vt[j],Vtt[j],kind,mms)
    for side in (0,1):
        nodes=st["nodes"][side];samples=nodes[0]+(nodes[-1]-nodes[0])*np.array([.173,.427,.761])
        for s in samples:
            for j,t in enumerate(th):
                d,f=field(side,s,j,"bulk")
                for k in ("E","D","Z","metric")+(("Euler",) if side==0 else ()):
                    store(("fluid_" if side==0 else "gap_")+k,d[k] if k=="metric" else d[k]-f[k],np.sqrt(wg[j]/len(samples)))
    for j,t in enumerate(th):
        d,f=field(0,-1,j,"cut");w=np.sqrt(wg[j])
        store("inner_Z",d["Z"]-f["Z"],w)
        dm,fm=field(0,0,j,"surface");dp,fp=field(1,0,j,"surface")
        for k in ("J","normal_E","Z","Zcheck","split","Qnormal"):
            store("surface_"+k,dp[k]-dm[k]-(fp[k]-fm[k]),w)
        store("surface_Euler",dm["Euler"]-fm["Euler"],w)
        store("surface_metric",dm["metric"],w)
    values={k:np.concatenate(v) for k,v in values.items()}
    Vg=cap.vector_projection(ang,AZ,st["L"])
    for key in ("inner_Z","surface_J","surface_normal_E"):
        values["projected_"+key]=Vg.T@values[key]
    d={k:a.norm(v) for k,v in values.items() if k not in ("fluid_metric","gap_metric","surface_metric")}
    d["fluid_field_norm"]=max(a.norm(values["fluid_metric"]),1e-30)
    d["gap_field_norm"]=a.norm(values["gap_metric"]);d["surface_field_norm"]=a.norm(values["surface_metric"])
    d["weighted_residual"]=float(np.sqrt(sum((a.WEIGHTS[k]*d[k])**2 for k in a.WEIGHTS)))
    d["surface_J_per_field"]=d["surface_J"]/max(d["surface_field_norm"],1e-30)
    d["fluid_E_per_field"]=d["fluid_E"]/d["fluid_field_norm"]
    return d

def main(packets,out):
    d=a.HERE
    configs=(("BU0_mms_4_11.json","id_BU0_401_mms_L4_n11.npz"),
             ("BU8_driven_6_11.json","id_BU8_401_driven_L6_n11.npz"),
             ("BU8_ablation_4_7.json","id_BU8_401_driven_L4_n7_ablation.npz"))
    rows=[]
    for file,raw in configs:
        data=json.loads((d/file).read_text());name=data["packet"];L=data["rows"][0]["L"];n=data["rows"][0]["n"]
        bg=cap.load_packet(packets,name)
        ext=c.source_map(bg,name,L,d.parent/"G23_tensor_cap/BU8_L8.json")
        st=a.state(bg,L,n,ext,max(20,2*L+8));mms=a.Manufactured(bg) if data["rows"][0]["mode"]=="mms" else None
        with np.load(d/raw,allow_pickle=False) as z:
            for r in data["rows"]:
                drive=r["drive"]
                tags=("closed","fixed_inner","fixed_inner_euler") if "fixed_inner" in r else ("closed",)
                for tag in tags:
                    x=z[drive+"_"+tag];ref=z[drive+"_reference"]
                    assert x.shape==(st["size"],) and np.isfinite(x).all()
                    actual=check(st,x,mms)
                    expected=r["closed_test"] if tag=="closed" else r[tag]["test"]
                    err=max(abs(actual[k]-v) for k,v in expected.items())
                    maxrel=max(abs(actual[k]-v)/max(1.,abs(v)) for k,v in expected.items())
                    H,b=a.boundary(st,drive if tag=="closed" else "mms",ref)
                    hres=a.norm((H@x-b)/np.maximum(np.linalg.norm(H,axis=1),1e-30))
                    tr=x[st["ids"][1][-1]]
                    deriv=(st["D"][1][-1]@x[st["ids"][1]])/c.DEPTH
                    aa=ext["H"].conj().T@tr
                    row=dict(source=file,drive=drive,tag=tag,comparison_count=len(expected),max_abs_difference=err,
                        max_scaled_difference=maxrel,hard_boundary_residual=hres,
                        restricted_trace_residual=a.norm(tr-ext["H"]@aa),
                        restricted_derivative_residual=a.norm(deriv-ext["TH"]@aa),
                        metrics=actual)
                    rows.append(row);print(file,drive,tag,maxrel,hres,flush=True)
                    assert maxrel<2e-7 and hres<1e-9 and row["restricted_derivative_residual"]<1e-8
    out.write_text(json.dumps(dict(rows=rows),indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("output",type=Path);a0=p.parse_args();main(a0.packets,a0.output)
