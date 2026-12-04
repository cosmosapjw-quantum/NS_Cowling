"""Matrix-free readback and independent physical-coordinate derivative check."""
import argparse,json,sys
from pathlib import Path
import numpy as np
import physical as p
from physical import m,c,a,cap,old,W,AZ,N,M,norm,rel
from audit_center import poly_radial

def direct(st,x,mms,r,t,shape,side,kind,P,Pt,Ptt,V,Vt,Vtt):
    pt=(p.NormalizedPoint if side==0 else p.Point)(st["maps"][side],np.array([r,t]),min(c.STEP,r/12))
    K,Q,pp=st["K"],st["Q"],st["p"]
    ell=st["ell"] if side==0 else st["ell"][:K]
    B,_=c.physical_basis(pt,r,t,P,Pt,Ptt,V if side==0 else None,Vt if side==0 else None,Vtt if side==0 else None,(1.,0.,0.,0.,0.))
    rr=poly_radial(ell,pp,r,st["R"])
    vals=np.einsum("djp,jp->dj",rr,x[:len(ell)*pp].reshape(len(ell),pp))
    h=np.einsum("dkij,dj->ki",B,vals)
    if side==1:
        en=np.einsum("djp,jp->dj",rr,x[Q*pp:].reshape(K,pp))
        h+=p.multiply(np.einsum("dkij,dj->ki",B,en),p.mask_jet(r,shape))
    data=np.zeros((6,N),complex);data[:,:h.shape[1]]=h
    E,T,*_=cap.frame_jets(r,t);invE=np.linalg.inv(E);invT=np.linalg.inv(T)
    k=np.array([0.,1.,-shape[1],0.]);normal=pt.inv@k/np.sqrt((k@pt.inv@k).real)
    flux=kind=="surface";eu=side==0 and kind!="cut"
    Fbg=old.einstein(pt.g,pt.dg,pt.ddg)-8*np.pi*pt.bg.stress(pt.x) if flux else None
    args=(normal,invE,invT,side==0,flux,eu,Fbg)
    return a.eval_local(pt,data,*args),a.eval_local(pt,mms.data(pt,side),*args),data

def readback(st,x,mms):
    L=st["L"];ang=cap.angular(AZ,L,st["nq"]+5);th,wg,_,P,Pt,Ptt=ang
    _,V,Vt,Vtt=c.fluid_angular(AZ,L,th)
    shapes=[c.full_surface(st["bg"],t) for t in th]
    chart=m.spherical_chart(st["cut"]) if st["cut"] is not None else m.DEFAULT_CHART
    cuts=[st["cut"] if st["cut"] is not None else sh[0]-c.DEPTH for sh in shapes]
    values={};jump=[]
    def store(k,v,w):values.setdefault(k,[]).append(w*v)
    def ev(side,r,j,kind):
        return direct(st,x,mms,r,th[j],shapes[j],side,kind,P[j],Pt[j],Ptt[j],V[j],Vt[j],Vtt[j])
    for label,side,samples in (("core",0,(.073,.233,.413,.697,.917)),
               ("fluid",0,(-.827,-.573,-.239)),("gap",1,(.173,.427,.761))):
        for s in samples:
            for j,t in enumerate(th):
                r=cuts[j]*s if label=="core" else chart(shapes[j],side,s)[0]
                d,f,_=ev(side,r,j,"bulk")
                for k in ("E","D","Z","metric")+(("Euler",) if side==0 else ()):
                    store(label+"_"+k,d[k] if k=="metric" else d[k]-f[k],np.sqrt(wg[j]/len(samples)))
    for j,t in enumerate(th):
        w=np.sqrt(wg[j]);r=shapes[j][0]
        d,f,_=ev(0,cuts[j],j,"cut");store("inner_Z",d["Z"]-f["Z"],w)
        dm,fm,hm=ev(0,r,j,"surface");dp,fp,hp=ev(1,r,j,"surface")
        jump.append(w*(hp[:3,:M]-hm[:3,:M]))
        for k in ("J","normal_E","Z","Zcheck","split","Qnormal"):
            store("surface_"+k,dp[k]-dm[k]-(fp[k]-fm[k]),w)
        store("surface_Euler",dm["Euler"]-fm["Euler"],w);store("surface_metric",dm["metric"],w)
    vals={k:np.concatenate(v,axis=0) for k,v in values.items()}
    G=cap.vector_projection(ang,AZ,L);Vg=(np.sqrt(wg)[:,None,None]*V).reshape(3*len(th),-1)
    for key,proj in (("surface_J",G),("surface_Euler",Vg),("inner_Z",G),("surface_normal_E",G)):
        vals["projected_"+key]=proj.T@vals[key]
    d={k:norm(v) for k,v in vals.items() if not k.endswith("_metric")}
    for tag in ("core","fluid","gap","surface"):d[tag+"_metric_norm"]=norm(vals[tag+"_metric"])
    d["weighted"]=float(np.sqrt(sum((p.WEIGHTS[k]*d[k])**2 for k in p.WEIGHTS)))
    return d,norm(jump)

def point_jets(st,x):
    # Invert the representation independently at physical coordinates and
    # differentiate the actual tensor, not its assembled columns.
    K,Q,pp=st["K"],st["Q"],st["p"];ell=st["ell"]
    rows=[]
    for side,t,fraction in ((0,.83,.65),(0,2.1,.77),(1,1.02,.63),(1,2.3,.48)):
        shape=c.full_surface(st["bg"],t);r=shape[0]*fraction if side==0 else shape[0]+(c.INNER-shape[0])*fraction
        def field(z):
            r0,t0=z;P,*_=cap.point_angular(cap.angular(AZ,st["L"],20)[2],t0)
            _,V,*_=c.fluid_angular(AZ,st["L"],np.array([t0]))
            E,T,*_=cap.frame_jets(r0,t0)
            R=poly_radial(ell,pp,r0,st["R"])[0]
            u=np.einsum("jp,jp->j",R,x[:Q*pp].reshape(Q,pp))
            if side==1:
                X=st["bg"].surface_root(abs(np.cos(t0)))/st["bg"].re;q=(r0-X)/(c.INNER-X)
                u[:K]+=q*q*(3-2*q)*np.einsum("jp,jp->j",R[:K],x[Q*pp:].reshape(K,pp))
            g=st["maps"][side].fields((r0,t0))[0]
            h=cap.pack(cap.trace_reverse(g,cap.unpack(T@P@u[:K])))
            if side==0:
                xi=np.linalg.solve(cap.flat_metric_jet(r0,t0)[0],E.T[:,1:])@V[0]@u[K:]
                return np.r_[h,xi[1:]]
            return h
        # Direct analytic jets from the physical field evaluator (different
        # radial polynomial implementation than the assembly).
        P,Pt,Ptt=cap.point_angular(cap.angular(AZ,st["L"],20)[2],t)
        _,V,Vt,Vtt=c.fluid_angular(AZ,st["L"],np.array([t]))
        mms=m.MMS(st["L"])
        _,_,data=direct(st,x,mms,r,t,shape,side,"bulk",P,Pt,Ptt,V[0],Vt[0],Vtt[0])
        for h in (.0025,.00125,.000625):
            v,d,dd=old.jets(field,np.array([r,t]),h,np.zeros(4))
            num=np.array([v,d[1],d[2],dd[1,1],dd[1,2],dd[2,2]])
            ana=data[:,:num.shape[1]]
            rows.append(dict(side=side,r=r,theta=t,step=h,relative=rel(num,ana),
                 relative_by_jet=[rel(u,v) for u,v in zip(num,ana)]))
    return rows

def run(packets,folder,out,pattern="BU*.json"):
    rows=[]
    for file in sorted(folder.glob(pattern)):
        d=json.loads(file.read_text())
        if d.get("schema")!="G23.physical_radius.v1":continue
        bg,ext,_,_=p.load(packets,d["packet"],d["L"])
        st=p.make_state(bg,d["L"],d["p"],d["n"],d["nq"],ext,d["cut"])
        mms=p.OuterMMS(d["L"],ext) if d.get("nonzero_outer_target",False) else p.EnrichedMMS(d["L"],bg) if d.get("enriched_target",False) else m.MMS(d["L"])
        with np.load(file.with_suffix(".npz"),allow_pickle=False) as z:
            x=z["surface_projected"];ref=z["reference"]
            val,jump=readback(st,x,mms);refval,refjump=readback(st,ref,mms)
            compare=lambda A,B:max(abs(A[k]-v)/max(1.,abs(v)) for k,v in B.items())
            dtn=ext["T"];H=ext["H"];u=z["trace_map"]@x;du=z["derivative_map"]@x
            pjet=point_jets(st,x)
            r=dict(case=file.name,identity=bg.identity,solved_direct=val,reference_direct=refval,
                   solved_difference=compare(val,d["rows"]["surface_projected"]["test"]),
                   reference_difference=compare(refval,d["reference_test"]),
                   full_surface_first_jet_jump=jump,reference_surface_first_jet_jump=refjump,
                   outer_trace_defect=norm(u-H@(H.conj().T@u)),
                   outer_dtn_defect=norm(du-dtn@u),jet_tests=pjet)
            rows.append(r);print(file.name,{k:v for k,v in r.items() if not isinstance(v,(list,dict))},
                                 "jet max",max(q["relative"] for q in pjet),flush=True)
    assert len(rows)>0
    out.write_text(json.dumps(dict(rows=rows),indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    q=argparse.ArgumentParser();q.add_argument("packets",type=Path);q.add_argument("folder",type=Path);q.add_argument("out",type=Path)
    q.add_argument("--pattern",default="BU*.json")
    z=q.parse_args();run(z.packets,z.folder,z.out,z.pattern)
