"""Independent analytic source jets and saved-field checks on new sample points."""
import argparse,json,sys
from pathlib import Path
import numpy as np
from numpy.polynomial import Polynomial
import convergence as q
from convergence import p,c,m,a,cap,old,W,AZ,N,M,norm,rel
from audit_center import poly_radial

def analytic_target(pt,r,t,shape,side,target):
    """Analytic derivatives of explicit non-polynomial MMS; metric jets from pt."""
    P,Pt,Ptt=cap.point_angular(target.tm,t)
    _,V,Vt,Vtt=c.fluid_angular(AZ,q.L_MAX,np.array([t]))
    B,_=c.physical_basis(pt,r,t,P,Pt,Ptt,V[0] if side==0 else None,
             Vt[0] if side==0 else None,Vtt[0] if side==0 else None,(1.,0.,0.,0.,0.))
    K,F=len(target.tm),len(target.vm)
    z=Polynomial([0,1/target.b]);f=(1-z*z)**2
    polys={target.t0:f,target.t1:(.27+.11j)*z*f}
    if side==0:polys.update({K+target.v0:(.16-.06j)*z*f,K+target.v1:.09j*z*z*f})
    vals=np.zeros((3,K+(F if side==0 else 0)),complex)
    for j,b in polys.items():
        for d in range(3):vals[d,j]=b.deriv(d)(r)
    field=np.einsum("dkij,dj->ki",B,vals)
    alpha,kappa=(4.,0.) if target.kind=="radial" else (2.,2.5)
    R=target.b;mu=np.cos(t);f=np.exp(alpha*((r/R)**2-1)+kappa*(r*mu/R)**2)
    lr=2*r*(alpha+kappa*mu**2)/R**2;lt=-kappa*(r/R)**2*np.sin(2*t)
    lrr=2*(alpha+kappa*mu**2)/R**2;lrt=-2*kappa*r/R**2*np.sin(2*t)
    ltt=-2*kappa*(r/R)**2*np.cos(2*t)
    e=f*np.array([1,lr,lt,lrr+lr*lr,lrt+lr*lt,ltt+lt*lt])
    field=p.multiply(field,e)
    if side==1:
        mask=(.2-.08j)*p.mask_jet(r,shape);mask[0]+=1
        field=p.multiply(field,mask)
    if target.kind=="radial":
        for j,l in enumerate(target.ell):
            poly=z**int(l)*(target.outer[j]+target.rb[j]*(1-z*z))
            for d in range(3):vals[d,j]=poly.deriv(d)(r)
        if side==0:vals[:,K:]=0
        field+=np.einsum("dkij,dj->ki",B,vals)
    out=np.zeros((6,N),complex);out[:,:field.shape[1]]=field
    return out

def actual_jets(st,pt,r,t,shape,side,x):
    L,pp,K,Q=st["L"],st["p"],st["K"],st["Q"]
    P,Pt,Ptt=cap.point_angular(cap.angular(AZ,L,20)[2],t)
    _,V,Vt,Vtt=c.fluid_angular(AZ,L,np.array([t]))
    B,_=c.physical_basis(pt,r,t,P,Pt,Ptt,V[0] if side==0 else None,
             Vt[0] if side==0 else None,Vtt[0] if side==0 else None,(1.,0.,0.,0.,0.))
    ell=st["ell"] if side==0 else st["ell"][:K]
    rr=poly_radial(ell,pp,r,st["R"])
    vals=np.einsum("djp,jp->dj",rr,x[:len(ell)*pp].reshape(len(ell),pp))
    h=np.einsum("dkij,dj->ki",B,vals)
    if side==1:
        en=np.einsum("djp,jp->dj",rr,x[Q*pp:].reshape(K,pp))
        h+=p.multiply(np.einsum("dkij,dj->ki",B,en),p.mask_jet(r,shape))
    out=np.zeros((6,N),complex);out[:,:h.shape[1]]=h
    return out

def readback(st,x,target,nq,third=False):
    ang=cap.angular(AZ,st["L"],nq);th,wg=ang[:2]
    shapes=[c.full_surface(st["bg"],t) for t in th]
    chart=m.spherical_chart(q.CUT)
    values={};refs={};diffs={};source_rows=[]
    def store(k,u,v,f,w):
        values.setdefault(k,[]).append(w*u);refs.setdefault(k,[]).append(w*v);diffs.setdefault(k,[]).append(w*f)
    def ev(side,r,j,kind):
        t=th[j];shape=shapes[j]
        pt=(p.NormalizedPoint if side==0 else p.Point)(st["maps"][side],np.array([r,t]),min(c.STEP,r/12))
        E,T,*_=cap.frame_jets(r,t);invE=np.linalg.inv(E);invT=np.linalg.inv(T)
        k=np.array([0.,1.,-shape[1],0.]);normal=pt.inv@k/np.sqrt((k@pt.inv@k).real)
        flux=kind=="surface";eu=side==0 and kind!="cut"
        Fbg=old.einstein(pt.g,pt.dg,pt.ddg)-8*np.pi*pt.bg.stress(pt.x) if flux else None
        args=(normal,invE,invT,side==0,flux,eu,Fbg)
        h=actual_jets(st,pt,r,t,shape,side,x);f=target.data(pt,side);g=analytic_target(pt,r,t,shape,side,target)
        u=a.eval_local(pt,h,*args);v=a.eval_local(pt,f,*args);z=a.eval_local(pt,g,*args)
        if side==0:
            fr=c.fluid_frames(r,t)[0]
            u["xi"]=np.linalg.solve(fr,h[0,M:]);v["xi"]=np.linalg.solve(fr,f[0,M:]);z["xi"]=np.linalg.solve(fr,g[0,M:])
        return u,v,z,h
    s0=(.041,.151,.317,.561,.843,.953) if third else (.073,.233,.413,.697,.917)
    s1=(-.911,-.719,-.381,-.109) if third else (-.827,-.573,-.239)
    s2=(.089,.281,.619,.891) if third else (.173,.427,.761)
    for label,side,samples in (("core",0,s0),("fluid",0,s1),("gap",1,s2)):
        for s in samples:
            for j,t in enumerate(th):
                r=q.CUT*s if label=="core" else chart(shapes[j],side,s)[0]
                u,v,z,_=ev(side,r,j,"bulk")
                for k in ("E","D","Z","metric")+(("Euler","xi") if side==0 else ()):
                    store(label+"_"+k,u[k],v[k],z[k],np.sqrt(wg[j]/len(samples)))
    jumps=[]
    for j,t in enumerate(th):
        w=np.sqrt(wg[j]);r=shapes[j][0]
        u,v,z,_=ev(0,q.CUT,j,"cut");store("inner_Z",u["Z"],v["Z"],z["Z"],w)
        um,vm,zm,hm=ev(0,r,j,"surface");up,vp,zp,hp=ev(1,r,j,"surface")
        jumps.append(w*(hp[:3,:M]-hm[:3,:M]))
        for k in ("J","normal_E","Z"):
            store("surface_"+k,up[k]-um[k],vp[k]-vm[k],zp[k]-zm[k],w)
        for k in ("Euler","metric"):store("surface_"+k,um[k],vm[k],zm[k],w)
    A={k:np.concatenate(v,axis=0) for k,v in values.items()};f={k:np.concatenate(v,axis=0) for k,v in refs.items()};g={k:np.concatenate(v,axis=0) for k,v in diffs.items()}
    def metrics(src):
        d={k:norm(u-src[k]) for k,u in A.items() if not k.endswith(("_metric","_xi"))}
        d["weighted"]=float(np.sqrt(sum((p.WEIGHTS[k]*d[k])**2 for k in p.WEIGHTS)))
        d["metric_error"]={k:rel(A[k+"_metric"],src[k+"_metric"]) for k in ("core","fluid","gap")}
        d["displacement_error"]={k:rel(A[k+"_xi"],src[k+"_xi"]) for k in ("core","fluid")}
        return d
    return dict(fd=metrics(f),analytic=metrics(g),source_difference=float(np.sqrt(sum((w*norm(f[k]-g[k]))**2 for k,w in p.WEIGHTS.items()))),
                first_jet_jump=norm(jumps))

def run(packets,folder,out,case=None):
    d=json.loads((folder/"convergence.json").read_text());bg,ext,ids=q.load_ext(packets,folder)
    assert d["interpolation_identity"]==bg.identity and d["exterior"]=={str(k):v for k,v in ids.items()}
    # Four end-point cases, plus independent third-grid cases at finest.
    chosen=[("radial",6,3),("radial",6,8),("angular",2,8),("angular",6,8)]
    if case is not None:
        chosen=[x for x in chosen if f"{x[0]}_L{x[1]}_p{x[2]}"==case]
        assert len(chosen)==1
    lookup={(x["kind"],x["L"],x["p"]):x for x in d["rows"]}
    rows=[]
    with np.load(folder/"solutions.npz",allow_pickle=False) as z:
        for kind,L,pp in chosen:
            st=p.make_state(bg,L,pp,q.NR,q.NQ,ext[L],q.CUT)
            x=z[f"{kind}_L{L}_p{pp}"];target=q.Target(bg,ext[6],kind)
            res=readback(st,x,target,q.NQ+5)
            expected=lookup[(kind,L,pp)]["test"]
            keys=[k for k,v in res["fd"].items() if isinstance(v,float)]
            error=max(abs(res["fd"][k]-expected[k])/max(1.,abs(expected[k])) for k in keys)
            error=max(error,max(abs(res["fd"][k][j]-v) for k in ("metric_error","displacement_error") for j,v in expected[k].items()))
            row=dict(kind=kind,L=L,p=pp,test=res,readback_error=error)
            if L==6 and pp==8:row["third_grid"]=readback(st,x,target,31,True)
            rows.append(row)
            print(kind,L,pp,"readback",error,"source_floor",res["source_difference"],"analytic residual",res["analytic"]["weighted"],"third",row.get("third_grid",{}).get("analytic",{}).get("weighted"),flush=True)
            out.write_text(json.dumps(dict(rows=rows),indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    cli=argparse.ArgumentParser();cli.add_argument("packets",type=Path);cli.add_argument("folder",type=Path);cli.add_argument("out",type=Path)
    cli.add_argument("--case");z=cli.parse_args();run(z.packets,z.folder,z.out,z.case)
