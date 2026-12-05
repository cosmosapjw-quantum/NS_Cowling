"""Fixed-target nonpolynomial MMS convergence for the G23 physical-radius solver.
No default adapter change, no pole search. Assemble nested trial spaces on common
test points; compare actual analytic field values rather than a projected target.
"""
import argparse,hashlib,json,sys
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.linalg import svd,lstsq
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"G23_physical_radius"))
import physical as p
from physical import c,m,a,cap,old,W,AZ,N,M,norm,rel,sha,dec
from regular_background import RegularBackground
NAME="id_BU8_401"
L_MAX=6
P_MAX=8
NQ=20
NR=11
CUT=.4
CASES=[("radial",6,j) for j in (3,4,5,6,8)]+[("angular",l,8) for l in (2,4,6)]

class Target(m.MMS):
    """Fixed full target: either nonpolynomial radial with nonzero DtN trace,
    or angularly nonpolynomial with compact outer trace. Both have C1 enrichment.
    """
    def __init__(self,bg,ext,kind):
        super().__init__(L_MAX);self.bg=bg;self.kind=kind
        self.ell=np.array([q[1] for q in self.tm])
        self.outer=np.zeros(len(self.tm),complex);self.derivative=self.outer.copy()
        if kind=="radial":
            H=ext["H"];s=np.zeros(len(self.tm),complex);s[self.t0]=1.
            u=H@(H.conj().T@s);self.outer=.08*u/norm(u)
            self.derivative=ext["T"]@self.outer
        self.rb=(self.ell*self.outer-self.b*self.derivative)/2
    @lru_cache(maxsize=16384)
    def surface(self,t):
        return self.bg.surface_root(abs(np.cos(t)))/self.bg.re
    def psi_xi(self,r,t,side):
        u,v=super().amplitudes(r,side);z=r/self.b
        f=np.exp(4*(z*z-1)) if self.kind=="radial" else np.exp(2*(z*z-1)+2.5*z*z*np.cos(t)**2)
        u*=f;v*=f
        if side==1:
            X=self.surface(t);q=(r-X)/(self.b-X);u*=1+(.2-.08j)*q*q*(3-2*q)
        u+=z**self.ell*(self.outer+self.rb*(1-z*z))
        P,*_=cap.point_angular(self.tm,t)
        _,V,*_=c.fluid_angular(AZ,L_MAX,np.array([t]))
        E,T,*_=cap.frame_jets(r,t)
        psi=cap.unpack(T@P@u)
        xi=np.linalg.solve(cap.flat_metric_jet(r,t)[0],E.T[:,1:])@V[0]@v
        return psi,xi[1:]
    def data(self,pt,side,step=.0003):
        r,t=pt.x
        def field(x):
            psi,xi=self.psi_xi(*x,side)
            h=cap.pack(cap.trace_reverse(pt.bg.fields(x)[0],psi))
            return np.r_[h,xi]
        v,d,dd=old.jets(field,np.array([r,t]),min(step,r/30),np.zeros(4))
        return np.array([v,d[1],d[2],dd[1,1],dd[1,2],dd[2,2]])

def load_ext(packets,out):
    bg,e6,_,f6=p.load(packets,NAME,6);b4,e4,_,f4=p.load(packets,NAME,4)
    assert b4.identity==bg.identity
    f2=out/"BU8_L2_exterior.json"
    if not f2.exists():
        row=cap.shell(bg,"star",AZ,2,21,3.5,W,save_operators=True)
        f2.write_text(json.dumps(dict(packet=NAME,packet_sha256=bg.manifest["packet_sha256"],interpolation_identity=bg.identity,
                  row=row),indent=2,allow_nan=False)+"\n")
    e=json.loads(f2.read_text())
    assert e["interpolation_identity"]==bg.identity and e["packet_sha256"]==bg.manifest["packet_sha256"]
    op=e["row"]["operators"]
    e2=dict(T=dec(op["corrected_inner_DtN"]),H=dec(op["inner_constraint_basis"]),
        TH=dec(op["restricted_inner_DtN"]),C=dec(op["projected_inner_gauge_map"]),modes=e["row"]["modes_order"])
    return bg,{2:e2,4:e4,6:e6},{l:dict(path=str(f.relative_to(HERE.parent.parent.parent)),sha256=sha(f)) for l,f in ((2,f2),(4,f4),(6,f6))}

def point(st,targets,side,r,t,shape,P,Pt,Ptt,V,Vt,Vtt,kind,validation):
    h=min(c.STEP,r/12)
    pt=(p.NormalizedPoint if side==0 else p.Point)(st["maps"][side],np.array([r,t]),h)
    B=p.basis(st,pt,r,t,P,Pt,Ptt,V,Vt,Vtt,shape,side)
    E,T,*_=cap.frame_jets(r,t);invE=np.linalg.inv(E);invT=np.linalg.inv(T)
    k=np.array([0.,1.,-shape[1],0.]);normal=pt.inv@k/np.sqrt((k@pt.inv@k).real)
    flux=kind=="surface";eu=side==0 and kind!="cut"
    Fbg=old.einstein(pt.g,pt.dg,pt.ddg)-8*np.pi*pt.bg.stress(pt.x) if flux else None
    args=(normal,invE,invT,side==0,flux,eu,Fbg)
    sz=N if side==0 else M
    vs=[]
    for j in range(6):
        for i in range(sz):
            d=np.zeros((6,N),complex);d[j,i]=1.
            vs.append(a.eval_local(pt,d,*args))
    op={}
    for k in vs[0]:
        loc=np.asarray([v[k] for v in vs]).T.reshape(-1,6,sz)
        op[k]=np.einsum("akv,kvj->aj",loc,B,optimize=True)
    if side==0:
        fr=c.fluid_frames(r,t)[0];op["xi"]=np.linalg.solve(fr,B[0,M:])
    f={}
    for label,mms in targets.items():
        for step in ((.0003,.00125) if validation else (.0003,)):
            data=mms.data(pt,side,step);d=a.eval_local(pt,data,*args)
            if side==0:d["xi"]=np.linalg.solve(fr,data[0,M:])
            f[(label,step)]=d
    return op,f,B

def collect(st,targets,validation):
    nq=NQ+5 if validation else NQ
    th,wg,_,P,Pt,Ptt=cap.angular(AZ,L_MAX,nq)
    _,V,Vt,Vtt=c.fluid_angular(AZ,L_MAX,th)
    shapes=[c.full_surface(st["bg"],t) for t in th];chart=m.spherical_chart(CUT)
    # Common fixed training/test points for all resolutions, independent of p.
    s0=(np.arange(2*P_MAX)+.5)/(2*P_MAX) if not validation else np.array([.073,.233,.413,.697,.917])
    s1=cap.cheb(NR,-1.,0.)[0][1:-1] if not validation else -1+np.array([.173,.427,.761])
    s2=cap.cheb(NR,0.,1.)[0][1:-1] if not validation else np.array([.173,.427,.761])
    A={};F={};jump=0.
    # Allocate final matrices directly. Avoid retaining per-point matrix copies.
    sizes={"E":10,"D":10,"Z":4,"Euler":3,"metric":10,"xi":3}
    def store(k,v,f,w,total,i):
        if k not in A:
            A[k]=np.empty((total*v.shape[0],st["size"]),complex)
            for key in f:F.setdefault(key,{})[k]=np.empty(total*v.shape[0],complex)
        sl=slice(i*v.shape[0],(i+1)*v.shape[0]);A[k][sl]=w*v
        for key,b in f.items():F[key][k][sl]=w*b
    def ev(side,r,j,kind):
        return point(st,targets,side,r,th[j],shapes[j],P[j],Pt[j],Ptt[j],V[j],Vt[j],Vtt[j],kind,validation)
    for label,side,samples in (("core",0,s0),("fluid",0,s1),("gap",1,s2)):
        for i,s in enumerate(samples):
            for j,t in enumerate(th):
                r=CUT*s if label=="core" else chart(shapes[j],side,s)[0]
                v,f,_=ev(side,r,j,"bulk");w=np.sqrt(wg[j]/len(samples))
                for k in ("E","D","Z","metric")+(("Euler","xi") if side==0 else ()):
                    store(label+"_"+k,v[k],{key:x[k] for key,x in f.items()},w,nq*len(samples),i*nq+j)
        print("assembled", "test" if validation else "train", label, len(samples)*nq,flush=True)
    for j,t in enumerate(th):
        w=np.sqrt(wg[j]);r=shapes[j][0]
        v,f,_=ev(0,CUT,j,"cut");store("inner_Z",v["Z"],{key:x["Z"] for key,x in f.items()},w,nq,j)
        vm,fm,Bm=ev(0,r,j,"surface");vp,fp,Bp=ev(1,r,j,"surface")
        jump=max(jump,norm(Bp[:3,:M]-Bm[:3,:M]))
        for k in ("J","normal_E","Z"):
            store("surface_"+k,vp[k]-vm[k],{key:fp[key][k]-fm[key][k] for key in fm},w,nq,j)
        for k in ("Euler","metric"):
            store("surface_"+k,vm[k],{key:x[k] for key,x in fm.items()},w,nq,j)
    return A,F,jump

def selection(stmax,st):
    L,p0=st["L"],st["p"]
    tm=cap.angular(AZ,L_MAX,20)[2];vm=c.fluid_angular(AZ,L_MAX,np.array([.9]))[0]
    t=cap.angular(AZ,L,20)[2];v=c.fluid_angular(AZ,L,np.array([.9]))[0]
    idx=[tm.index(q) for q in t]+[len(tm)+vm.index(q) for q in v]+[stmax["Q"]+tm.index(q) for q in t]
    return np.array([i*P_MAX+j for i in idx for j in range(p0)])

def projections(A,f,L,nq):
    ang=cap.angular(AZ,L,nq);th,wg=ang[:2]
    _,V,*_=c.fluid_angular(AZ,L,th)
    G=cap.vector_projection(ang,AZ,L);Vg=(np.sqrt(wg)[:,None,None]*V).reshape(3*len(th),-1)
    return G.T@A["surface_J"],G.T@f["surface_J"],Vg.T@A["surface_Euler"],Vg.T@f["surface_Euler"]

def metrics(A,f,x):
    d={k:norm(v@x-f[k]) for k,v in A.items() if k not in ("core_metric","fluid_metric","gap_metric","surface_metric","core_xi","fluid_xi")}
    d["weighted"]=float(np.sqrt(sum((p.WEIGHTS[k]*d[k])**2 for k in p.WEIGHTS)))
    d["metric_error"]={k:rel(A[k+"_metric"]@x,f[k+"_metric"]) for k in ("core","fluid","gap")}
    d["displacement_error"]={k:rel(A[k+"_xi"]@x,f[k+"_xi"]) for k in ("core","fluid")}
    return d

def representation_bound(A,f,H):
    # Independent sampled best approximation of field values with only outer
    # admissibility, not a PDE solution. It measures the representability floor.
    keys=("core_metric","fluid_metric","gap_metric","core_xi","fluid_xi")
    D=np.vstack([A[k]/max(norm(f[k]),1e-30) for k in keys])
    g=np.concatenate([f[k]/max(norm(f[k]),1e-30) for k in keys])
    x,info=p.solve_constrained(H,np.zeros(len(H),complex),D,g)
    return x,info

def solve_all(bg,exts,ids,out):
    targets={k:Target(bg,exts[6],k) for k in ("radial","angular")}
    stmax=p.make_state(bg,L_MAX,P_MAX,NR,NQ,exts[L_MAX],CUT)
    A,F,jump=collect(stmax,targets,False);V,G,jump2=collect(stmax,targets,True)
    print("all matrices assembled",stmax["size"],flush=True)
    data=dict(schema="G23.nonpoly.v1",packet=NAME,packet_sha256=bg.manifest["packet_sha256"],
              interpolation_identity=bg.identity,exterior=ids,W=[W.real,W.imag],m=AZ,
              sampling=dict(train_nq=NQ,test_nq=NQ+5,core_train=2*P_MAX,collar_train=NR-2,gap_train=NR-2),
              source_floor={k:float(np.sqrt(sum((w*norm(G[(k,.0003)][q]-G[(k,.00125)][q]))**2
                                  for q,w in p.WEIGHTS.items()))) for k in targets},
              first_jet_matrix_jump=max(jump,jump2),rows=[])
    saved={}
    for kind,L,pp in CASES:
        st=p.make_state(bg,L,pp,NR,NQ,exts[L],CUT);idx=selection(stmax,st)
        # Columns of the max space are sliced, with exact same sample locations.
        S={k:x[:,idx] for k,x in A.items()};T={k:x[:,idx] for k,x in V.items()}
        f=F[(kind,.0003)];g=G[(kind,.0003)];g2=G[(kind,.00125)]
        H,b,tr,dr=p.boundary(st);J,j,E,e=projections(S,f,L,NQ)
        R,r=p.stack(S,f);HH=np.vstack([H,J,E]);bb=np.r_[b,j,e]
        x,info=p.solve_constrained(HH,bb,R,r)
        # Pure representation comparison uses the same training points and
        # evaluates out-of-sample field error. No extra hard surface rows.
        xr,ri=representation_bound(S,f,H)
        u=tr@x;du=dr@x;aa=exts[L]["H"].conj().T@u
        tgt=targets[kind]
        target_u=tgt.outer if kind=="radial" else np.zeros(len(u),complex)
        target_d=tgt.derivative if kind=="radial" else np.zeros(len(u),complex)
        row=dict(kind=kind,L=L,p=pp,unknowns=st["size"],fit=info,train=metrics(S,f,x),
             test=metrics(T,g,x),test_alt_source=metrics(T,g2,x),
             representability=dict(fit=ri,test=metrics(T,g,xr)),
             target_surface_J=norm(g["surface_J"]),target_outer_trace=norm(target_u),
             outer_trace_norm=norm(u),outer_trace_abs_error=norm(u-target_u),outer_derivative_abs_error=norm(du-target_d),
             outer_constraint=norm(exts[L]["C"]@u),outer_DtN=norm(du-exts[L]["TH"]@aa),
             projected_surface_J=norm(J@x-j),projected_surface_Euler=norm(E@x-e))
        data["rows"].append(row)
        key=f"{kind}_L{L}_p{pp}";saved[key]=x;saved[key+"_representation"]=xr
        print("result",key,"field",row["test"]["metric_error"],"xi",row["test"]["displacement_error"],
              "residual",row["test"]["weighted"],"alt",row["test_alt_source"]["weighted"],
              "repr",row["representability"]["test"]["metric_error"],"trace",row["outer_trace_abs_error"],
              "condition",info["ls_condition"],"hard",info["hard_residual"],flush=True)
        out.joinpath("convergence.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
        np.savez_compressed(out/"solutions.npz",**saved)
        del S,T,R,HH
    return data

if __name__=="__main__":
    q=argparse.ArgumentParser(description=__doc__);q.add_argument("packets",type=Path);q.add_argument("out",type=Path)
    z=q.parse_args();z.out.mkdir(parents=True,exist_ok=True)
    bg,ext,ids=load_ext(z.packets,z.out);solve_all(bg,ext,ids,z.out)
