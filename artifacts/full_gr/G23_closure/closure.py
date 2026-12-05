"""G23 constrained physical-residual collar, spherical manufactured control."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import svd, lstsq
from numpy.polynomial.chebyshev import chebvander, chebder, chebval

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"G23_coupled_DtN"))
import couple as c
from couple import cap, old, geom, covariant_second, Point, NormalizedPoint, W, AZ, N, M

def norm(x):return float(np.linalg.norm(x))
def relative(a,b):return norm(a-b)/max(norm(b),1e-30)

def axial(g,r,t,a,b):
    """l=m=2, S_A=epsilon_A^B D_B sin(theta)^2; G_rA=0."""
    s,k=np.sin(t),np.cos(t)
    f=(4*(r-a)*(b-r)/(b-a)**2)**3
    S=np.array([2j*s,-2*s*s*k])
    St=np.array([[2j*k,s**3-2*s],[s**3-2*s,-2j*s*s*k]])
    psi=np.zeros((4,4),complex)
    psi[0,2:]=psi[2:,0]=-g[0,0]*f*S
    psi[2:,2:]=1j*W*g[2,2]*f*St/2
    return psi

def analytic_check():
    rows=[]
    def g(r,t):
        return np.diag([-np.exp(-.2/r),1+.1/r,(r+.2)**2,(r+.2)**2*np.sin(t)**2])
    for r,t in ((.86,.71),(1.04,1.12),(1.16,2.27)):
        for h in (.004,.002,.001):
            gj=cap.jets(g,r,t,h);geo=geom(gj)
            p=cap.jets(lambda x,q:axial(g(x,q),x,q,.82,1.25),r,t,h,W,AZ)
            z=cap.reduce_einstein(gj,p,geo)["Z"]
            rows.append(dict(r=r,theta=t,step=h,relative_Z=norm(z)/norm(p[0])))
    return rows

class Manufactured:
    def __init__(self,bg):
        self.bg=bg
        self.a=c.full_surface(bg,np.pi/2)[0]-c.DEPTH
        self.b=c.INNER
    def psi(self,r,t):
        # Use spherical radial lapse and areal coefficient from BU0 equator.
        g=self.bg.metric_mass_units(r*self.bg.re,np.pi/2)
        S=np.diag([1,1,1/self.bg.re,1/self.bg.re])
        return axial(S@g@S,r,t,self.a,self.b)
    def data(self,pt,side):
        r,t=pt.x
        def h(x):
            return c.cap.pack(c.cap.trace_reverse(pt.bg.fields(x)[0],self.psi(*x)))
        v,d,dd=old.jets(h,np.asarray([r,t]),.0005,np.zeros(4))
        out=np.zeros((6,N),complex)
        out[:,:M]=[v,d[1],d[2],dd[1,1],dd[1,2],dd[2,2]]
        return out

def radial_eval(nodes,s):
    # Independent polynomial interpolation, supports off-grid radii.
    q=2*(nodes-nodes[0])/(nodes[-1]-nodes[0])-1
    v=2*(s-nodes[0])/(nodes[-1]-nodes[0])-1
    coeff=np.linalg.solve(chebvander(q,len(q)-1),np.eye(len(q)))
    scale=2/(nodes[-1]-nodes[0])
    return np.array([chebval(v,chebder(coeff,k))*scale**k for k in range(3)])

def state(bg,L,n,ext,nq):
    ang=cap.angular(AZ,L,nq);th,wg,mo,*_=ang
    vm,*_=c.fluid_angular(AZ,L,th)
    assert [list(x) for x in mo]==ext["modes"]
    K=len(mo);F=len(vm);nodes=[];D=[]
    for a,b in ((-1.,0.),(0.,1.)):
        x,d,_=cap.cheb(n,a,b);nodes.append(x);D.append(d)
    ids=(np.arange(n*(K+F)).reshape(n,K+F),n*(K+F)+np.arange(n*K).reshape(n,K))
    return dict(bg=bg,L=L,n=n,K=K,F=F,nodes=nodes,D=D,ids=ids,size=n*(2*K+F),
                ext=ext,ang=ang,vm=vm,maps=(c.Layer(bg),c.Layer(bg,vacuum=True)))

def eval_local(pt,data,normal,invE,invT,inside,do_flux,do_euler,Fbg):
    raw,red,z=pt.apply(data,W,AZ)
    E=c.cap.unpack(raw[:M]);D=c.cap.unpack(red[:M])
    ret={"E":invT@raw[:M],"D":invT@red[:M],"Z":invE.T@z,
         "metric":invT@data[0,:M]}
    if do_euler:
        ret["Euler"]=(invE.T@np.r_[0,pt.regular_euler(data,W,AZ)[0]])[1:]
    if do_flux:
        h=c.cap.unpack(data[0,:M])
        dn=-pt.inv@h@normal+.5*normal*(normal@h@normal)
        # Variation of normal covector projection on common fixed embedding.
        ret["normal_E"]=invE.T@(normal@E+dn@Fbg)
        # Independent gauge derivative from trace reversed physical coordinate jet.
        H=c.unpacks(data[:,:M])
        g,dg,ddg=pt.g,pt.dg,pt.ddg
        I,Id=pt.inv,pt.dinv
        Idd=np.array([[I@dg[a]@I@dg[b]@I+I@dg[b]@I@dg[a]@I-I@ddg[a,b]@I for b in range(4)] for a in range(4)])
        hh,dh,ddh=cap.spatial_jet(H,W,AZ)
        tr=np.sum(I*hh)
        dtr=np.einsum("aij,ij->a",Id,hh)+np.einsum("ij,aij->a",I,dh)
        ddtr=(np.einsum("abij,ij->ab",Idd,hh)+np.einsum("aij,bij->ab",Id,dh)
            +np.einsum("bij,aij->ab",Id,dh)+np.einsum("ij,abij->ab",I,ddh))
        psi=hh-.5*g*tr
        dp=dh-.5*(dg*tr+np.einsum("a,ij->aij",dtr,g))
        ddp=ddh-.5*(ddg*tr+np.einsum("a,bij->abij",dtr,dg)
                    +np.einsum("b,aij->abij",dtr,dg)+np.einsum("ab,ij->abij",ddtr,g))
        c1,c2=covariant_second((psi,dp,ddp),pt.G,pt.dG)
        zz=np.einsum("pa,pab->b",I,c1)
        cz=np.einsum("pa,qpab->qb",I,c2)
        Q=(cz+cz.T-g*np.sum(I*cz))/2
        ret["J"]=invE.T@(normal@cz)
        ret["Qnormal"]=invE.T@(normal@Q)
        ret["Zcheck"]=invE.T@(zz-z)
        ret["split"]=invE.T@(normal@(E-D-Q))
    return ret

def local_map(st,side,s,t,p,pt,ptt,v,vt,vtt,kind,mms=None,step=c.STEP):
    shape=c.full_surface(st["bg"],t)
    r,chart=c.chart_at(shape,side,s)
    point=(NormalizedPoint if side==0 else Point)(st["maps"][side],np.array([r,t]),step)
    B,_=c.physical_basis(point,r,t,p,pt,ptt,v if side==0 else None,
                        vt if side==0 else None,vtt if side==0 else None,chart)
    E,T,*_=cap.frame_jets(r,t);invE=np.linalg.inv(E);invT=np.linalg.inv(T)
    k=np.array([0.,1.,-shape[1],0.]);nu=point.inv@k/np.sqrt((k@point.inv@k).real)
    Fbg=old.einstein(point.g,point.dg,point.ddg)-8*np.pi*point.bg.stress(point.x)
    flux=kind=="surface"
    eu=side==0 and kind!="cut"
    vals=[]
    for j in range(6):
        for h in range(M+(3 if side==0 else 0)):
            data=np.zeros((6,N),complex);data[j,h]=1.
            vals.append(eval_local(point,data,nu,invE,invT,side==0,flux,eu,Fbg))
    Q=st["K"]+(st["F"] if side==0 else 0)
    result={}
    w=radial_eval(st["nodes"][side],s)
    for key in vals[0]:
        local=np.asarray([a[key] for a in vals]).T.reshape(-1,6,M+(3 if side==0 else 0))
        block=np.einsum("akv,dkvj->daj",local,B,optimize=True)
        mat=np.einsum("di,daj->aij",w,block,optimize=True).reshape(block.shape[1],-1)
        full=np.zeros((mat.shape[0],st["size"]),complex);full[:,st["ids"][side].ravel()]=mat
        result[key]=full
    target={}
    if mms is not None:
        target=eval_local(point,mms.data(point,side),nu,invE,invT,side==0,flux,eu,Fbg)
    return result,target

def collect(st,mms=None,validation=False):
    L,n=st["L"],st["n"]
    nq=len(st["ang"][0])+(5 if validation else 0)
    ang=cap.angular(AZ,L,nq);th,wg,_,P,Pt,Ptt=ang
    vm,V,Vt,Vtt=c.fluid_angular(AZ,L,th)
    grouped={};targets={}
    # train at radial interior collocation points; test on disjoint radial fractions.
    def append(key,a,b,weight=1.):
        grouped.setdefault(key,[]).append(weight*a)
        targets.setdefault(key,[]).append(weight*(b if b is not None else np.zeros(a.shape[0],complex)))
    for side in (0,1):
        nodes=st["nodes"][side]
        samples=nodes[1:-1] if not validation else nodes[0]+(nodes[-1]-nodes[0])*np.array([.173,.427,.761])
        for s in samples:
            for j,t in enumerate(th):
                a,b=local_map(st,side,s,t,P[j],Pt[j],Ptt[j],V[j],Vt[j],Vtt[j],"bulk",mms)
                weight=np.sqrt(wg[j]/len(samples))
                for k in ("E","D","Z","metric")+(("Euler",) if side==0 else ()):
                    append(("fluid_" if side==0 else "gap_")+k,a[k],b.get(k),weight)
    for j,t in enumerate(th):
        w=np.sqrt(wg[j])
        a,b=local_map(st,0,-1.,t,P[j],Pt[j],Ptt[j],V[j],Vt[j],Vtt[j],"cut",mms)
        append("inner_Z",a["Z"],b.get("Z"),w)
        sides=[local_map(st,k,0.,t,P[j],Pt[j],Ptt[j],V[j],Vt[j],Vtt[j],"surface",mms) for k in (0,1)]
        am,bm=sides[0];ap,bp=sides[1]
        for k in ("J","normal_E","Z","Zcheck","split","Qnormal"):
            target=bp[k]-bm[k] if mms is not None else None
            append("surface_"+k,ap[k]-am[k],target,w)
        append("surface_Euler",am["Euler"],bm.get("Euler"),w)
        append("surface_metric",am["metric"],bm.get("metric"),w)
    op={k:np.concatenate(v,axis=0) for k,v in grouped.items()}
    rhs={k:np.concatenate(v,axis=0) for k,v in targets.items()}
    Vg=cap.vector_projection(ang,AZ,L)
    for key in ("inner_Z","surface_J","surface_normal_E"):
        op["projected_"+key]=Vg.T@op[key]
        rhs["projected_"+key]=Vg.T@rhs[key]
    # The same fluid-helicity space used for the projected surface Euler row.
    Vf=(np.sqrt(wg)[:,None,None]*V).reshape(3*len(th),-1)
    op["projected_surface_Euler"]=Vf.T@op["surface_Euler"]
    rhs["projected_surface_Euler"]=Vf.T@rhs["surface_Euler"]
    return op,rhs

def boundary(st,drive,reference=None):
    n,K,F,sz=st["n"],st["K"],st["F"],st["size"]
    i,o=st["ids"];ext=st["ext"]
    b=[];f=[]
    def row(idx,mat,val):
        a=np.zeros((mat.shape[0],sz),complex);a[:,idx]=mat;b.append(a);f.append(val)
    # Keep fluid Dirichlet trace fixed. For metric drive keep one scalar seed component
    # at the predecessor constrained value; other inner metric components may vary.
    xi=np.zeros(F,complex)
    if drive=="fluid":xi[next(j for j,(v,l,k) in enumerate(st["vm"]) if v==2 and l==2)]=1.
    if drive=="mms":
        row(i[0],np.eye(K+F),reference[i[0]])
    else:
        row(i[0,K:],np.eye(F),xi)
        if drive=="metric":
            idx=next(j for j,(a,l,k) in enumerate(st["ang"][2]) if cap.PAIR[a]==(1,1) and l==0)
            row(i[0,idx:idx+1],np.ones((1,1)),reference[i[0,idx:idx+1]])
    a=np.zeros((K,sz),complex);a[:,i[-1,:K]]=np.eye(K);a[:,o[0]]=-np.eye(K);b.append(a);f.append(np.zeros(K))
    a=np.zeros((K,sz),complex)
    for j in range(n):
        a[:,i[j,:K]]=st["D"][0][-1,j]/c.DEPTH*np.eye(K)
        a[:,o[j]]=-st["D"][1][0,j]/c.DEPTH*np.eye(K)
    b.append(a);f.append(np.zeros(K))
    a=np.zeros((K,sz),complex)
    for j in range(n):a[:,o[j]]=st["D"][1][-1,j]/c.DEPTH*np.eye(K)
    a[:,o[-1]]-=ext["T"];b.append(a);f.append(np.zeros(K))
    row(o[-1],ext["C"],np.zeros(ext["C"].shape[0]))
    return np.vstack(b),np.concatenate(f)

def exact_coeffs(st,mms):
    th,wg,_,P,*_=st["ang"];K=st["K"];F=st["F"]
    x=np.zeros(st["size"],complex);leak=[]
    for side in (0,1):
        for i,s in enumerate(st["nodes"][side]):
            v=[]
            for t in th:
                r,_=c.chart_at(c.full_surface(st["bg"],t),side,s)
                _,T,*_=cap.frame_jets(r,t)
                v.append(np.linalg.solve(T,cap.pack(mms.psi(r,t))))
            v=np.asarray(v)
            u=np.einsum("qik,q,qi->k",P,wg,v)
            x[st["ids"][side][i,:K]]=u
            leak.append(norm(v-np.einsum("qik,k->qi",P,u))/max(norm(v),1e-20))
    return x,max(leak[1:-1])

def hard_space(H,b,rtol=1e-11):
    scale=np.maximum(np.linalg.norm(H,axis=1),1e-30)
    A=H/scale[:,None];f=b/scale
    u,s,vh=svd(A,full_matrices=True)
    rank=int(np.sum(s>rtol*s[0]))
    xp=vh[:rank].conj().T@((u[:,:rank].conj().T@f)/s[:rank])
    Q=vh[rank:].conj().T
    err=norm(A@xp-f)
    return xp,Q,dict(rows=len(f),rank=rank,nullity=Q.shape[1],hard_target_defect=err,
                      hard_condition=float(s[0]/s[rank-1]),kernel_residual=norm(A@Q))

# Fixed dimensionless objective weights, not adaptive per-case pass thresholds.
WEIGHTS={"fluid_E":1.,"gap_E":1.,"fluid_D":.5,"gap_D":.5,"fluid_Z":2.,"gap_Z":2.,
         "fluid_Euler":1.,"surface_Euler":1.,"inner_Z":2.,"surface_J":1.,"surface_normal_E":1.}

def fit(H,b,op,rhs,xref=None):
    xp,Q,info=hard_space(H,b)
    A=np.vstack([w*op[k] for k,w in WEIGHTS.items()])
    y=np.concatenate([w*rhs[k] for k,w in WEIGHTS.items()])
    Aq=A@Q;v=y-A@xp
    # QR/SVD least squares, not normal equations. Preserve rank and attained optimum.
    z,_,rank,s=lstsq(Aq,v,cond=1e-12,lapack_driver="gelsd")
    x=xp+Q@z
    rr=A@x-y
    info.update(ls_rank=int(rank),ls_columns=Aq.shape[1],ls_condition=float(s[0]/s[rank-1]),
        weighted_residual=norm(rr),stationarity=norm(Aq.conj().T@rr)/max(norm(Aq)*norm(rr),1e-30),
        hard_residual=norm((H@x-b)/np.maximum(np.linalg.norm(H,axis=1),1e-30)))
    return x,info

def metrics(op,rhs,x):
    d={k:norm(a@x-rhs[k]) for k,a in op.items() if k not in ("fluid_metric","gap_metric","surface_metric","projected_surface_Euler")}
    den=max(norm(op["fluid_metric"]@x),1e-30)
    d["fluid_field_norm"]=den;d["gap_field_norm"]=norm(op["gap_metric"]@x)
    d["surface_field_norm"]=norm(op["surface_metric"]@x)
    d["weighted_residual"]=float(np.sqrt(sum((WEIGHTS[k]*d[k])**2 for k in WEIGHTS)))
    # No assertion of invariant energy normalization. Retain absolute residuals.
    d["surface_J_per_field"]=d["surface_J"]/max(d["surface_field_norm"],1e-30)
    d["fluid_E_per_field"]=d["fluid_E"]/den
    return d

def baseline(st,ext,drive):
    s=c.system(st["bg"],st["L"],st["n"],ext,len(st["ang"][0]))
    assert np.array_equal(s["ids"][0],st["ids"][0])
    return c.solve_coupled(s,ext,drive)["x"]

def run_case(bg,name,L,n,outdir,mode,ablation=False):
    ext=c.source_map(bg,name,L,HERE.parent/"G23_tensor_cap/BU8_L8.json")
    st=state(bg,L,n,ext,max(20,2*L+8))
    mms=Manufactured(bg) if mode=="mms" else None
    op,rhs=collect(st,mms)
    val,vrhs=collect(st,mms,validation=True)
    print("assembled",name,L,n,mode,st["size"],{k:a.shape[0] for k,a in op.items()},flush=True)
    drives=["mms"] if mms else ["fluid","metric"]
    rows=[];saved={}
    base_st=c.system(bg,L,n,ext,len(st["ang"][0])) if not mms else None
    for drive in drives:
        if mms:
            ref,leak=exact_coeffs(st,mms)
        else:
            ref=c.solve_coupled(base_st,ext,drive)["x"];leak=None
        H,b=boundary(st,drive,ref)
        bh=norm(H@ref-b)
        x0,i0=fit(H,b,op,rhs)
        keys=("projected_inner_Z","projected_surface_J")
        H1=np.vstack([H,*[op[k] for k in keys]])
        b1=np.r_[b,*[rhs[k] if mms else np.zeros(op[k].shape[0]) for k in keys]]
        x1,i1=fit(H1,b1,op,rhs)
        # Add the varied normal Einstein projection as an independent diagnostic,
        # not a further hard row: test its remaining leakage on a fresh grid.
        row=dict(model=name,L=L,n=n,mode=mode,drive=drive,unknowns=st["size"],
            exterior_dofs=ext["H"].shape[1],exterior_rank=ext["C"].shape[0],reference_hard_residual=bh,
            reference=metrics(op,rhs,ref),reference_test=metrics(val,vrhs,ref),
            soft=metrics(op,rhs,x0),soft_test=metrics(val,vrhs,x0),soft_fit=i0,
            closed=metrics(op,rhs,x1),closed_test=metrics(val,vrhs,x1),closed_fit=i1,
            reference_norm=norm(ref),closed_norm=norm(x1),closed_change_relative=relative(x1,ref),
            target_norms={k:norm(v) for k,v in rhs.items()})
        if mms:
            row.update(mms_angular_leak=leak,soft_field_error=relative(x0,ref),closed_field_error=relative(x1,ref))
        if ablation and not mms:
            # Strictly same *full* inner cut as reference (including metric).
            # Remove the duplicate seed row by taking the base MMS-form boundary.
            Hfix,bfix=boundary(st,"mms",ref)
            HF=np.vstack([Hfix,*[op[k] for k in keys]])
            bf=np.r_[bfix,*[np.zeros(op[k].shape[0]) for k in keys]]
            xf,inf=fit(HF,bf,op,rhs)
            HE=np.vstack([HF,op["projected_surface_Euler"]])
            be=np.r_[bf,np.zeros(op["projected_surface_Euler"].shape[0])]
            xe,ine=fit(HE,be,op,rhs)
            for label,xk,ik in (("fixed_inner",xf,inf),("fixed_inner_euler",xe,ine)):
                row[label]=dict(train=metrics(op,rhs,xk),test=metrics(val,vrhs,xk),fit=ik,
                    projected_surface_Euler=norm(op["projected_surface_Euler"]@xk),
                    test_projected_surface_Euler=norm(val["projected_surface_Euler"]@xk),
                    full_inner_difference=norm(xk[st["ids"][0][0]]-ref[st["ids"][0][0]]))
                saved[drive+"_"+label]=xk
        rows.append(row)
        for tag,x in (("reference",ref),("soft",x0),("closed",x1)):
            saved[drive+"_"+tag]=x
        print("result",name,L,n,drive,dict(ref_test=row["reference_test"]["weighted_residual"],
             soft_test=row["soft_test"]["weighted_residual"],closed_test=row["closed_test"]["weighted_residual"],
             ref_flux=row["reference_test"]["surface_J"],closed_flux=row["closed_test"]["surface_J"],
             closed_inner=row["closed_test"]["inner_Z"],normal=row["closed_test"]["surface_normal_E"],
             hard=i1,field_error=row.get("closed_field_error")),flush=True)
    np.savez_compressed(outdir/(name+"_"+mode+f"_L{L}_n{n}"+("_ablation" if ablation else "")+".npz"),**saved)
    return rows

def main(packets,out,case,ablation=False):
    out.parent.mkdir(parents=True,exist_ok=True)
    name,mode,L,n=case.split(":");L=int(L);n=int(n)
    bg=cap.load_packet(packets,name)
    data=dict(schema="G23.constraint_closure.v1",packet=name,packet_sha256=bg.manifest["packet_sha256"],
              W=[W.real,W.imag],m=AZ,weights=WEIGHTS,analytic_spherical=analytic_check(),
              rows=run_case(bg,name,L,n,out.parent,mode,ablation))
    out.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("output",type=Path)
    p.add_argument("case",help="packet:mode:L:n (mode=mms or driven)")
    p.add_argument("--ablation",action="store_true")
    a=p.parse_args();main(a.packets,a.output,a.case,a.ablation)
