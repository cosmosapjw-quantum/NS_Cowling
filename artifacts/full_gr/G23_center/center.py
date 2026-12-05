"""Center-regular Cartesian-helicity core and condensed Cauchy trace coupling."""
import argparse
import json
import sys
from pathlib import Path
import numpy as np
from scipy.linalg import svd,lstsq,block_diag
from scipy.special import spherical_jn
from numpy.polynomial.chebyshev import Chebyshev

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"G23_closure"))
import closure as a
from closure import c,cap,old,NormalizedPoint,Point,W,AZ,N,M

def norm(x):return float(np.linalg.norm(x))
def rel(a,b):return norm(a-b)/max(norm(b),1e-30)

def radial(ell,p,r,R):
    """(r/R)^ell T_k(2(r/R)^2-1), first and second physical derivatives."""
    ell=np.asarray(ell,dtype=int); t=r/R; z=2*t*t-1
    u=t**ell
    du=np.zeros(len(ell));dd=np.zeros(len(ell))
    m=ell>0;du[m]=ell[m]*t**(ell[m]-1)/R
    m=ell>1;dd[m]=ell[m]*(ell[m]-1)*t**(ell[m]-2)/R**2
    T=[Chebyshev.basis(k) for k in range(p)]
    v=np.array([f(z) for f in T])
    dv=np.array([f.deriv()(z) for f in T])*4*r/R**2
    ddv=np.array([f.deriv(2)(z) for f in T])*(4*r/R**2)**2+np.array([f.deriv()(z) for f in T])*4/R**2
    return np.array([u[:,None]*v,du[:,None]*v+u[:,None]*dv,
                     dd[:,None]*v+2*du[:,None]*dv+u[:,None]*ddv])

def flat_checks():
    rows=[];R=.8
    for ell in range(7):
        for p in (3,5,7):
            r=(np.arange(2*p)+.5)*R/(2*p)
            rv=np.array([radial([ell],p,x,R)[:,0] for x in r])
            rr=rv[:,2]+2/r[:,None]*rv[:,1]+(W*W-ell*(ell+1)/r[:,None]**2)*rv[:,0]
            h=radial([ell],p,R,R)[0,0:1]
            u,info=constrained(h,np.ones(1),rr,np.zeros(len(r)))
            t=np.linspace(.007,R,81)
            vv=np.array([radial([ell],p,x,R)[:,0]@u for x in t])
            z=spherical_jn(ell,W*t)/spherical_jn(ell,W*R)
            exact=W*spherical_jn(ell,W*R,True)/spherical_jn(ell,W*R)
            d=radial([ell],p,R,R)[1,0]@u
            # Explicit center and parity control for every radial basis.
            ce=radial([ell],p,0.,R)
            parity=norm(radial([ell],p,-.33,R)-np.array([(-1.)**ell,(-1.)**(ell+1),(-1.)**ell])[:,None,None]*radial([ell],p,.33,R))
            strong=vv[:,2]+2/t*vv[:,1]+(W*W-ell*(ell+1)/t**2)*vv[:,0]
            rows.append(dict(ell=ell,p=p,field_error=rel(vv[:,0],z),dtn_error=float(abs(d-exact)/max(abs(exact),1e-30)),
                             strong_max=float(max(abs(strong))),center_value_max=float(max(abs(ce[0,0]))),
                             center_derivative_max=float(max(abs(ce[1,0]))),parity_error=parity,
                             fit=info))
    return rows

class MMS:
    """Independent smooth Cartesian polynomial sources, m=2.
    No homogeneous gauge claim: Z is evaluated as a prescribed source.
    """
    def __init__(self,L,kind="polynomial"):
        self.L=L
        self.tm=cap.angular(AZ,L,20)[2]
        self.vm=c.fluid_angular(AZ,L,np.array([.9]))[0]
        self.b=c.INNER
        self.kind=kind
        self.t0=next(j for j,(i,l,k) in enumerate(self.tm) if cap.PAIR[i]==(1,1) and l==0)
        self.t1=next(j for j,(i,l,k) in enumerate(self.tm) if cap.PAIR[i]==(0,1) and l==1)
        self.v0=next(j for j,(i,l,k) in enumerate(self.vm) if i==0 and l==1)
        self.v1=next(j for j,(i,l,k) in enumerate(self.vm) if i==2 and l==2)
    def amplitudes(self,r,side):
        R=r/self.b
        f=(1-R*R)**2
        u=np.zeros(len(self.tm),complex);v=np.zeros(len(self.vm),complex)
        u[self.t0]=f;u[self.t1]=(.27+.11j)*R*f
        if side==0:
            v[self.v0]=(.16-.06j)*R*f
            v[self.v1]=.09j*R**2*f
        return u,v
    def psi_xi(self,r,t,side):
        P,*_=cap.point_angular(self.tm,t)
        _,V,*_=c.fluid_angular(AZ,self.L,np.array([t]))
        E,T,*_=cap.frame_jets(r,t)
        u,v=self.amplitudes(r,side)
        psi=cap.unpack(T@P@u)
        # Independent contravector transformation from covector frame.
        xi=np.linalg.solve(cap.flat_metric_jet(r,t)[0],E.T[:,1:])@V[0]@v
        return psi,xi[1:]
    def psi(self,r,t):
        return self.psi_xi(r,t,1)[0]
    def data(self,pt,side):
        r,t=pt.x
        def field(x):
            p,xi=self.psi_xi(*x,side)
            h=cap.pack(cap.trace_reverse(pt.bg.fields(x)[0],p))
            return np.r_[h,xi]
        v,d,dd=old.jets(field,np.array([r,t]),min(.0003,r/30),np.zeros(4))
        return np.array([v,d[1],d[2],dd[1,1],dd[1,2],dd[2,2]])

def constrained(H,b,A,f,rtol=1e-12):
    xp,Q,info=a.hard_space(H,b)
    AQ=A@Q
    z,_,rank,s=lstsq(AQ,f-A@xp,cond=rtol,lapack_driver="gelsd")
    x=xp+Q@z; rr=A@x-f
    info.update(ls_rank=int(rank),ls_columns=Q.shape[1],ls_condition=float(s[0]/s[rank-1]),
        residual=norm(rr),hard_residual=norm((H@x-b)/np.maximum(np.linalg.norm(H,axis=1),1e-30)),
        stationarity=norm(AQ.conj().T@rr)/max(norm(AQ)*norm(rr),1e-30))
    return x,info

def response(B,A,f,rtol=1e-12):
    """Minimizing a core residual with exact boundary trace B a=z.
    Return affine response a=L z+offset and rank information.
    """
    sc=np.linalg.norm(B,axis=1)
    assert min(sc)>0
    u,s,vh=svd(B/sc[:,None],full_matrices=True)
    rank=int(np.sum(s>1e-11*s[0]))
    if rank!=B.shape[0]:raise ValueError(("trace rank",rank,B.shape,s))
    Q=vh[rank:].conj().T
    P=(vh[:rank].conj().T/s[None,:])@u.conj().T/sc[None,:]
    AQ=A@Q
    Z,_,r,ss=lstsq(AQ,np.column_stack((-A@P,f)),cond=rtol,lapack_driver="gelsd")
    L=P+Q@Z[:,:-1];off=Q@Z[:,-1]
    return L,off,dict(trace_rank=rank,trace_rows=B.shape[0],trace_cols=B.shape[1],
        trace_condition=float(s[0]/s[-1]),internal_rank=int(r),internal_cols=Q.shape[1],
        internal_condition=float(ss[0]/ss[r-1]),right_inverse_error=norm(B@L-np.eye(len(B))),
        offset_trace_error=norm(B@off),normal_stationarity=norm(AQ.conj().T@(A@L))/max(norm(AQ)*norm(A@L),1e-30))

DEFAULT_CHART=c.chart_at

def spherical_chart(R0):
    """Sphere-to-oblate collar with constant endpoint slopes, same exterior."""
    def chart(shape,side,s,chart_kind="smooth"):
        if side==1:return DEFAULT_CHART(shape,side,s,chart_kind)
        if chart_kind!="smooth":raise ValueError("sphere chart requires smooth variant")
        X,Xt,Xtt=shape
        q=s+1.;f=q*q*(3-2*q);fp=6*q*(1-q);fpp=6-12*q
        A=X-R0-c.DEPTH;b=c.DEPTH+A*fp
        assert b>0 and X>R0
        return R0+c.DEPTH*q+A*f,(b,Xt*fp,A*fpp,Xt*f,Xtt*f)
    return chart

def cut_at(st,t):
    if st.get("cut_radius") is not None:return st["cut_radius"]
    return c.full_surface(st["bg"],t)[0]-c.DEPTH

def core_state(st,p):
    ell=np.array([x[1] for x in st["ang"][2]]+[x[1] for x in st["vm"]])
    Q=len(ell);R=max(cut_at(st,t) for t in st["ang"][0])
    # Fixed physical radial coordinate. A spherical r^ell parity basis stays
    # regular at the center even for oblate cuts.
    return dict(st=st,p=p,ell=ell,Q=Q,R=R,size=Q*p)

def core_basis(cs,pt,r,t,P,Pt,Ptt,V,Vt,Vtt):
    B,_=c.physical_basis(pt,r,t,P,Pt,Ptt,V,Vt,Vtt,(1.,0.,0.,0.,0.))
    rr=radial(cs["ell"],cs["p"],r,cs["R"])
    return np.einsum("dkij,djp->kijp",B,rr,optimize=True).reshape(6,N,cs["size"])

def core_collect(cs,mms,validation=False):
    st=cs["st"];L=st["L"];nq=len(st["ang"][0])+(5 if validation else 0)
    th,wg,_,P,Pt,Ptt=cap.angular(AZ,L,nq)
    _,V,Vt,Vtt=c.fluid_angular(AZ,L,th)
    cuts=[cut_at(st,t) for t in th]
    p=cs["p"]
    # Train and test at disjoint physical radial fractions of the oblate cut.
    # Do not evaluate the singular spherical coordinate formulas at x=0.
    fr=(np.arange(2*p)+.5)/(2*p) if not validation else np.array([.073,.233,.413,.697,.917])
    ops={};rhs={}
    def store(k,A,b,w):
        ops.setdefault(k,[]).append(w*A);rhs.setdefault(k,[]).append(w*b)
    for i,s in enumerate(fr):
        for j,t in enumerate(th):
            r=cuts[j]*s
            h=min(c.STEP,r/12)
            pt=NormalizedPoint(st["maps"][0],np.array([r,t]),h)
            E,T,*_=cap.frame_jets(r,t);invE=np.linalg.inv(E);invT=np.linalg.inv(T)
            B=core_basis(cs,pt,r,t,P[j],Pt[j],Ptt[j],V[j],Vt[j],Vtt[j])
            local=[]
            for d in range(6):
                for k in range(N):
                    u=np.zeros((6,N),complex);u[d,k]=1
                    local.append(a.eval_local(pt,u,None,invE,invT,True,False,True,None))
            f=a.eval_local(pt,mms.data(pt,0),None,invE,invT,True,False,True,None)
            for k in ("E","D","Z","Euler","metric"):
                loc=np.asarray([x[k] for x in local]).T.reshape(-1,6,N)
                mat=np.einsum("akv,kvj->aj",loc,B,optimize=True)
                store(k,mat,f[k],np.sqrt(wg[j]/len(fr)))
    return {k:np.concatenate(v,axis=0) for k,v in ops.items()},{k:np.concatenate(v) for k,v in rhs.items()}

def traces(cs,validation=False):
    st=cs["st"];L=st["L"];nq=len(st["ang"][0])+(5 if validation else 0)
    th,wg,_,P,*_=cap.angular(AZ,L,nq)
    _,V,*_=c.fluid_angular(AZ,L,th)
    z=[];d=[];proj=[]
    for j,t in enumerate(th):
        r=cut_at(st,t)
        A=block_diag(P[j],V[j])*np.sqrt(wg[j])
        rr=radial(cs["ell"],cs["p"],r,cs["R"])
        proj.append(A);z.append((A[:,:,None]*rr[0][None,:,:]).reshape(13,-1))
        d.append((A[:,:,None]*rr[1][None,:,:]).reshape(13,-1))
    U=np.vstack(proj);C0=np.vstack(z);C1=np.vstack(d)
    B0=U.T@C0;B1=U.T@C1
    assert norm(U.T@U-np.eye(cs["Q"]))<1e-10
    return U,C0,C1,B0,B1

def cut_map(st):
    Q=st["K"]+st["F"];i=st["ids"][0]
    G=np.zeros((2*Q,st["size"]),complex)
    G[:Q,i[0]]=np.eye(Q)
    for j in range(st["n"]):
        G[Q:,i[j]]=st["D"][0][0,j]/c.DEPTH*np.eye(Q)
    return G

def core_objective(op,rhs,trace):
    U,C0,C1,B0,B1=trace
    A=np.vstack([op["E"],.5*op["D"],2*op["Z"],op["Euler"],C0-U@B0,C1-U@B1])
    f=np.r_[rhs["E"],.5*rhs["D"],2*rhs["Z"],rhs["Euler"],np.zeros(len(C0)+len(C1))]
    return A,f

def core_reference(cs,mms):
    # Exact analytic radial-polynomial coefficients in the chosen basis, fitted
    # at independent physical radii (not on the oblate mapped grid).
    p=cs["p"];rs=(np.arange(2*p)+.3)*cs["R"]/(2*p)
    M=np.array([radial(cs["ell"],p,r,cs["R"])[0] for r in rs])
    Y=np.array([np.r_[*mms.amplitudes(r,0)] for r in rs])
    coef=np.array([lstsq(M[:,j],Y[:,j])[0] for j in range(cs["Q"])])
    return coef.ravel(),rel(np.einsum("qjp,jp->qj",M,coef),Y)

def collar_reference(st,mms):
    th,wg,_,P,*_=st["ang"];_,V,*_=c.fluid_angular(AZ,st["L"],th)
    x=np.zeros(st["size"],complex);maxleak=0.
    for side in (0,1):
        for i,s in enumerate(st["nodes"][side]):
            vals=[];Ps=[]
            for j,t in enumerate(th):
                r,_=c.chart_at(c.full_surface(st["bg"],t),side,s)
                u,v=mms.amplitudes(r,side)
                A=block_diag(P[j],V[j]) if side==0 else P[j]
                vals.append(A@(np.r_[u,v] if side==0 else u));Ps.append(A)
            vals=np.asarray(vals);Ps=np.asarray(Ps)
            coeff=np.einsum("qik,q,qi->k",Ps,wg,vals)
            x[st["ids"][side][i]]=coeff
            if norm(vals)>1e-9:maxleak=max(maxleak,rel(np.einsum("qik,k->qi",Ps,coeff),vals))
    return x,maxleak

def core_metrics(op,rhs,trace,G,x,y):
    U,C0,C1,B0,B1=trace
    q=U.shape[1];z=G@y
    d={k:norm(op[k]@x-rhs[k]) for k in ("E","D","Z","Euler")}
    d.update(metric_norm=norm(op["metric"]@x),trace_value=norm(C0@x-U@z[:q]),
             trace_radial=norm(C1@x-U@z[q:]),
             projected_value=norm(B0@x-z[:q]),projected_radial=norm(B1@x-z[q:]))
    d["weighted_residual"]=float(np.sqrt(d["E"]**2+.25*d["D"]**2+4*d["Z"]**2+d["Euler"]**2+d["trace_value"]**2+d["trace_radial"]**2))
    return d

def field_error(op,x,ref):
    return rel(op["metric"]@x,op["metric"]@ref)

def source_residual(op,rhs,x):
    return norm(np.r_[op["E"]@x-rhs["E"],.5*(op["D"]@x-rhs["D"]),2*(op["Z"]@x-rhs["Z"]),op["Euler"]@x-rhs["Euler"]])

def driven_ablation(cs,op,trace,G):
    """Can old collar artificial inner data be continued through a homogeneous regular core?"""
    st=cs["st"];U,C0,C1,B0,B1=trace
    if st["L"]!=4 or st["n"]!=7 or st.get("cut_radius") is not None:return []
    if st["bg"].manifest.get("model_id")!="id_BU8_401":return []
    path=HERE.parent/"G23_closure/id_BU8_401_driven_L4_n7_ablation.npz"
    zero={k:np.zeros(A.shape[0],complex) for k,A in op.items()}
    A,f=core_objective(op,zero,trace)
    L,b,info=response(B0,A,f)
    C,b2,info2=response(np.vstack([B0,B1]),A,f)
    rows=[]
    with np.load(path,allow_pickle=False) as data:
        for drive in ("fluid","metric"):
            for tag in ("reference","closed","fixed_inner_euler"):
                y=data[drive+"_"+tag];z=G@y;q=len(B0)
                x=L@z[:q]+b;xx=C@z+b2
                rows.append(dict(drive=drive,tag=tag,dirichlet_trace_rank=info["trace_rank"],
                      value_trace_error=norm(B0@x-z[:q]),relative_derivative_mismatch=rel(B1@x,z[q:]),
                      dirichlet_residual=norm(A@x),cauchy_residual=norm(A@xx),
                      core_field_norm=norm(op["metric"]@xx),
                      cauchy_trace_error=norm(np.r_[B0@xx,B1@xx]-z)))
    return rows

def run(packets,name,L,n,p,out,cut_radius=None):
    c.chart_at=DEFAULT_CHART if cut_radius is None else spherical_chart(cut_radius)
    bg=cap.load_packet(packets,name);ext=c.source_map(bg,name,L,HERE.parent/"G23_tensor_cap/BU8_L8.json")
    st=a.state(bg,L,n,ext,max(20,2*L+8));st["cut_radius"]=cut_radius
    cs=core_state(st,p);mms=MMS(L)
    op,rhs=core_collect(cs,mms)
    test,trhs=core_collect(cs,mms,True)
    trace=traces(cs);vtrace=traces(cs,True)
    U,C0,C1,B0,B1=trace
    B=np.vstack([B0,B1]);G=cut_map(st)
    R,f=core_objective(op,rhs,trace)
    LM,off,info=response(B,R,f)
    LD,od,dinfo=response(B0,R,f)
    cr,ce=core_reference(cs,mms);yr,yleak=collar_reference(st,mms)
    z=B@cr;cx=LD@z[:cs["Q"]]+od
    print("core assembled",name,L,n,p,cs["size"],st["size"],info,flush=True)
    co,cf=a.collect(st,mms);vo,vf=a.collect(st,mms,True)
    # Drop every prescribed inner-cut row. The center regular core supplies
    # the trace and radial derivative via the two Cauchy projection rows.
    H,b=a.boundary(st,"mms",np.zeros(st["size"],complex))
    H=H[cs["Q"]:];b=b[cs["Q"]:]
    H=np.vstack([H,co["projected_surface_J"],co["projected_surface_Euler"]])
    b=np.r_[b,cf["projected_surface_J"],cf["projected_surface_Euler"]]
    A=np.vstack([w*co[k] for k,w in a.WEIGHTS.items()])
    g=np.concatenate([w*cf[k] for k,w in a.WEIGHTS.items()])
    LG=LM@G
    D=np.vstack([R@LG,A]);d=np.r_[f-R@off,g]
    y,fit=constrained(H,b,D,d)
    x=LG@y+off
    # Independent monolithic hard-matching least squares; no affine response
    # matrices used in this solve.
    Hm=np.block([[B,-G],[np.zeros((len(H),cs["size"]),complex),H]])
    bm=np.r_[np.zeros(len(B),complex),b]
    Am=block_diag(R,A);fm=np.r_[f,g]
    xx,mono=constrained(Hm,bm,Am,fm)
    ct=core_metrics(test,trhs,vtrace,G,x,y);col=a.metrics(vo,vf,y)
    ct0=core_metrics(test,trhs,vtrace,G,cr,yr);col0=a.metrics(vo,vf,yr)
    oldrows=driven_ablation(cs,op,trace,G)
    row=dict(packet=name,packet_sha256=bg.manifest["packet_sha256"],L=L,n=n,p=p,W=[W.real,W.imag],m=AZ,
             core_radius_scale=cs["R"],core_unknowns=cs["size"],collar_gap_unknowns=st["size"],
             trace_dimension=cs["Q"],cauchy_dimension=len(B),core_response=info,dirichlet_response=dinfo,
             reference_core_coefficient_error=ce,reference_collar_angular_leak=yleak,
             dirichlet_test=dict(coefficient_error=rel(cx,cr),derivative_error=rel(B1@cx,z[cs["Q"]:]),
                  offgrid_source_residual=source_residual(test,trhs,cx)),
             condensed=fit,monolithic=mono,monolithic_solution_difference=rel(xx,np.r_[x,y]),
             monolithic_residual_difference=abs(mono["residual"]-fit["residual"]),
             core_coefficient_error=rel(x,cr),collar_coefficient_error=rel(y,yr),
             core_metric_field_error=field_error(test,x,cr),
             collar_metric_field_error=rel(vo["fluid_metric"]@y,vo["fluid_metric"]@yr),
             core_train=core_metrics(op,rhs,trace,G,x,y),core_test=ct,collar_train=a.metrics(co,cf,y),collar_test=col,
             reference_core_test=ct0,reference_collar_test=col0,
             outer_trace_norm=norm(y[st["ids"][1][-1]]),core_metric_norm=ct["metric_norm"],
             test_surface_Euler_projected=norm(vo["projected_surface_Euler"]@y-vf["projected_surface_Euler"]),
             test_combined_residual=float(np.hypot(ct["weighted_residual"],col["weighted_residual"])),
             old_artificial_trace_ablation=oldrows,source_norm=norm(np.r_[f,g]),
             center_basis_parity_max=max(norm(radial(cs["ell"],p,-.32,cs["R"])-np.array([(-1.)**cs["ell"],(-1.)**(cs["ell"]+1),(-1.)**cs["ell"]])[:,:,None]*radial(cs["ell"],p,.32,cs["R"])) for _ in range(1)),
             flat_controls=flat_checks())
    if cut_radius is not None:row["cut_radius"]=cut_radius
    out.write_text(json.dumps(row,indent=2,allow_nan=False)+"\n")
    np.savez_compressed(out.with_suffix(".npz"),core=x,collar_gap=y,core_reference=cr,collar_reference=yr,
         core_affine_map=LM,core_offset=off,core_dirichlet_map=LD,core_dirichlet_offset=od,
         projected_value=B0,projected_radial=B1,collar_cut=G,
         trace=G@y,ell=cs["ell"],radial_nodes=np.array(st["nodes"]),
         tensor_modes=np.array(st["ang"][2]),fluid_modes=np.array(st["vm"]),R=cs["R"])
    print("result",name,L,n,p,{k:row[k] for k in ("core_coefficient_error","collar_coefficient_error","monolithic_solution_difference","core_metric_field_error","collar_metric_field_error","test_combined_residual","dirichlet_test","condensed","monolithic")},flush=True)
    print("core test",ct,"collar test",col,"old trace",oldrows,flush=True)

if __name__=="__main__":
    q=argparse.ArgumentParser(description=__doc__)
    q.add_argument("packets",type=Path);q.add_argument("output",type=Path)
    q.add_argument("packet",choices=("id_BU0_401","id_BU8_401"))
    q.add_argument("--L",type=int,default=4);q.add_argument("--n",type=int,default=7);q.add_argument("--p",type=int,default=4)
    q.add_argument("--cut-radius",type=float)
    x=q.parse_args();run(x.packets,x.packet,x.L,x.n,x.p,x.output,x.cut_radius)
