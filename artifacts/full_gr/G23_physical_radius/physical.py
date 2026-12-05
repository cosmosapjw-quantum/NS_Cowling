"""Physical-radius, center-regular interior plus C1 interface-enriched vacuum.
No production changes. Reuses locked G23 parity-regular equilibrium and DtN.
"""
import argparse,hashlib,json,sys
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.linalg import lstsq,svd
from numpy.polynomial.chebyshev import Chebyshev
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"G23_center"))
sys.path.insert(0,str(HERE.parent/"G23_parity"))
import center as m
from center import a,c,cap,old,NormalizedPoint,Point,W,AZ,N,M
from regular_background import RegularBackground

def norm(x):return float(np.linalg.norm(x))
def rel(x,y):return norm(x-y)/max(norm(y),1e-30)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dec(x):return np.array(x["real"])+1j*np.array(x["imag"])
def mask_jet(r,shape):
    """Cubic B(q), q=(r-X)/(R-X), physical r/theta derivatives."""
    X,Xt,Xtt=shape;R=c.INNER;d=R-X
    q=(r-X)/d
    qr=1/d;qt=(r-R)*Xt/d**2
    qrt=Xt/d**2;qtt=(r-R)*(Xtt/d**2+2*Xt*Xt/d**3)
    f=q*q*(3-2*q);fp=6*q*(1-q);fpp=6-12*q
    return np.array([f,fp*qr,fp*qt,fpp*qr**2,fpp*qr*qt+fp*qrt,fpp*qt**2+fp*qtt])
def multiply(j,b):
    v,r,t,rr,rt,tt=b
    return np.array([v*j[0],v*j[1]+r*j[0],v*j[2]+t*j[0],
        v*j[3]+2*r*j[1]+rr*j[0],v*j[4]+r*j[2]+t*j[1]+rt*j[0],
        v*j[5]+2*t*j[2]+tt*j[0]])

def radial_control():
    from numpy.polynomial import Polynomial
    rows=[]
    X=lambda t:.79+.12*np.sin(t)**2
    shape=lambda t:(X(t),.12*np.sin(2*t),.24*np.cos(2*t))
    for r,t in ((.93,.7),(1.11,1.2),(1.19,2.1)):
        for h in (.002,.001,.0005):
            v,d,dd=old.jets(lambda x:np.array(mask_jet(x[0],shape(x[1]))[0]),np.array([r,t]),h,np.zeros(4))
            analytic=mask_jet(r,shape(t))
            num=np.array([v,d[1],d[2],dd[1,1],dd[1,2],dd[2,2]])
            rows.append(dict(r=r,t=t,h=h,error=norm(num-analytic)/max(norm(analytic),1)))
    for t in (.2,.9,np.pi/2,2.2):
        X0=shape(t)[0]
        assert norm(mask_jet(X0,shape(t))[:3])<1e-14
        assert norm(mask_jet(c.INNER,shape(t))[:3]-[1,0,0])<1e-14
    return rows

def load(packets,name,L):
    base=cap.load_packet(packets,name);bg=RegularBackground(base,24,5)
    prev=HERE.parent/"G23_parity"
    if name=="id_BU0_401":label="BU0_L4_n11_p6"
    else:label={4:"BU8_L4_n7_p4_sphere",6:"BU8_L6_n11_p6_sphere"}[L]
    assert L in (4,6) and (name!="id_BU0_401" or L==4)
    d=json.loads((prev/(label+".json")).read_text())
    f=prev/d["exterior_path"];e=json.loads(f.read_text())
    assert sha(f)==d["exterior_sha256"]
    assert bg.identity==d["interpolation_identity"]==e["interpolation_identity"]
    assert bg.manifest["packet_sha256"]==e["packet_sha256"]
    op=e["row"]["operators"]
    ext=dict(T=dec(op["corrected_inner_DtN"]),H=dec(op["inner_constraint_basis"]),TH=dec(op["restricted_inner_DtN"]),
             C=dec(op["projected_inner_gauge_map"]),modes=e["row"]["modes_order"])
    return bg,ext,d,f

def make_state(bg,L,p,n,nq,ext,cut):
    ang=cap.angular(AZ,L,nq);vm,*_=c.fluid_angular(AZ,L,ang[0])
    ell=np.array([v[1] for v in ang[2]]+[v[1] for v in vm]);K=len(ang[2]);Q=len(ell)
    assert [list(v) for v in ang[2]]==ext["modes"]
    return dict(bg=bg,L=L,p=p,n=n,nq=nq,ext=ext,cut=cut,ell=ell,K=K,Q=Q,F=Q-K,
                size=(Q+K)*p,base_size=Q*p,R=c.INNER,maps=(c.Layer(bg),c.Layer(bg,vacuum=True)))

def basis(st,pt,r,t,P,Pt,Ptt,V,Vt,Vtt,shape,side):
    p,K,Q=st["p"],st["K"],st["Q"]
    B,_=c.physical_basis(pt,r,t,P,Pt,Ptt,V if side==0 else None,
            Vt if side==0 else None,Vtt if side==0 else None,(1.,0.,0.,0.,0.))
    ell=st["ell"] if side==0 else st["ell"][:K]
    rr=m.radial(ell,p,r,st["R"])
    base=np.einsum("dkij,djp->kijp",B,rr,optimize=True).reshape(6,N if side==0 else M,len(ell)*p)
    full=np.zeros((6,N if side==0 else M,st["size"]),complex)
    full[:,:,:len(ell)*p]=base
    if side==1:full[:,:,Q*p:]=multiply(base,mask_jet(r,shape))
    return full

def point(st,side,r,t,shape,P,Pt,Ptt,V,Vt,Vtt,kind,mms):
    h=min(c.STEP,r/12)
    pt=(NormalizedPoint if side==0 else Point)(st["maps"][side],np.array([r,t]),h)
    B=basis(st,pt,r,t,P,Pt,Ptt,V,Vt,Vtt,shape,side)
    E,T,*_=cap.frame_jets(r,t);invE=np.linalg.inv(E);invT=np.linalg.inv(T)
    k=np.array([0.,1.,-shape[1],0.]);normal=pt.inv@k/np.sqrt((k@pt.inv@k).real)
    flux=kind=="surface";eu=side==0 and kind!="cut"
    Fbg=old.einstein(pt.g,pt.dg,pt.ddg)-8*np.pi*pt.bg.stress(pt.x) if flux else None
    vals=[]
    for j in range(6):
        for i in range(N if side==0 else M):
            d=np.zeros((6,N),complex);d[j,i]=1.
            vals.append(a.eval_local(pt,d,normal,invE,invT,side==0,flux,eu,Fbg))
    out={}
    for key in vals[0]:
        op=np.asarray([v[key] for v in vals]).T.reshape(-1,6,N if side==0 else M)
        out[key]=np.einsum("akv,kvj->aj",op,B,optimize=True)
    f=a.eval_local(pt,mms.data(pt,side),normal,invE,invT,side==0,flux,eu,Fbg)
    return out,f,B

def collect(st,mms,validate=False,nq=None):
    L,p,n=st["L"],st["p"],st["n"]
    nq=nq or st["nq"]+(5 if validate else 0)
    ang=cap.angular(AZ,L,nq);th,wg,_,P,Pt,Ptt=ang
    _,V,Vt,Vtt=c.fluid_angular(AZ,L,th)
    shapes=[c.full_surface(st["bg"],t) for t in th]
    chart=m.spherical_chart(st["cut"]) if st["cut"] is not None else m.DEFAULT_CHART
    cut=[st["cut"] if st["cut"] is not None else X[0]-c.DEPTH for X in shapes]
    # Preserve prior region-wise sampling and weights for comparison.
    s0=(np.arange(2*p)+.5)/(2*p) if not validate else np.array([.073,.233,.413,.697,.917])
    s1=cap.cheb(n,-1.,0.)[0][1:-1] if not validate else -1+np.array([.173,.427,.761])
    s2=cap.cheb(n,0.,1.)[0][1:-1] if not validate else np.array([.173,.427,.761])
    ops={};rhs={};matches=[]
    def store(k,A,b,w):
        ops.setdefault(k,[]).append(w*A);rhs.setdefault(k,[]).append(w*b)
    for label,side,samples in (("core",0,s0),("fluid",0,s1),("gap",1,s2)):
        for s in samples:
            for j,t in enumerate(th):
                r=cut[j]*s if label=="core" else chart(shapes[j],side,s)[0]
                v,f,_=point(st,side,r,t,shapes[j],P[j],Pt[j],Ptt[j],V[j],Vt[j],Vtt[j],"bulk",mms)
                w=np.sqrt(wg[j]/len(samples))
                for k in ("E","D","Z","metric")+(("Euler",) if side==0 else ()):
                    store(label+"_"+k,v[k],f[k],w)
    for j,t in enumerate(th):
        w=np.sqrt(wg[j]);shape=shapes[j];r=shape[0]
        v,f,_=point(st,0,cut[j],t,shape,P[j],Pt[j],Ptt[j],V[j],Vt[j],Vtt[j],"cut",mms)
        store("inner_Z",v["Z"],f["Z"],w)
        vm,fm,Bm=point(st,0,r,t,shape,P[j],Pt[j],Ptt[j],V[j],Vt[j],Vtt[j],"surface",mms)
        vp,fp,Bp=point(st,1,r,t,shape,P[j],Pt[j],Ptt[j],V[j],Vt[j],Vtt[j],"surface",mms)
        matches.append(norm(Bp[:3,:M]-Bm[:3,:M]))
        for k in ("J","normal_E","Z","Zcheck","split","Qnormal"):
            store("surface_"+k,vp[k]-vm[k],fp[k]-fm[k],w)
        store("surface_Euler",vm["Euler"],fm["Euler"],w)
        store("surface_metric",vm["metric"],fm["metric"],w)
    A={k:np.concatenate(v,axis=0) for k,v in ops.items()}
    f={k:np.concatenate(v,axis=0) for k,v in rhs.items()}
    G=cap.vector_projection(ang,AZ,L)
    Vg=(np.sqrt(wg)[:,None,None]*V).reshape(3*len(th),-1)
    for key,P in (("surface_J",G),("surface_Euler",Vg),("inner_Z",G),("surface_normal_E",G)):
        A["projected_"+key]=P.T@A[key];f["projected_"+key]=P.T@f[key]
    return A,f,max(matches)

def boundary(st):
    K,Q,p=st["K"],st["Q"],st["p"]
    rr=m.radial(st["ell"][:K],p,c.INNER,st["R"])
    trace=np.zeros((K,st["size"]),complex);der=trace.copy()
    # B=1 and B_r=0 at the spherical outer interface.
    for j in range(K):
        for offset in (0,Q*p):
            trace[j,offset+j*p:offset+(j+1)*p]=rr[0,j]
            der[j,offset+j*p:offset+(j+1)*p]=rr[1,j]
    ext=st["ext"];A=np.vstack([der-ext["T"]@trace,ext["C"]@trace])
    return A,np.zeros(A.shape[0],complex),trace,der

class EnrichedMMS(m.MMS):
    factor=.2-.08j
    def __init__(self,L,bg):
        super().__init__(L);self.bg=bg
    @lru_cache(maxsize=8192)
    def surface(self,t):
        return self.bg.surface_root(abs(np.cos(t)))/self.bg.re
    def psi_xi(self,r,t,side):
        psi,xi=super().psi_xi(r,t,side)
        if side==1:
            X=self.surface(t);q=(r-X)/(c.INNER-X)
            psi=psi*(1+self.factor*q*q*(3-2*q))
        return psi,xi

class OuterMMS(m.MMS):
    """Nonzero prescribed exterior Cauchy trace in the locked admissible subspace."""
    def __init__(self,L,ext):
        super().__init__(L)
        h=ext["H"];seed=np.zeros(h.shape[0],complex);seed[self.t0]=1.
        u=h@(h.conj().T@seed)
        self.outer=.08*u/norm(u)
        self.derivative=ext["T"]@self.outer
        ell=np.array([q[1] for q in self.tm]);self.ell=ell
        self.radial_b=(ell*self.outer-self.b*self.derivative)/2
    def amplitudes(self,r,side):
        u,v=super().amplitudes(r,side)
        t=r/self.b
        u+=t**self.ell*(self.outer+self.radial_b*(1-t*t))
        return u,v

def reference(st,mms):
    # The continuous polynomial target is fitted at independent physical radii,
    # not via a discrete PDE residual matrix.
    cs=dict(p=st["p"],ell=st["ell"],R=st["R"],Q=st["Q"])
    x,err=m.core_reference(cs,mms)
    y=mms.factor*x[:st["K"]*st["p"]] if isinstance(mms,EnrichedMMS) else np.zeros(st["K"]*st["p"],complex)
    return np.r_[x,y],err

WEIGHTS=dict(a.WEIGHTS,core_E=1.,core_D=.5,core_Z=2.,core_Euler=1.)
def residual(A,f,x):
    d={k:norm(v@x-f[k]) for k,v in A.items() if not k.endswith("_metric")}
    for tag in ("core","fluid","gap","surface"):d[tag+"_metric_norm"]=norm(A[tag+"_metric"]@x)
    d["weighted"]=float(np.sqrt(sum((WEIGHTS[k]*d[k])**2 for k in WEIGHTS)))
    return d
def stack(A,f):
    return np.vstack([w*A[k] for k,w in WEIGHTS.items()]),np.concatenate([w*f[k] for k,w in WEIGHTS.items()])

def solve_constrained(H,b,A,f,equilibrate=True):
    # Scale unknowns using fixed column norms of the residual matrix; hard
    # rows scaled separately. Solve in the nullspace with an SVD, not A^H A.
    s=np.maximum(np.linalg.norm(A,axis=0),1e-14) if equilibrate else np.ones(A.shape[1])
    hs=H/s[None,:];a0=A/s[None,:]
    rs=np.maximum(np.linalg.norm(hs,axis=1),1e-30);hs=hs/rs[:,None];bb=b/rs
    U,d,Vh=svd(hs,full_matrices=True)
    rank=int(np.count_nonzero(d>d[0]*1e-11))
    xp=Vh[:rank].conj().T@((U[:,:rank].conj().T@bb)/d[:rank])
    Q=Vh[rank:].conj().T
    AQ=a0@Q;w,_,rank2,sv=lstsq(AQ,f-a0@xp,cond=1e-12,lapack_driver="gelsd")
    z=(xp+Q@w)/s
    r=A@z-f
    info=dict(rows=len(b),rank=rank,nullity=Q.shape[1],ls_rank=int(rank2),ls_cols=Q.shape[1],
        hard_compatibility=norm(hs@xp-bb),hard_residual=norm(hs@(s*z)-bb),unscaled_hard=norm(H@z-b),
        hard_condition=float(d[0]/d[rank-1]),ls_condition=float(sv[0]/sv[rank2-1]),
        weighted_residual=norm(r),stationarity=norm(AQ.conj().T@r)/max(norm(AQ)*norm(r),1e-30),
        column_scale_ratio=float(max(s)/min(s)))
    return z,info

def run(packets,name,out,L,p,n,nq,cut,enriched=False,nonzero_outer=False):
    bg,ext,prev,ef=load(packets,name,L)
    st=make_state(bg,L,p,n,nq,ext,cut)
    assert not (enriched and nonzero_outer)
    mms=OuterMMS(L,ext) if nonzero_outer else EnrichedMMS(L,bg) if enriched else m.MMS(L)
    A,f,match=collect(st,mms);V,v,match2=collect(st,mms,True)
    H,b,tr,dr=boundary(st);R,g=stack(A,f);ref,repr_err=reference(st,mms)
    print("assembled",name,L,p,n,nq,st["size"],R.shape,"reference",
          residual(V,v,ref)["weighted"],"boundary",norm(H@ref-b),"first jet",match,flush=True)
    rows={};raw={"reference":ref}
    for tag,hard_keys in (("outer_only",()),("surface_projected",("projected_surface_J","projected_surface_Euler"))):
        HH=np.vstack([H,*[A[k] for k in hard_keys]])
        bb=np.r_[b,*[f[k] for k in hard_keys]]
        x,info=solve_constrained(HH,bb,R,g)
        info2=None
        if tag=="surface_projected":
            y,info2=solve_constrained(HH,bb,R,g,False)
            info2["relative_solution_difference"]=rel(y,x)
        u=tr@x;du=dr@x;aa=ext["H"].conj().T@u
        rows[tag]=dict(fit=info,unscaled_fit=info2,train=residual(A,f,x),test=residual(V,v,x),
            coefficient_error=rel(x,ref),field_errors={k:rel(V[k+"_metric"]@x,V[k+"_metric"]@ref) for k in ("core","fluid","gap")},
            outer_trace_error=norm(u-ext["H"]@aa),outer_derivative_error=norm(du-ext["TH"]@aa),
            outer_trace_norm=norm(u),gap_enrichment_norm=norm(x[st["base_size"]:]))
        raw[tag]=x
        print("result",name,L,p,tag,rows[tag]["field_errors"],rows[tag]["test"]["weighted"],info,flush=True)
    # Nonzero jump-enrichment control: arbitrary enrichment coefficients give
    # no first-jet change, but nonzero second-jet surface response.
    rng=np.random.default_rng(613)
    enrich=np.r_[np.zeros(st["base_size"],complex),rng.normal(size=st["K"]*p)+1j*rng.normal(size=st["K"]*p)]
    data=dict(schema="G23.physical_radius.v1",packet=name,packet_sha256=bg.manifest["packet_sha256"],
        interpolation_identity=bg.identity,exterior_path=str(ef.relative_to(HERE.parent.parent.parent)),
        exterior_sha256=sha(ef),L=L,p=p,n=n,nq=nq,cut=cut,W=[W.real,W.imag],m=AZ,unknowns=st["size"],
        core_and_collar_shared=True,reference_repr_error=repr_err,first_jet_matrix_jump=max(match,match2),
        nontrivial_enrichment_flux=norm(A["surface_J"]@enrich),reference_train=residual(A,f,ref),
        reference_test=residual(V,v,ref),reference_outer_residual=norm(H@ref-b),
        predecessor=dict(label=ef.stem,test_combined_residual=prev["test_combined_residual"],
            reference_core_E=prev["reference_core_test"]["E"],reference_collar_E=prev["reference_collar_test"]["fluid_E"],
            reference_surface_J=prev["reference_collar_test"]["surface_J"],core_field_error=prev["core_metric_field_error"],
            collar_field_error=prev["collar_metric_field_error"]),
        radial_mask_controls=radial_control(),weights=WEIGHTS,rows=rows)
    data.update(enriched_target=enriched,nonzero_outer_target=nonzero_outer,reference_enrichment_norm=norm(ref[st["base_size"]:]),
                reference_outer_trace_norm=norm(tr@ref),reference_outer_derivative_norm=norm(dr@ref),
                surface_flux_target_norm=norm(f["surface_J"]),surface_flux_test_target_norm=norm(v["surface_J"]))
    out.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    np.savez_compressed(out.with_suffix(".npz"),**raw,trace_map=tr,derivative_map=dr,ell=st["ell"],
        tensor_modes=np.array(cap.angular(AZ,L,nq)[2]),fluid_modes=np.array(c.fluid_angular(AZ,L,cap.angular(AZ,L,nq)[0])[0]))
if __name__=="__main__":
    q=argparse.ArgumentParser(description=__doc__)
    q.add_argument("packets",type=Path);q.add_argument("packet");q.add_argument("out",type=Path)
    q.add_argument("--L",type=int,required=True);q.add_argument("--p",type=int,required=True)
    q.add_argument("--n",type=int,required=True);q.add_argument("--nq",type=int,default=20);q.add_argument("--cut",type=float)
    q.add_argument("--enriched",action="store_true");q.add_argument("--nonzero-outer",action="store_true")
    z=q.parse_args();run(z.packets,z.packet,z.out,z.L,z.p,z.n,z.nq,z.cut,z.enriched,z.nonzero_outer)
