"""G23 full-meridian finite fluid/gap coupling to a restricted exterior DtN."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import solve, svd, block_diag
from scipy.special import lpmv, gammaln

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"G23_tensor_cap"))
import shell as cap
sys.path.insert(0,str(HERE.parent/"G23_transmission/patch"))
from transmit import Layer, NormalizedPoint, Point, jet_blocks, STEP, M, N
from patch import expand, fields, old
from trace_rank import flatten, direct_delta
from tensor_action import geometry as geom, covariant_second, coordinate_metric

INNER=cap.INNER
W=cap.W
AZ=2
DEPTH=.18
PAIR=cap.PAIR

def norm(x): return float(np.linalg.norm(x))
def encode(a):return dict(real=a.real.tolist(),imag=a.imag.tolist(),shape=list(a.shape))
def decode(o):return np.array(o["real"])+1j*np.array(o["imag"])
def pack(t):return np.stack([t[...,a,b] for a,b in PAIR],axis=-1)
def unpacks(p):
    a=np.zeros(p.shape[:-1]+(4,4),complex)
    for i,(j,k) in enumerate(PAIR):a[...,j,k]=a[...,k,j]=p[...,i]
    return a

def fluid_angular(m,L,t):
    mu=np.cos(t);s=np.sin(t)
    modes=[(i,l,m-cap.SPIN[i+1]) for i in range(3) for l in range(abs(m-cap.SPIN[i+1]),L+1)]
    p=np.zeros((len(t),3,len(modes)));pt=p.copy();ptt=p.copy()
    for j,(i,l,k) in enumerate(modes):
        a=abs(k);sc=np.exp(.5*(np.log((2*l+1)/2)+gammaln(l-a+1)-gammaln(l+a+1)))
        v=sc*lpmv(a,l,mu);lo=sc*lpmv(a,l-1,mu) if l>a else np.zeros_like(mu)
        d=-(l*mu*v-(l+a)*lo)/(mu*mu-1)*s
        p[:,i,j]=v;pt[:,i,j]=d;ptt[:,i,j]=-mu/s*d-(l*(l+1)-k*k/s**2)*v
    return modes,p,pt,ptt

def fluid_frames(r,t):
    s,c=np.sin(t),np.cos(t)
    V=np.array([[s,s,np.sqrt(2)*c],[c/r,c/r,-np.sqrt(2)*s/r],[1j/(r*s),-1j/(r*s),0]],complex)/np.sqrt(2)
    Vt=np.array([[c,c,-np.sqrt(2)*s],[-s/r,-s/r,-np.sqrt(2)*c/r],[-1j*c/(r*s*s),1j*c/(r*s*s),0]],complex)/np.sqrt(2)
    Vtt=-V.copy();Vtt[2]=V[2]*(1+2*(c/s)**2)
    Vr=V.copy();Vr[0]=0;Vr[1:]/=-r
    Vrt=Vt.copy();Vrt[0]=0;Vrt[1:]/=-r
    Vrr=Vr.copy();Vrr[1:]*=-2/r
    return V,Vr,Vt,Vrr,Vrt,Vtt

def product(F,p,pt,ptt):
    a,b,c,d,e,f=F
    return np.array([a@p,b@p,c@p+a@pt,d@p,e@p+b@pt,f@p+2*c@pt+a@ptt])

def trace_reverse_jets(pt,psi):
    """h=psi-g tr_g psi/2, with all 6 physical spatial product jets."""
    g,dg,ddg=pt.g,pt.dg,pt.ddg
    inv,dinv=pt.inv,pt.dinv
    inds=((0,0),(1,0),(0,1),(2,0),(1,1),(0,2))
    gs=(g,dg[1],dg[2],ddg[1,1],ddg[1,2],ddg[2,2])
    def ddI(a,b):return inv@dg[a]@inv@dg[b]@inv+inv@dg[b]@inv@dg[a]@inv-inv@ddg[a,b]@inv
    Is=(inv,dinv[1],dinv[2],ddI(1,1),ddI(1,2),ddI(2,2))
    J=unpacks(np.swapaxes(psi,1,2)) # (6,columns,4,4)
    mul=lambda a,b:np.einsum("ij,nij->n",a,b)
    tr=[mul(Is[0],J[0]),
        mul(Is[1],J[0])+mul(Is[0],J[1]),
        mul(Is[2],J[0])+mul(Is[0],J[2]),
        mul(Is[3],J[0])+2*mul(Is[1],J[1])+mul(Is[0],J[3]),
        mul(Is[4],J[0])+mul(Is[1],J[2])+mul(Is[2],J[1])+mul(Is[0],J[4]),
        mul(Is[5],J[0])+2*mul(Is[2],J[2])+mul(Is[0],J[5])]
    outer=lambda a,b:np.einsum("ij,n->nij",a,b)
    ht=[outer(gs[0],tr[0]),outer(gs[1],tr[0])+outer(gs[0],tr[1]),outer(gs[2],tr[0])+outer(gs[0],tr[2]),
        outer(gs[3],tr[0])+2*outer(gs[1],tr[1])+outer(gs[0],tr[3]),
        outer(gs[4],tr[0])+outer(gs[1],tr[2])+outer(gs[2],tr[1])+outer(gs[0],tr[4]),
        outer(gs[5],tr[0])+2*outer(gs[2],tr[2])+outer(gs[0],tr[5])]
    return np.swapaxes(pack(J-.5*np.asarray(ht)),1,2)

def mapped_jets(B,b,bt,bs,x_t,x_tt):
    q=-x_t/b
    qs=-bt/b+x_t*bs/b**2
    qt=-x_tt/b+x_t*bt/b**2
    f,fx,ft,fxx,fxt,ftt=B;z=np.zeros_like(f)
    return np.array([B,
        [z,f/b,q*f,2*fx/b-bs*f/b**3,ft/b+q*fx+qs*f/b,2*q*ft+(qt+q*qs)*f],
        [z,z,z,f/b**2,q*f/b,q*q*f]])

def physical_basis(pt,r,t,p,ptt,p2,v,vt,vtt,chart):
    E,T,Tr,Tt,Trr,Trt,Ttt=cap.frame_jets(r,t)
    psi=product((T,Tr,Tt,Trr,Trt,Ttt),p,ptt,p2)
    h=trace_reverse_jets(pt,psi)
    if v is not None:
        xi=product(fluid_frames(r,t),v,vt,vtt)
        B=np.array([block_diag(a,b) for a,b in zip(h,xi)])
    else:
        B=h
    return mapped_jets(B,*chart),mapped_jets(psi,*chart)

def full_surface(bg,t):
    # G22 stores an equatorially symmetric half-grid; reflect the scalar
    # surface, not the tensor or vector amplitudes.
    step=.002
    vals=np.array([bg.surface_root(abs(np.cos(t+i*step)))/bg.re for i in (-2,-1,0,1,2)])
    return vals[2],old.D1@vals/step,old.D2@vals/step**2

def chart_at(shape,side,s,chart_kind="smooth"):
    X,Xt,Xtt=shape
    if side==0:
        return X+DEPTH*s,(DEPTH,0.,0.,Xt,Xtt)
    if chart_kind=="linear":
        b=INNER-X
        return X+b*s,(b,-Xt,0.,Xt*(1-s),Xtt*(1-s))
    # Monotone cubic with identical constant radial slope at both ends.
    A=INNER-X-DEPTH
    f=s*s*(3-2*s);fp=6*s*(1-s);fpp=6-12*s
    b=DEPTH+A*fp
    assert b>0
    return X+DEPTH*s+A*f,(b,-Xt*fp,A*fpp,Xt*(1-f),Xtt*(1-f))


def source_map(bg,name,L,operator_path):
    if name=="id_BU8_401" and L==8:
        row=json.loads(operator_path.read_text())["rows"][0]
        source="locked previous BU8_L8 operator"
    else:
        row=cap.shell(bg,"star",AZ,L,21,3.5,W,save_operators=True)
        path=operator_path.parent/("BU0.json" if name=="id_BU0_401" else "BU8.json")
        oldrow=next(r for r in json.loads(path.read_text())["rows"] if r["L"]==L and r["nr"]==21 and r["outer"]==3.5)
        assert {k:v for k,v in row.items() if k!="operators"}==oldrow
        source="fresh predecessor replay exact row match"
    op=row["operators"]
    return dict(T=decode(op["corrected_inner_DtN"]),H=decode(op["inner_constraint_basis"]),
        TH=decode(op["restricted_inner_DtN"]),C=decode(op["projected_inner_gauge_map"]),
        modes=row["modes_order"],source=source)

def system(bg,L,n,ext,nq,chart_kind="smooth"):
    ang=cap.angular(AZ,L,nq);th,wg,mo,P,Pt,Ptt=ang
    vm,V,Vt,Vtt=fluid_angular(AZ,L,th)
    assert [list(x) for x in mo]==ext["modes"]
    K=len(mo);F=len(vm);Q=K+F
    assert norm(np.einsum("qik,q,qij->kj",V,wg,V)-np.eye(F))<1e-10
    nodes=[];Ds=[];D2s=[]
    for bounds in ((-1.,0.),(0.,1.)):
        x,d,dd=cap.cheb(n,*bounds);nodes.append(x);Ds.append(d);D2s.append(dd)
    ys=(np.arange(n*Q).reshape(n,Q),n*Q+np.arange(n*K).reshape(n,K))
    sz=n*(Q+K);A=np.zeros((sz,sz),complex)
    maps=(Layer(bg),Layer(bg,vacuum=True))
    shapes=[full_surface(bg,t) for t in th]
    S=np.eye(K)/DEPTH if chart_kind=="smooth" else np.einsum("qik,q,qij->kj",P,wg/np.array([INNER-x[0] for x in shapes]),P)
    gdiff=[]
    for j,t in enumerate(th):
        gm=maps[1].fields((INNER,t))[0]
        ref=coordinate_metric(bg,INNER,t,"star")
        gdiff.append(norm(gm-ref)/norm(ref))
    for side in (0,1):
        for i,s in enumerate(nodes[side]):
            if side==0 and i==0:
                A[np.ix_(ys[0][0],ys[0][0])]=np.eye(Q);continue
            if side==0 and i==n-1:kind="surface";rows=ys[0][-1,K:];R=F
            elif side==1 and i in (0,n-1):continue
            elif side==0:kind="fluid";rows=ys[0][i];R=Q
            else:kind="vacuum";rows=ys[1][i];R=K
            blocks=np.zeros((3,R,Q if side==0 else K),complex)
            for j,t in enumerate(th):
                r,chart=chart_at(shapes[j],side,s,chart_kind)
                pt=(NormalizedPoint if side==0 else Point)(maps[side],np.array([r,t]),STEP)
                B,_=physical_basis(pt,r,t,P[j],Pt[j],Ptt[j],
                     V[j] if side==0 else None,Vt[j] if side==0 else None,Vtt[j] if side==0 else None,chart)
                coeff=jet_blocks(pt,0.,0.,W,AZ,kind)
                E,T,*_=cap.frame_jets(r,t)
                prh=P[j].T@np.linalg.inv(T)
                prv=V[j].T@np.linalg.inv(E.T)[1:,1:]
                pr=prv if kind=="surface" else prh if kind=="vacuum" else block_diag(prh,prv)
                blocks+=wg[j]*np.einsum("pr,krv,dkvj->dpj",pr,coeff,B,optimize=True)
            for j in range(n):
                A[np.ix_(rows,ys[side][j])]+=Ds[side][i,j]*blocks[1]+D2s[side][i,j]*blocks[2]
                if j==i:A[np.ix_(rows,ys[side][j])]+=blocks[0]
    ri=ys[0][-1,:K];ro=ys[1][0];out=ys[1][-1]
    A[np.ix_(ri,ri)]=np.eye(K);A[np.ix_(ri,ro)]=-np.eye(K)
    for j in range(n):
        A[np.ix_(ro,ys[0][j,:K])]=Ds[0][-1,j]/DEPTH*np.eye(K)
        A[np.ix_(ro,ys[1][j])]=-Ds[1][0,j]*S
        A[np.ix_(out,ys[1][j])]=Ds[1][-1,j]*S
    A[np.ix_(out,out)]-=ext["T"]
    return dict(A=A,ids=ys,nodes=nodes,D=Ds,D2=D2s,ang=ang,vm=vm,fluid=(V,Vt,Vtt),
                maps=maps,shapes=shapes,S=S,metric_match=max(gdiff),K=K,F=F,chart_kind=chart_kind)

def row_solve(A,b):
    scale=np.max(abs(A),axis=1)
    assert np.min(scale)>0
    return solve(A/scale[:,None],b/scale[:,None] if b.ndim==2 else b/scale),scale

def solve_coupled(st,ext,drive="fluid",extra=False):
    A=st["A"];ids=st["ids"];K,F=st["K"],st["F"];H,T,TH,C=(ext[k] for k in ("H","T","TH","C"))
    J=ids[1][-1];nr=A.shape[0];q=C.shape[0]
    B=np.zeros((nr,K),complex);B[ids[0][0,:K]]=np.eye(K)
    f=np.zeros(nr,complex)
    # Fixed artificial inner displacement: one smooth helicity harmonic, normalized.
    idx=next(i for i,(v,l,k) in enumerate(st["vm"]) if v==2 and l==2)
    if drive=="fluid":f[ids[0][0,K+idx]]=1.
    b0=np.zeros(K,complex)
    if drive=="metric":
        idx=next(i for i,(j,l,k) in enumerate(st["ang"][2]) if PAIR[j]==(1,1) and l==0)
        b0[idx]=1.
    R,scale=row_solve(A,np.column_stack((B,f)))
    U,u0=R[:,:K],R[:,-1]
    Cmap=C@U[J]
    u,s,vh=svd(Cmap,full_matrices=True)
    rank=int(np.count_nonzero(s>1e-10*s[0]))
    if rank!=q:raise ValueError(("interface rank",rank,q,s))
    Knull=vh[q:].conj().T
    delta=-vh[:q].conj().T@((u.conj().T@(C@(U[J]@b0+u0[J])))/s)
    b=b0+delta
    x=u0+U@b
    base=u0+U@b0
    # Independent monolithic system consumes the rectangular restricted map directly.
    # Unknowns x, exterior amplitudes a, inner-cut metric controls b.
    p=H.shape[1];NN=nr+p+K
    G=np.zeros((NN,NN),complex);rhs=np.zeros(NN,complex)
    G[:nr,:nr]=A;G[:nr,nr+p:]=-B;rhs[:nr]=f
    # Replace original unrestricted outer derivative rows with rectangular DtN.
    G[np.ix_(J,J)]+=T
    G[np.ix_(J,np.arange(nr,nr+p))]=-TH
    G[nr:nr+K,J]=np.eye(K);G[nr:nr+K,nr:nr+p]=-H
    G[nr+K:,nr+p:]=Knull.conj().T
    rhs[nr+K:]=Knull.conj().T@b0
    v,gs=row_solve(G,rhs)
    xx=v[:nr];aa=v[nr:nr+p];bb=v[nr+p:]
    Jd=sum(c*x[ids[1][i]] for i,c in enumerate(st["D"][1][-1]));Jd=st["S"]@Jd
    def rnorm(y,z):return norm(y)/max(norm(z),1e-30)
    bad=x.copy();bad[J]=H@(H.conj().T@base[J]) # negative control: only the boundary trace is changed
    # The historical negative control replaces the corrected solution's
    # outer trace with the projection of the *unrestricted* trace.
    # For a strict baseline-only projection, retain all other baseline data.
    baseline_projected=base.copy()
    baseline_projected[J]=H@(H.conj().T@base[J])
    additional={}
    if extra:
        additional["baseline_only_projection_scaled_residual"]=rnorm(
            (A@baseline_projected-B@b0-f)/scale,(B@b0+f)/scale)
    return dict(x=x,base=base,b=b,a=aa,stats=dict(drive=drive,unknowns=nr,
        monolithic_unknowns=NN,tensor_dofs=K,fluid_dofs=F,exterior_dofs=p,constraint_rank=rank,
        control_condition=float(s[0]/s[-1]),control_min_sv=float(s[-1]),control_norm=norm(delta),
        inner_metric_norm=norm(b),free_inner_data_defect=norm(Knull.conj().T@(b-b0)),
        schur_scaled_residual=rnorm((A@x-B@b-f)/scale,(B@b+f)/scale),
        base_constraint_relative=rnorm(C@base[J],base[J]),coupled_constraint_relative=rnorm(C@x[J],x[J]),
        restricted_trace_relative=rnorm(x[J]-H@aa,x[J]),
        restricted_derivative_relative=rnorm(Jd-TH@aa,Jd),
        monolithic_solution_relative=rnorm(xx-x,x),monolithic_control_relative=rnorm(bb-b,b),
        monolithic_scaled_residual=rnorm((G@v-rhs)/gs,rhs/gs),
        naive_postprojection_scaled_residual=rnorm((A@bad-B@b-f)/scale,(B@b+f)/scale),
        outer_trace_norm=norm(x[J]),base_outer_trace_norm=norm(base[J]),
        inner_field_norm=norm(x[ids[0]]),outer_field_norm=norm(x[ids[1]]),**additional))

def eval_jets(st,x,side,i,j):
    th,wg,mo,P,Pt,Ptt=st["ang"];V,Vt,Vtt=st["fluid"]
    t=th[j];s=st["nodes"][side][i]
    r,chart=chart_at(st["shapes"][j],side,s,st["chart_kind"])
    pt=(NormalizedPoint if side==0 else Point)(st["maps"][side],np.array([r,t]),STEP)
    B,psi=physical_basis(pt,r,t,P[j],Pt[j],Ptt[j],
          V[j] if side==0 else None,Vt[j] if side==0 else None,Vtt[j] if side==0 else None,chart)
    u=x[st["ids"][side]]
    vec=np.array([u[i],st["D"][side][i]@u,st["D2"][side][i]@u])
    h=np.einsum("dkij,dj->ki",B,vec)
    pp=np.einsum("dkij,dj->ki",psi,vec[:,:st["K"]])
    data=np.zeros((6,N),complex);data[:,:h.shape[1]]=h
    return pt,data,pp,vec

def diagnose(st,sol,ext):
    x=sol["x"];base=sol["base"];n=len(st["nodes"][0]);K=st["K"];F=st["F"]
    th,wg,*_=st["ang"]
    # Physical trace and junction readback from actual two-sided solved jets.
    dQ=[];dK=[];dZ=[];dJ=[];hjump=[];xjump=[];scale=[];surf_e=[]
    bulk={side:[] for side in (0,1)}
    for j,t in enumerate(th):
        shape=st["shapes"][j];X,Xt,Xtt=shape
        vals=[]
        for side,i in ((0,n-1),(1,0)):
            pt,data,pp,_=eval_jets(st,x,side,i,j)
            h,dh,_=expand(fields(data)[0],W,AZ)
            pjet=cap.spatial_jet(unpacks(pp),W,AZ)
            geo=geom((pt.g,pt.dg,pt.ddg))
            c1,c2=covariant_second(pjet,geo[1],geo[2])
            z=np.einsum("pa,pab->b",pt.inv,c1)
            cz=np.einsum("pa,qpab->qb",pt.inv,c2)
            k=np.array([0.,1.,-Xt,0.]);nu=pt.inv@k/np.sqrt((k@pt.inv@k).real)
            hf,dhf=flatten(h,dh,shape);gf,dgf=flatten(pt.g,pt.dg,shape)
            geomtrace=direct_delta(gf,dgf,hf,dhf)
            vals.append((h,dh,z,nu@cz,geomtrace))
            if side==0:surf_e.append(pt.regular_euler(data,W,AZ)[0])
        a,b=vals
        hjump.append(b[0]-a[0]);xjump.append(b[1][1]-a[1][1])
        dZ.append(b[2]-a[2]);dJ.append(b[3]-a[3])
        dQ.append(b[4][:6]-a[4][:6]);dK.append(b[4][6:]-a[4][6:])
        scale.append(a[0])
    # Strong sampled residuals in each open patch, including angular leakage.
    for side in (0,1):
        for i in (max(1,n//3),min(n-2,2*n//3)):
            for j,t in enumerate(th):
                pt,data,pp,_=eval_jets(st,x,side,i,j)
                raw,red,z=pt.apply(data,W,AZ)
                e=pt.regular_euler(data,W,AZ)[0] if side==0 else np.zeros(0)
                bulk[side].append((raw[:M],red[:M],z,e,data[0,:M]))
    sc=max(norm(scale),1e-30)
    def bn(s):
        a=bulk[s];v=max(norm([r[4] for r in a]),1e-30)
        return dict(original_Einstein=norm([r[0] for r in a])/v,reduced_Einstein=norm([r[1] for r in a])/v,
                   gauge=norm([r[2] for r in a])/v,regular_Euler=norm([r[3] for r in a])/v)
    # fluid -> exterior nonzero and metric -> fluid responses, at matching sphere.
    sol["stats"].update(metric_background_chart_relative=st["metric_match"],
        surface_metric_jump=norm(hjump)/sc,surface_radial_derivative_jump=norm(xjump)/sc,
        surface_Darmois_q_jump=norm(dQ)/sc,surface_Darmois_K_jump=norm(dK)/sc,
        surface_lorenz_jump=norm(dZ)/sc,surface_lorenz_flux_jump=norm(dJ)/sc,
        surface_regular_Euler=norm(surf_e)/sc,
        fluid_displacement_norm=norm(x[st["ids"][0][:,K:]]),
        interior_strong=bn(0),gap_strong=bn(1))
    return sol["stats"]

def main(packets,out,name,levels,chart_kind="smooth",nq_override=None,fields_path=None):
    bg=cap.load_packet(packets,name);rows=[]
    opfile=HERE.parent/"G23_tensor_cap/BU8_L8.json"
    saved={}
    for L,n in levels:
        ext=source_map(bg,name,L,opfile)
        st=system(bg,L,n,ext,nq_override or max(20,2*L+8),chart_kind)
        for drive in ("fluid","metric"):
            sol=solve_coupled(st,ext,drive,extra=fields_path is not None)
            r=diagnose(st,sol,ext);r.update(L=L,n=n,nq=len(st["ang"][0]),chart=chart_kind,source=ext["source"])
            rows.append(r);print(name,L,n,drive,r,flush=True)
            if fields_path is not None:
                prefix=f"L{L}_n{n}_{drive}_"
                for key in ("x","base","a","b"):
                    saved[prefix+key]=sol[key]
                saved[prefix+"inner_coefficients"]=sol["x"][st["ids"][0]]
                saved[prefix+"gap_coefficients"]=sol["x"][st["ids"][1]]
                saved[prefix+"outer_trace"]=sol["x"][st["ids"][1][-1]]
                saved[prefix+"outer_derivative"]=st["S"]@(st["D"][1][-1]@sol["x"][st["ids"][1]])
                saved[prefix+"tensor_modes"]=np.asarray(st["ang"][2])
                saved[prefix+"fluid_modes"]=np.asarray(st["vm"])
                saved[prefix+"radial_nodes"]=np.asarray(st["nodes"])
                saved[prefix+"theta"]=st["ang"][0]
                saved[prefix+"surface_shapes"]=np.asarray(st["shapes"])
        out.write_text(json.dumps(dict(packet=name,packet_sha256=bg.manifest["packet_sha256"],
           W=[W.real,W.imag],m=AZ,scope="Finite full-meridian fluid collar and vacuum gap, restricted approximate exterior DtN, artificial inner data",
           rows=rows),indent=2,allow_nan=False)+"\n")

    if fields_path is not None:np.savez_compressed(fields_path,**saved)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("output",type=Path)
    p.add_argument("packet",choices=("id_BU0_401","id_BU8_401"))
    p.add_argument("--levels",default="4:7,4:11,6:11,8:11")
    p.add_argument("--chart",choices=("linear","smooth"),default="smooth")
    p.add_argument("--nq",type=int)
    p.add_argument("--save-fields",type=Path)
    a=p.parse_args();main(a.packets,a.output,a.packet,[tuple(map(int,x.split(":"))) for x in a.levels.split(",")],a.chart,a.nq,a.save_fields)
