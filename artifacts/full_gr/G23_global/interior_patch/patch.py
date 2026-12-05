"""Six spatial-jet Einstein-fluid assembly and forced finite interior patch."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.linalg import eig
from scipy.optimize import linear_sum_assignment

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"G23_next/interior"))
import linearized as old

PAIR=np.triu_indices(4)
DERIV=((0,0),(1,0),(0,1),(2,0),(1,1),(0,2))
N=13


def outer(a,b):
    return np.outer(a,b)


def fields(y):
    h=np.zeros((6,4,4),complex)
    h[:,PAIR[0],PAIR[1]]=y[:,:10]
    h[:,PAIR[1],PAIR[0]]=y[:,:10]
    xi=np.zeros((6,4),complex)
    xi[:,1:]=y[:,10:]
    return h,xi


def expand(a,W,m):
    d=np.zeros((4,*a.shape[1:]),complex)
    dd=np.zeros((4,4,*a.shape[1:]),complex)
    d[1:3]=a[1:3]
    dd[1,1],dd[1,2],dd[2,2]=a[3:]
    dd[2,1]=dd[1,2]
    for k,p in ((0,-1j*W),(3,1j*m)):
        d[k]=p*a[0]
    for k,p in ((0,-1j*W),(3,1j*m)):
        dd[k]=dd[:,k]=p*d
    return a[0],d,dd


class Point:
    def __init__(self,bg,x,step):
        self.bg=bg
        self.x=x
        self.step=step
        zero=np.zeros(4)
        self.g,self.dg,self.ddg=old.jets(lambda X:bg.fields(X)[0],x,step,zero)
        self.n,self.dn,self.ddn=old.jets(lambda X:np.array(bg.fields(X)[1]),x,step,zero)
        self.p,self.dp,self.ddp=old.jets(lambda X:np.array(bg.fields(X)[2]),x,step,zero)
        self.u,self.du,self.ddu=old.jets(lambda X:bg.fields(X)[3],x,step,zero)
        self.inv,self.dinv,self.G,self.dG=old.connection(self.g,self.dg,self.ddg)
        self.Tm=self.inv@bg.stress(x)

    def apply(self,data,W,m):
        g,dg,ddg=self.g,self.dg,self.ddg
        u,du,ddu=self.u,self.du,self.ddu
        n,dn,ddn=self.n,self.dn,self.ddn
        p,dp,ddp=self.p,self.dp,self.ddp
        inv,dinv,G,dG=self.inv,self.dinv,self.G,self.dG
        Hjets,Xjets=fields(data)
        h,dh,ddh=expand(Hjets,W,m)
        xi,dxi,ddxi=expand(Xjets,W,m)
        H=h+np.einsum("a,aij->ij",xi,dg)+dxi@g+g@dxi.T
        P=inv+outer(u,u)
        U=u@H@u
        D=-np.sum(P*H)/2
        w=n+2*p
        dw=dn+2*dp
        DE=w*D-xi@(dn+dp)
        DP=2*p*D-xi@dp
        DU=u*U/2-xi@du+u@dxi
        uc=g@u
        DUC=h@u+g@DU
        dT=(DE+DP)*outer(uc,uc)+w*(outer(DUC,uc)+outer(uc,DUC))+DP*g+p*h
        mix=(DE+DP)*outer(u,uc)+w*(outer(DU,uc)+outer(u,DUC))+DP*np.eye(4)
        dmix=np.zeros((4,4,4),complex)
        for k in range(4):
            Hk=(dh[k]+np.einsum("a,aij->ij",dxi[k],dg)+np.einsum("a,aij->ij",xi,ddg[k])
                +ddxi[k]@g+dxi@dg[k]+dg[k]@dxi.T+g@ddxi[k].T)
            Pk=dinv[k]+outer(du[k],u)+outer(u,du[k])
            Uk=2*du[k]@H@u+u@Hk@u
            Dk=-np.sum(Pk*H+P*Hk)/2
            DEk=dw[k]*D+w*Dk-dxi[k]@(dn+dp)-xi@(ddn[k]+ddp[k])
            DPk=2*dp[k]*D+2*p*Dk-dxi[k]@dp-xi@ddp[k]
            DUk=du[k]*U/2+u*Uk/2-dxi[k]@du-xi@ddu[k]+du[k]@dxi+u@ddxi[k]
            uck=dg[k]@u+g@du[k]
            DUCk=dh[k]@u+h@du[k]+dg[k]@DU+g@DUk
            dmix[k]=((DEk+DPk)*outer(u,uc)+(DE+DP)*(outer(du[k],uc)+outer(u,uck))
                     +dw[k]*(outer(DU,uc)+outer(u,DUC))
                     +w*(outer(DUk,uc)+outer(DU,uck)+outer(du[k],DUC)+outer(u,DUCk))
                     +DPk*np.eye(4))
        dEin,C=old.linear_gravity(g,dg,ddg,h,dh,ddh)
        E=dEin-8*np.pi*dT
        F=(np.einsum("aab->b",dmix)+np.einsum("aad,db->b",G,mix)-np.einsum("dab,ad->b",G,mix)
            +np.einsum("aad,db->b",C,self.Tm)-np.einsum("dab,ad->b",C,self.Tm))
        cov=dh-np.einsum("dak,db->akb",G,h)-np.einsum("dab,kd->akb",G,h)
        Z=np.einsum("ak,akb->b",inv,cov)-.5*np.einsum("ak,bak->b",inv,cov)
        Dz=np.zeros((4,4),complex)
        for k in range(4):
            dcov=(ddh[k]-np.einsum("dak,db->akb",dG[k],h)-np.einsum("dab,kd->akb",dG[k],h)
                -np.einsum("dak,db->akb",G,dh[k])-np.einsum("dab,kd->akb",G,dh[k]))
            Dz[k]=(np.einsum("ak,akb->b",dinv[k],cov)+np.einsum("ak,akb->b",inv,dcov)
                   -.5*np.einsum("ak,bak->b",dinv[k],cov)-.5*np.einsum("ak,bak->b",inv,dcov))
        covZ=Dz-np.einsum("dab,d->ab",G,Z)
        correction=-(covZ+covZ.T)/2+g*np.einsum("ab,ab->",inv,covZ)/2
        return np.r_[E[PAIR],F[1:]],np.r_[(E+correction)[PAIR],F[1:]],Z

    def blocks(self,W,m):
        raw=np.empty((N,6,N),complex)
        red=raw.copy()
        gauge=np.empty((4,6,N),complex)
        for i in range(6):
            for j in range(N):
                data=np.zeros((6,N))
                data[i,j]=1
                raw[:,i,j],red[:,i,j],gauge[:,i,j]=self.apply(data,W,m)
        return raw,red,gauge


def manufactured(x):
    # All 13 components excited independently with nonpolynomial spatial shape.
    j=np.arange(1,N+1)
    a=1+.11*j
    b=.8+.06*j
    c=np.exp(.13j*j)/(1+.1*j)
    r,t=x
    R=np.sin(a*r)
    T=np.cos(b*t)
    Rp=a*np.cos(a*r)
    Tp=-b*np.sin(b*t)
    v=c*R*T
    return np.array([v,c*Rp*T,c*R*Tp,-a*a*v,c*Rp*Tp,-b*b*v])


def independent(point,W,m):
    bg,x,h=point.bg,point.x,point.step
    phase=np.array([-1j*W,0,0,1j*m])
    def hf(X):
        return fields(manufactured(X))[0][0]
    def xf(X):
        return fields(manufactured(X))[1][0]
    g,dg,ddg=point.g,point.dg,point.ddg
    v,dv,ddv=old.jets(hf,x,h,phase)
    dEin,C=old.linear_gravity(g,dg,ddg,v,dv,ddv)
    dT,_,_=old.variation(bg,x,h,phase,hf,xf)
    E=dEin-8*np.pi*dT
    F=old.conservation(bg,x,h,phase,hf,xf,C)
    Z,correction=old.gauge_row(bg,x,h,phase,hf)
    pred=point.apply(manufactured(x),W,m)
    ref=(np.r_[E[PAIR],F[1:]],np.r_[(E+correction)[PAIR],F[1:]],Z)
    return [float(np.linalg.norm(p-r)/max(1.,np.linalg.norm(r))) for p,r in zip(pred,ref)]


def stencil(dx,dt):
    def items(axis,h):
        a=np.eye(2,dtype=int)[axis]
        return [(tuple(-a),-1/(2*h)),(tuple(a),1/(2*h))]
    d1,d2=items(0,dx),items(1,dt)
    return [[((0,0),1.)],d1,d2,
        [((-1,0),1/dx**2),((0,0),-2/dx**2),((1,0),1/dx**2)],
        [(tuple(np.array(x)+np.array(y)),a*b) for x,a in d1 for y,b in d2],
        [((0,-1),1/dt**2),((0,0),-2/dt**2),((0,1),1/dt**2)]]


def assemble(bg,n,m,W,step,diagnostic=False):
    # A finite interior rectangle excludes center, rotation axis and surface.
    xs=np.linspace(.28,.49,n)
    ts=np.linspace(.65,1.05,n)
    rule=stencil(xs[1]-xs[0],ts[1]-ts[0])
    size=n*n*N
    ids=np.arange(size).reshape(n,n,N)
    rows=[]; cols=[]; values=[[],[],[]]
    rhs=np.zeros(size,complex)
    W2=.73+.5j
    rhs2=np.zeros(size,complex)
    truth=np.zeros(size,complex)
    for i,r in enumerate(xs):
        for j,t in enumerate(ts):
            X=np.array([r,t])
            ix=ids[i,j]
            exact=manufactured(X)
            truth[ix]=exact[0]
            if i in (0,n-1) or j in (0,n-1):
                rows.extend(ix);cols.extend(ix)
                values[0].extend(np.ones(N))
                values[1].extend(np.zeros(N));values[2].extend(np.zeros(N))
                rhs[ix]=truth[ix]
                rhs2[ix]=truth[ix]
                continue
            p=Point(bg,X,step)
            _,a,_=p.blocks(0,m)
            _,b,_=p.blocks(1,m)
            _,c,_=p.blocks(-1,m)
            poly=[a,(b-c)/2,(b+c)/2-a]
            target=p.apply(exact,W,m)
            rhs[ix]=target[1]
            rhs2[ix]=p.apply(exact,W2,m)[1]
            for k in range(6):
                for (di,dj),factor in rule[k]:
                    rows.extend(np.repeat(ix,N));cols.extend(np.tile(ids[i+di,j+dj],N))
                    for q,block in zip(values,poly):
                        q.extend((block[:,k]*factor).ravel())
    mats=[coo_matrix((v,(rows,cols)),shape=(size,size)).tocsc() for v in values]
    for matrix in mats:
        matrix.eliminate_zeros()
    combined=mats[0]+W*mats[1]+W*W*mats[2]
    lu=splu(combined)
    found=lu.solve(rhs)
    norm=lambda x:float(np.linalg.norm(x))
    # Per-field errors use fixed coordinate scaling. Gauge difference measured
    # from recovered values using the same second-order spatial stencil.
    U=found.reshape(n,n,N)
    gauge_errors=[];gauge_exact=[]
    for i in range(1,n-1):
        for j in range(1,n-1):
            J=np.array([sum(f*U[i+di,j+dj] for (di,dj),f in terms) for terms in rule])
            p=Point(bg,np.array([xs[i],ts[j]]),step)
            gauge_errors.append(p.apply(J,W,m)[2]-p.apply(manufactured(p.x),W,m)[2])
            gauge_exact.append(p.apply(manufactured(p.x),W,m)[2])
    result=dict(n=n,unknowns=size,nnz=combined.nnz,
        solution_rel=norm(found-truth)/norm(truth),
        metric_rel=norm((found-truth).reshape(-1,N)[:,:10])/norm(truth.reshape(-1,N)[:,:10]),
        displacement_rel=norm((found-truth).reshape(-1,N)[:,10:])/norm(truth.reshape(-1,N)[:,10:]),
        residual_rel=norm(combined@found-rhs)/norm(rhs),
        exact_sample_defect_rel=norm(combined@truth-rhs)/norm(rhs),
        gauge_recovery_rel=norm(gauge_errors)/norm(gauge_exact),
        qep_nonzeros=[v.nnz for v in mats])
    alternate=mats[0]+W2*mats[1]+W2*W2*mats[2]
    control=splu(alternate).solve(rhs2)
    result["frequency_shift_control"]=dict(W=[W2.real,W2.imag],
        solution_rel=norm(control-truth)/norm(truth),
        displacement_rel=norm((control-truth).reshape(-1,N)[:,10:])/norm(truth.reshape(-1,N)[:,10:]),
        exact_sample_defect_rel=norm(alternate@truth-rhs2)/norm(rhs2),
        residual_rel=norm(alternate@control-rhs2)/norm(rhs2))
    if diagnostic:
        internal=ids[1:-1,1:-1].ravel()
        result["descriptor"]=descriptor(bg,xs,ts,step,m,mats,internal,rule,ids)
    return result


def descriptor(bg,xs,ts,step,m,mats,internal,rule,ids):
    # Compare generalized homogeneous eigenvalues before/after eliminating
    # constant boundary rows. Those rows have two algebraic infinities each.
    def spectrum(A, vectors):
        a,b,c=A
        I=np.eye(len(a));O=np.zeros_like(I)
        L=np.block([[O,I],[-a,-b]])
        R=np.block([[I,O],[O,c]])
        if vectors:
            ab,V=eig(L,R,right=True,homogeneous_eigvals=True)
        else:
            ab=eig(L,R,right=False,homogeneous_eigvals=True)
            V=None
        alpha,beta=ab
        mask=np.abs(beta)>1e-11*(np.abs(alpha)+np.abs(beta))
        vals=alpha[mask]/beta[mask]
        return vals,len(alpha)-len(vals),V[:,mask] if V is not None else None

    A=[v.toarray() for v in mats]
    full,ninf,_=spectrum(A,False)
    B=[v[np.ix_(internal,internal)] for v in A]
    finite,ninf_reduced,vectors=spectrum(B,True)
    if len(full)!=len(finite):
        raise ValueError(("finite count mismatch",len(full),len(finite)))
    costs=np.abs(full[:,None]-finite[None,:])/(1+np.abs(finite[None,:]))
    ri,ci=linear_sum_assignment(costs)
    near=[]
    n=len(xs)
    for i in np.argsort(np.abs(finite))[:12]:
        W=finite[i]
        v=vectors[:len(internal),i]
        scale=np.linalg.norm(v)
        v=v/scale
        u=np.zeros(n*n*N,complex);u[internal]=v
        u=u.reshape(n,n,N)
        er=[];rr=[];zz=[]
        for j in range(1,n-1):
            for k in range(1,n-1):
                J=np.array([sum(f*u[j+di,k+dj] for (di,dj),f in terms) for terms in rule])
                p=Point(bg,np.array([xs[j],ts[k]]),step)
                raw,red,z=p.apply(J,W,m)
                rr.append(red);er.append(raw);zz.append(z)
        near.append(dict(W=[float(W.real),float(W.imag)],raw_residual=float(np.linalg.norm(er)),
                         reduced_residual=float(np.linalg.norm(rr)),lorenz_norm=float(np.linalg.norm(zz))))
    return dict(full_count=len(full),infinite_count=ninf,eliminated_count=len(finite),
        eliminated_infinite_count=ninf_reduced,max_matched_relative=float(np.max(costs[ri,ci])),
        expected_boundary_infinite_count=2*(len(A[0])-len(internal)),
        smallest_abs_W=near)


def main(packets,out):
    m=2;W=.73+.12j
    checks=[];runs=[]
    for name in ("id_BU0_401","id_BU8_401"):
        bg=old.Background(old.load_packet(packets,name))
        for step in (.025,.0125,.00625):
            p=Point(bg,np.array([.37,.83]),step)
            blocks=p.blocks(W,m)
            data=manufactured(p.x)
            a=p.apply(data,W,m)
            err=[np.linalg.norm(np.einsum("aij,ij->a",v,data)-f)/max(1.,np.linalg.norm(f)) for v,f in zip(blocks,a)]
            checks.append(dict(packet=name,step=step,local_jet_rel=[float(x) for x in err],independent_nested_rel=independent(p,W,m)))
        for n in (5,9,13):
            row=assemble(bg,n,m,W,.0125,diagnostic=n==5)
            row["packet"]=name
            runs.append(row)
            print(row,flush=True)
    out.write_text(json.dumps(dict(scope="Forced Lorenz-reduced interior rectangle; prescribed all-component boundary; manufactured input, no stellar pole",
        units="x=rbar/r_e, W=omega r_e/c, exp(im phi-iWt')",
        m=m,W=[W.real,W.imag],checks=checks,runs=runs),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("packets",type=Path);a.add_argument("output",type=Path)
    args=a.parse_args();main(args.packets,args.output)
