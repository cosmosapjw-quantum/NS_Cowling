"""G23 finite tensor exterior: helicity harmonics, flat outgoing cap, gauge diagnostics."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
from scipy.special import lpmv, gammaln, spherical_jn, spherical_yn
from scipy.linalg import solve, svd
from numpy.polynomial.legendre import leggauss

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"G23_next/tensor"))
from tensor_action import (jets, geometry, coordinate_metric, reduce_einstein,
                           covariant_second, trace_reverse, load_packet)
from frequency_blocks import PAIR, spatial_jet

SPIN=(0,1,-1,0)
INNER=1.25
W=1.15-.08j
M=2
ROOT=HERE.parents[2]

def norm(v): return float(np.linalg.norm(v))

def pack(t): return np.array([t[a,b] for a,b in PAIR])

def unpack(p):
    t=np.zeros((4,4),complex)
    for v,(a,b) in zip(p,PAIR): t[a,b]=t[b,a]=v
    return t

def hankel(l,z):
    return spherical_jn(l,z)+1j*spherical_yn(l,z)

def impedance(l,w,r):
    z=w*r
    h=hankel(l,z)
    hp=spherical_jn(l,z,True)+1j*spherical_yn(l,z,True)
    if np.any(abs(h)<1e-14): raise ValueError("Hankel denominator too small")
    return w*hp/h

def frame_jets(r,t):
    """Constant Cartesian covectors, expressed at phi=0, with spatial jets."""
    s,c=np.sin(t),np.cos(t)
    E=np.array([[1,0,0,0],[0,s,r*c,1j*r*s],[0,s,r*c,-1j*r*s],[0,c,-r*s,0]],complex)
    E[1:3]/=np.sqrt(2)
    Er=np.array([[0,0,0,0],[0,0,c,1j*s],[0,0,c,-1j*s],[0,0,-s,0]],complex)
    Er[1:3]/=np.sqrt(2)
    Et=np.array([[0,0,0,0],[0,c,-r*s,1j*r*c],[0,c,-r*s,-1j*r*c],[0,-s,-r*c,0]],complex)
    Et[1:3]/=np.sqrt(2)
    Ert=np.array([[0,0,0,0],[0,0,-s,1j*c],[0,0,-s,-1j*c],[0,0,-c,0]],complex)
    Ert[1:3]/=np.sqrt(2)
    Ett=-E.copy();Ett[0]=0
    def prod(a,b):
        return np.column_stack([pack(np.outer(a[i],b[j]) if i==j else
                         (np.outer(a[i],b[j])+np.outer(a[j],b[i]))/np.sqrt(2))
                         for i,j in PAIR])
    return (E,prod(E,E),prod(Er,E)+prod(E,Er),
            prod(Et,E)+prod(E,Et),2*prod(Er,Er),
            prod(Ert,E)+prod(Er,Et)+prod(Et,Er)+prod(E,Ert),
            prod(Ett,E)+2*prod(Et,Et)+prod(E,Ett))

def angular(m,L,nq):
    mu,weights=leggauss(nq)
    theta=np.arccos(mu);sin=np.sqrt(1-mu*mu)
    modes=[(i,l,m-SPIN[a]-SPIN[b]) for i,(a,b) in enumerate(PAIR)
           for l in range(abs(m-SPIN[a]-SPIN[b]),L+1)]
    P=np.zeros((nq,10,len(modes)));Pt=P.copy();Ptt=P.copy()
    for j,(i,l,k) in enumerate(modes):
        a=abs(k)
        scale=np.exp(.5*(np.log((2*l+1)/2)+gammaln(l-a+1)-gammaln(l+a+1)))
        p=scale*lpmv(a,l,mu)
        low=scale*lpmv(a,l-1,mu) if l>a else np.zeros_like(mu)
        dp=(l*mu*p-(l+a)*low)/(mu*mu-1)
        pt=-sin*dp
        ptt=-mu/sin*pt-(l*(l+1)-k*k/(sin*sin))*p
        P[:,i,j]=p;Pt[:,i,j]=pt;Ptt[:,i,j]=ptt
    gram=np.einsum("qij,q,qik->jk",P,weights,P)
    assert norm(gram-np.eye(len(modes)))<1e-11
    return theta,weights,modes,P,Pt,Ptt

def flat_metric_jet(r,t):
    s,c=np.sin(t),np.cos(t)
    g=np.diag([-1.,1.,r*r,r*r*s*s])
    d=np.zeros((4,4,4));dd=np.zeros((4,4,4,4))
    d[1]=np.diag([0,0,2*r,2*r*s*s])
    d[2,3,3]=2*r*r*s*c
    dd[1,1]=np.diag([0,0,2,2*s*s])
    dd[1,2,3,3]=dd[2,1,3,3]=4*r*s*c
    dd[2,2,3,3]=2*r*r*(c*c-s*s)
    return g,d,dd

def local_columns(gj,geo,w,m):
    """Include Ricci terms in the exact off-shell linearized reduced Einstein residual."""
    B=np.empty((10,6,10),complex)
    C=np.empty((4,6,10),complex)
    for i in range(6):
        for j,(a,b) in enumerate(PAIR):
            d=np.zeros((6,4,4),complex);d[i,a,b]=d[i,b,a]=1.
            p=reduce_einstein(gj,spatial_jet(d,w,m),geo)
            B[:,i,j]=pack(p["reduced"]+p["nonvacuum"])
            C[:,i,j]=p["Z"]
    return B,C

def transform_columns(r,t,p,pt,ptt):
    E,T,Tr,Tt,Trr,Trt,Ttt=frame_jets(r,t)
    # Spatial derivatives in the order value,r,theta,rr,rtheta,thetatheta.
    A0=np.array([T@p,Tr@p,Tt@p+T@pt,Trr@p,Trt@p+Tr@pt,
                 Ttt@p+2*Tt@pt+T@ptt])
    z=np.zeros_like(A0[0])
    A1=np.array([z,T@p,z,2*Tr@p,Tt@p+T@pt,z])
    A2=np.array([z,z,z,T@p,z,z])
    return E,T,np.array([A0,A1,A2])

def blocks(bg,family,r,ang,w,m,step=.006):
    th,wg,modes,P,Pt,Ptt=ang
    n=len(modes);Bs=np.zeros((3,n,n),complex);Cs=np.zeros((2,len(th)*4,n),complex)
    gdev=0.;ricci=0.
    for j,t in enumerate(th):
        gj=flat_metric_jet(r,t) if family=="flat" else jets(
                 lambda x,a:coordinate_metric(bg,x,a,family),r,t,step)
        geo=geometry(gj)
        B,C=local_columns(gj,geo,w,m)
        E,T,A=transform_columns(r,t,P[j],Pt[j],Ptt[j])
        # Restore constant Cartesian helicity components for angular projection.
        projection=wg[j]*P[j].T@np.linalg.inv(T)
        Bs+=np.einsum("pi,ikj,dkjn->dpn",projection,B,A,optimize=True)
        # Z is measured at all quadrature points, not truncated to the tensor L.
        Cs[:,4*j:4*j+4]=np.einsum("pi,ikj,dkjn->dpn",
                np.sqrt(wg[j])*np.linalg.inv(E.T),C,A[:2],optimize=True)
        # Norm of actual background in Cartesian basis (not physical energy).
        iE=np.linalg.inv(E)
        gdev=max(gdev,norm(iE.T@(gj[0]-flat_metric_jet(r,t)[0])@iE))
        ricci=max(ricci,norm(iE.T@geo[4]@iE))
    return Bs,Cs,gdev,ricci

def flat_blocks(r,ang,w,m):
    return blocks(None,"flat",r,ang,w,m)

def flat_gauge(r,ang,w,m):
    th,wg,modes,P,Pt,Ptt=ang
    C=np.empty((2,len(th)*4,len(modes)),complex)
    for j,t in enumerate(th):
        gj=flat_metric_jet(r,t);inv,G,*_=geometry(gj)
        E,T,A=transform_columns(r,t,P[j],Pt[j],Ptt[j])
        # Analytic divergence on coordinate tensor columns. All terms from first jets.
        for k in range(2):
            psi=np.array([unpack(v) for v in A[k,0].T])
            dr=np.array([unpack(v) for v in A[k,1].T])
            dt=np.array([unpack(v) for v in A[k,2].T])
            d=np.array([-1j*w*psi,dr,dt,1j*m*psi])
            cov=d-np.einsum("cpa,ncb->pnab",G,psi)-np.einsum("cpb,nac->pnab",G,psi)
            z=np.einsum("pa,pnab->bn",inv,cov)
            C[k,4*j:4*j+4]=np.sqrt(wg[j])*np.linalg.solve(E.T,z)
    return C

def vector_projection(ang,m,L):
    th,wg,*_=ang
    mu=np.cos(th);cols=[]
    for k,spin in enumerate(SPIN):
        a=abs(m-spin)
        for l in range(a,L+2):
            v=np.zeros((len(th),4))
            scale=np.exp(.5*(np.log((2*l+1)/2)+gammaln(l-a+1)-gammaln(l+a+1)))
            v[:,k]=np.sqrt(wg)*scale*lpmv(a,l,mu)
            cols.append(v.ravel())
    V=np.column_stack(cols)
    assert norm(V.T@V-np.eye(V.shape[1]))<1e-11
    return V

def corrected_robin(C,V,R):
    """Enforce projected curved Lorenz trace; retain complementary Robin rows."""
    P=V.T@C[1];F=V.T@(C[0]+C[1]@R)
    u,s,vh=svd(P,full_matrices=False)
    if s[-1]<1e-10*s[0]:
        raise ValueError("outer radial Lorenz map not surjective")
    right=vh.conj().T@np.diag(1/s)@u.conj().T
    RR=R-right@F
    comp=np.eye(R.shape[0])-right@P
    return RR,dict(vector_dofs=V.shape[1],radial_map_min_singular=float(s[-1]),
        radial_map_condition=float(s[0]/s[-1]),
        projected_operator_defect=norm(V.T@(C[0]+C[1]@RR)),
        unchanged_complement_defect=norm(comp@(RR-R)),
        robin_operator_change=norm(RR-R)/norm(R))

def reflection_controls():
    rows=[]
    for w in (1.15,W):
        for r in (3.5,5.5):
            z=w*r;b=1j*w-1/r
            for l in (0,1,2,4,6):
                hp=hankel(l,z);hm=spherical_jn(l,z)-1j*spherical_yn(l,z)
                dp=w*(spherical_jn(l,z,True)+1j*spherical_yn(l,z,True))
                dm=w*(spherical_jn(l,z,True)-1j*spherical_yn(l,z,True))
                # amplitude of incoming/outgoing Hankel coefficients (real W is physical).
                reflection=abs((dp-b*hp)/(dm-b*hm))
                exact=abs((dp-impedance(l,w,r)*hp)/(dm-impedance(l,w,r)*hm))
                rows.append(dict(W=[complex(w).real,complex(w).imag],radius=r,ell=l,
                                 sommerfeld_reflection=float(reflection),exact_cap_reflection=float(exact)))
    return rows

def cheb(n,a,b):
    x=(1-np.cos(np.pi*np.arange(n)/(n-1)))/2*(b-a)+a
    bw=(-1.)**np.arange(n);bw[[0,-1]]*=.5
    dx=x[:,None]-x[None,:]
    D=np.zeros((n,n))
    mask=~np.eye(n,dtype=bool)
    D[mask]=((bw[None,:]/bw[:,None])[mask]/dx[mask])
    D[np.diag_indices(n)]=-D.sum(axis=1)
    assert norm(D@x-np.ones(n))<1e-10
    return x,D,D@D

def exact_values(ell,w,r,a):
    return hankel(ell,w*r)/hankel(ell,w*a)

def kernel(A,tol=1e-10):
    _,s,vh=svd(A,full_matrices=True)
    rank=int(np.count_nonzero(s>tol*s[0])) if len(s) and s[0]>0 else 0
    return vh[rank:].conj().T,s,rank

def metric_seed(ang,w,m):
    ell=np.array([l for _,l,_ in ang[2]])
    C=flat_gauge(INNER,ang,w,m)
    g=C[0]+C[1]*impedance(ell,w,INNER)[None,:]
    K,s,rank=kernel(g)
    # deterministic projection of ++,l=0 (for m=2), otherwise a fixed index.
    idx=next((j for j,(i,l,k) in enumerate(ang[2]) if PAIR[i]==(1,1) and l==0),0)
    u=K@(K[idx].conj());u/=norm(u)
    return u,K,s,rank

def curvature_control(ang,u,w,m,r):
    """One nonzero tidal-curvature check for a flat outgoing Lorenz seed."""
    th,wg,modes,P,Pt,Ptt=ang
    ell=np.array([l for _,l,_ in modes])
    val=exact_values(ell,w,r,INNER)*u
    dr=impedance(ell,w,r)*val
    ddr=-2/r*dr-(w*w-ell*(ell+1)/r**2)*val
    j=len(th)//2
    E,T,A=transform_columns(r,th[j],P[j],Pt[j],Ptt[j])
    p=np.einsum("dkij,dj->ki",A,np.array([val,dr,ddr]))
    pj=spatial_jet(np.array([unpack(v) for v in p]),w,m)
    gj=flat_metric_jet(r,th[j]);geo=geometry(gj)
    _,ddp=covariant_second(pj,geo[1],geo[2])
    ddh=np.empty_like(ddp)
    for a in range(4):
        for b in range(4):
            ddh[a,b]=trace_reverse(gj[0],ddp[a,b])
    tidal=(ddh[0,:,0,:].T+ddh[0,:,0,:]-ddh[0,0]-ddh[:,:,0,0])/2
    # spatial normalized covectors, transform to Cartesian coordinates.
    iE=np.linalg.inv(E)
    return norm((iE.T@tidal@iE)[1:,1:])

def flat_identity_controls():
    # Independent tensor symbol identity in a compatible Cartesian Fourier space.
    rng=np.random.default_rng(20261203);err=[];bad=[]
    g=np.diag([-1.,1.,1.,1.])
    for i in range(20):
        p=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));p=(p+p.T)/2
        q=1j*np.r_[-W,rng.integers(-5,6,3)]
        z=q@g@p;l=q@g@q
        Q=(np.outer(q,z)+np.outer(z,q)-g*(q@g@z))/2
        D=-l*p/2
        scale=max(norm(q)*norm(D+Q),1e-30)
        err.append(norm(q@g@(D+Q))/scale)
        bad.append(norm(q@g@D)/max(norm(q)*norm(D),1e-30))
    return dict(symbol_bianchi_max=max(err),omitted_Q_max=max(bad),samples=len(err))

def point_angular(modes,t):
    mu=np.cos(t);sin=np.sin(t)
    P=np.zeros((10,len(modes)));Pt=P.copy();Ptt=P.copy()
    for j,(i,l,k) in enumerate(modes):
        a=abs(k)
        scale=np.exp(.5*(np.log((2*l+1)/2)+gammaln(l-a+1)-gammaln(l+a+1)))
        p=scale*lpmv(a,l,mu);low=scale*lpmv(a,l-1,mu) if l>a else 0.
        pt=-(l*mu*p-(l+a)*low)/(mu*mu-1)*sin
        P[i,j]=p;Pt[i,j]=pt;Ptt[i,j]=-mu/sin*pt-(l*(l+1)-k*k/(sin*sin))*p
    return P,Pt,Ptt

def bianchi_audit(bg,family,ang,rs,field,w,m):
    """Independently differentiate E and background G of an actual solved field."""
    from functools import lru_cache
    from numpy.polynomial.chebyshev import chebfit,chebval,chebder
    a,b=rs[0],rs[-1];scale=2/(b-a)
    c=chebfit(scale*(rs-a)-1,field,len(rs)-1)
    dc=chebder(c)*scale;ddc=chebder(c,2)*scale**2
    def metric(r,t): return coordinate_metric(bg,r,t,family)
    def gj_at(r,t):
        return flat_metric_jet(r,t) if family=="flat" else jets(metric,r,t,.004)
    @lru_cache(None)
    def field_at(r,t):
        P,Pt,Ptt=point_angular(ang[2],t)
        E,T,A=transform_columns(r,t,P,Pt,Ptt)
        x=scale*(r-a)-1
        p=np.einsum("dkij,dj->ki",A,np.array([chebval(x,c),chebval(x,dc),chebval(x,ddc)]))
        pj=spatial_jet(np.array([unpack(v) for v in p]),w,m)
        gj=gj_at(r,t);geo=geometry(gj)
        op=reduce_einstein(gj,pj,geo)
        return pj,gj,geo,op
    out=[]
    for r,t in ((a+.38*(b-a),.93),(a+.67*(b-a),1.23)):
        for h in (.012,.006):
            pj,gj,geo,op=field_at(r,t)
            inv,G,*_=geo
            H,dH,_=jets(lambda x,q:trace_reverse(field_at(x,q)[1][0],field_at(x,q)[0][0]),r,t,h,w,m)
            E,dE,_=jets(lambda x,q:field_at(x,q)[3]["full"],r,t,h,w,m)
            F,dF,_=jets(lambda x,q:field_at(x,q)[2][-1],r,t,h)
            def cov(d,T):
                return d-np.einsum("cpa,cb->pab",G,T)-np.einsum("cpb,ac->pab",G,T)
            low=lambda d:(d.transpose(0,2,1)+d.transpose(2,0,1)-d.transpose(1,2,0))/2
            dcg=np.einsum("de,cae->dca",inv,low(dH))-np.einsum("de,cae->dca",inv@H@inv,low(gj[1]))
            source=(np.einsum("ac,cab->b",inv@H@inv,cov(dF,F))
                    +np.einsum("ac,dca,db->b",inv,dcg,F)+np.einsum("ac,dcb,ad->b",inv,dcg,F))
            div=np.einsum("pa,pab->b",inv,cov(dE,E))
            EE=frame_jets(r,t)[0];iE=np.linalg.inv(EE)
            scale0=max(norm(iE.T@pj[0]@iE),1e-30)
            out.append(dict(radius=float(r),theta=t,step=h,
                 div_E_per_field=norm(iE.T@div)/scale0,
                 offshell_source_per_field=norm(iE.T@source)/scale0,
                 bianchi_defect_per_field=norm(iE.T@(div-source))/scale0))
    return out

def shell(bg,family,m,L,nr,outer,w,step=.006,save_operators=False):
    nq=max(20,2*L+8);ang=angular(m,L,nq)
    ell=np.array([l for _,l,_ in ang[2]]);n=len(ell)
    rs,D,D2=cheb(nr,INNER,outer)
    blocks_all=[];gauge=[];metrics=[]
    for i,r in enumerate(rs):
        bs,cs,gdev,ricci=blocks(bg,family,r,ang,w,m,step)
        blocks_all.append(bs);gauge.append(cs);metrics.append((gdev,ricci))
    B=np.asarray(blocks_all);C=np.asarray(gauge)
    A=np.zeros((nr*n,nr*n),complex)
    eye=np.eye(n);robin=impedance(ell,w,outer)
    A[:n,:n]=eye
    for i in range(1,nr-1):
        A[i*n:(i+1)*n]=np.concatenate([D2[i,j]*B[i,2]+D[i,j]*B[i,1]+(B[i,0] if i==j else 0)
                                     for j in range(nr)],axis=1)
    A[-n:]=np.concatenate([D[-1,j]*eye-(np.diag(robin) if j==nr-1 else 0)
                           for j in range(nr)],axis=1)
    rhs=np.zeros((nr*n,n),complex);rhs[:n]=eye
    rowscale=np.max(abs(A),axis=1)
    U=solve(A/rowscale[:,None],rhs/rowscale[:,None]).reshape(nr,n,n)
    residual=norm((A@U.reshape(nr*n,n)-rhs)/rowscale[:,None])/norm(rhs/rowscale[:,None])
    Ud=np.einsum("ij,jab->iab",D,U)
    Z=np.array([c[0]@u+c[1]@v for c,u,v in zip(C,U,Ud,strict=True)])
    cf=flat_gauge(outer,ang,w,m)
    cap=cf[0]+cf[1]*robin[None,:]
    K,csing,crank=kernel(cap)
    # pull back the exact flat cap constraint to the inner Dirichlet input space.
    capmap=cap@U[-1]
    # Rank is known from the cap, not an empirical rank inflation due to roundoff.
    _,sing,vh=svd(capmap,full_matrices=True)
    H=vh[crank:].conj().T
    seed,K0,s0,r0=metric_seed(ang,w,m)
    pr=H@(H.conj().T@seed);pn=norm(pr)
    if pn<1e-8: raise ValueError("no projected seed")
    pr/=pn
    def rms(a,u):
        field=np.einsum("iab,b->ia",U,u)
        z=np.einsum("iab,b->ia",a,u)
        return norm(z)/norm(field)
    def matrix_rms(a,u):
        return norm(a@u)/norm(U@u)
    exact=np.array([np.diag(exact_values(ell,w,r,INNER)) for r in rs])
    exactd=np.array([np.diag(impedance(ell,w,r)*exact_values(ell,w,r,INNER)) for r in rs])
    # Check the flat outgoing constraint subspace at every radius using analytical Hankel derivatives.
    exact_constraint=[]
    for r,e,ed in zip(rs,exact,exactd,strict=True):
        c=flat_gauge(r,ang,w,m)
        exact_constraint.append(norm((c[0]@e+c[1]@ed)@K0)/norm(e@K0))
    # Cap-compatible input-space least squares. It changes the trace, so it is
    # not a substitute for an interior solution that fixes all Dirichlet data.
    CH=(Z@H).reshape(-1,H.shape[1])/np.sqrt(nr)
    gram=CH.conj().T@CH
    a0=H.conj().T@seed
    trade=[]
    for lam in (0.,1.,100.,10000.):
        x=solve(np.eye(len(a0))+lam*gram,a0,assume_a="her")
        u=H@x;u/=norm(u)
        trade.append(dict(penalty=lam,seed_overlap=float(abs(np.vdot(seed,u))),
                   cap_residual=norm(capmap@u)/norm(U[-1]@u),
                   bulk_gauge_rms=rms(Z,u),star_join_Z=norm(Z[-1]@u)/norm(U[-1]@u)))
    # A distinct boundary construction: replace only the gauge-sensitive
    # radial derivative directions by the actual curved Lorenz condition.
    V=vector_projection(ang,m,L)
    R=np.diag(robin)
    RR,bc=corrected_robin(C[-1],V,R)
    Ag=A.copy()
    Ag[-n:]=np.concatenate([D[-1,j]*eye-(RR if j==nr-1 else 0)
                            for j in range(nr)],axis=1)
    gs=np.max(abs(Ag),axis=1)
    Ug=solve(Ag/gs[:,None],rhs/gs[:,None]).reshape(nr,n,n)
    Ugd=np.einsum("ij,jab->iab",D,Ug)
    Zg=np.array([c[0]@u+c[1]@v for c,u,v in zip(C,Ug,Ugd,strict=True)])
    # The inner trace is selected from the homogeneous inner Lorenz kernel.
    Hi,si,ri=kernel(V.T@Zg[0])
    ui=Hi@(Hi.conj().T@seed)
    ui/=norm(ui)
    def gauge_summary(sol,deriv,Zmat,u):
        field=sol@u;z=Zmat@u
        inner,join=field[0],field[-1]
        return dict(inner_Z=norm(z[0])/norm(inner),outer_Z=norm(z[-1])/norm(join),
            projected_inner_Z=norm(V.T@z[0])/norm(inner),
            projected_outer_Z=norm(V.T@z[-1])/norm(join),
            bulk_Z=norm(z)/norm(field),seed_overlap=float(abs(np.vdot(seed,u))),
            flat_outgoing_defect=norm(deriv[-1]@u-R@join)/norm(join),
            flat_cap_trace_Z=norm(cap@join)/norm(join),
            inner_trace_norm=norm(inner),outer_trace_norm=norm(join))
    bc.update(algebraic_residual=norm((Ag@Ug.reshape(nr*n,n)-rhs)/gs[:,None])/norm(rhs/gs[:,None]),
              inner_projected_rank=ri,inner_projected_kernel_dim=Hi.shape[1],
              inner_projected_singular_values=si.tolist(),
              base_cap_projected=gauge_summary(U,Ud,Z,pr),
              corrected_fixed_seed=gauge_summary(Ug,Ugd,Zg,seed),
              corrected_two_sided=gauge_summary(Ug,Ugd,Zg,ui),
              fixed_seed_field_change=norm((Ug-U)@seed)/norm(U@seed))
    if family=="flat":
        bc["flat_exact_seed_robin_change"]=norm((RR-R)@exact[-1]@seed)/norm(exact[-1]@seed)
        bc["flat_two_sided_field_error"]=norm((Ug-exact)@ui)/norm(exact@ui)
    out=dict(family=family,m=m,L=L,nr=nr,outer=outer,W=[w.real,w.imag],unknowns=nr*n,
             modes=n,cap_rank=crank,cap_kernel_dim=K.shape[1],inner_flat_kernel_dim=K0.shape[1],
             flat_exact_constraint_max=max(exact_constraint),
             algebraic_residual=residual,robin_residual=norm(Ud[-1]-robin[:,None]*U[-1])/norm(U[-1]),
             cap_kernel_residual=norm(capmap@H)/norm(capmap),
             raw_cap_seed_residual=norm(capmap@seed)/norm(U[-1]@seed),
             projected_cap_seed_residual=norm(capmap@pr)/norm(U[-1]@pr),
             projected_seed_overlap=pn,seed_tidal_curvature=curvature_control(ang,seed,w,m,2.1),
             all_input_bulk_gauge_rms=norm(Z)/norm(U),
             cap_filtered_bulk_gauge_rms=matrix_rms(Z,H),
             raw_seed_bulk_gauge_rms=rms(Z,seed),projected_seed_bulk_gauge_rms=rms(Z,pr),
             raw_seed_star_join_Z=norm(Z[-1]@seed)/norm(U[-1]@seed),
             projected_seed_star_join_Z=norm(Z[-1]@pr)/norm(U[-1]@pr),
             background_join_flat_mismatch=metrics[-1][0],max_background_ricci=max(p[1] for p in metrics),
             cap_singular_values=csing.tolist(),transferred_cap_singular_values=sing.tolist(),
             cap_filter_tradeoff=trade,
             modes_order=[list(mode) for mode in ang[2]],
             corrected_boundary=bc,
             cap_pullback_rank=int(np.count_nonzero(sing>1e-10*sing[0])),
             seed_cap_amplitude=norm(U[-1]@seed),projected_cap_amplitude=norm(U[-1]@pr),
             response_real=Ud[0].real.tolist(),response_imag=Ud[0].imag.tolist())
    if family=="flat":
        out["flat_inner_DtN_error"]=norm(Ud[0]-exactd[0])/norm(exactd[0])
        out["flat_field_error"]=norm(U-exact)/norm(exact)
        out["independent_flat_gauge_matrix_error"]=max(norm(c-flat_gauge(r,ang,w,m)) for r,c in zip(rs,C))
        out["flat_operator_error"]=max(norm(b[2]+np.eye(n)/2)+
            norm(b[1]+np.eye(n)/r)+norm(b[0]+np.diag(w*w-ell*(ell+1)/r**2)/2)
            for b,r in zip(B,rs))
    # Original Einstein and reduced strong residual away from radial and angular
    # assembly nodes, including angular leakage beyond the projected basis.
    from numpy.polynomial.chebyshev import chebfit,chebval,chebder
    z=2*(rs-INNER)/(outer-INNER)-1;scale=2/(outer-INNER)
    angles=angular(m,L,nq+5)
    th,wg,_,P,Pt,Ptt=angles
    checks={}
    for label,sol,selected in (("raw",U,seed),("cap_projected",U,pr),
                              ("corrected_fixed_seed",Ug,seed),("corrected_two_sided",Ug,ui)):
        coef=chebfit(z,np.einsum("iab,b->ia",sol,selected),nr-1)
        rr=[];ee=[];ff=[];zg=[]
        for x in (.217,.483,.793):
            r=INNER+(outer-INNER)*x;v=2*x-1
            u=chebval(v,coef);du=chebval(v,chebder(coef))*scale;ddu=chebval(v,chebder(coef,2))*scale**2
            for j,t in enumerate(th):
                E,T,A=transform_columns(r,t,P[j],Pt[j],Ptt[j])
                p=np.einsum("dkij,dj->ki",A,np.array([u,du,ddu]))
                pj=spatial_jet(np.array([unpack(vec) for vec in p]),w,m)
                gj=flat_metric_jet(r,t) if family=="flat" else jets(
                    lambda xx,tt:coordinate_metric(bg,xx,tt,family),r,t,step/1.2)
                op=reduce_einstein(gj,pj,geometry(gj))
                iE=np.linalg.inv(E);fac=np.sqrt(wg[j])
                rr.append(fac*iE.T@(op["reduced"]+op["nonvacuum"])@iE)
                ee.append(fac*iE.T@op["full"]@iE)
                ff.append(fac*iE.T@pj[0]@iE)
                zg.append(fac*iE.T@op["Z"])
        checks[label]=dict(reduced=norm(rr)/norm(ff),original_Einstein=norm(ee)/norm(ff),gauge=norm(zg)/norm(ff))
    out["offgrid_strong"]=checks
    out["corrected_boundary"]["offgrid_two_sided"]=checks["corrected_two_sided"]
    out["offgrid_reduced_residual"]=checks["cap_projected"]["reduced"]
    out["offgrid_gauge_residual"]=checks["cap_projected"]["gauge"]
    if m==2 and nr==21 and outer==3.5 and ((family=="flat" and L==4) or (family=="star" and L==6)):
        out["solved_field_bianchi"]=bianchi_audit(bg,family,ang,rs,Ug@ui,w,m)
    if save_operators:
        encode=lambda a:dict(real=a.real.tolist(),imag=a.imag.tolist(),shape=list(a.shape))
        out["operators"]={
            "flat_robin":encode(R),"corrected_robin":encode(RR),
            "base_inner_DtN":encode(Ud[0]),"corrected_inner_DtN":encode(Ugd[0]),
            "inner_constraint_basis":encode(Hi),"restricted_inner_DtN":encode(Ugd[0]@Hi),
            "projected_inner_gauge_map":encode(V.T@Zg[0]),
            "flat_cap_trace_gauge":encode(cap),
            "selected_inner_trace":encode(ui),"selected_outer_trace":encode(Ug[-1]@ui),
            "selected_outer_derivative":encode(Ugd[-1]@ui),
            "projected_outer_gauge_radial":encode(V.T@C[-1,1]),
            "projected_outer_gauge_value":encode(V.T@C[-1,0])}
    return out

def main(packets,output,lane,case=None,save_operators=False):
    rows=[]
    if lane=="flat":
        bg=None
        configs=[("flat",2,4,13,3.5,W),("flat",2,4,21,3.5,W),
                 ("flat",2,6,21,3.5,W),("flat",-2,4,21,3.5,-W.conjugate()),
                 ("flat",0,4,21,3.5,W),("flat",1,4,21,3.5,W)]
    else:
        bg=load_packet(packets,lane)
        configs=[("star",2,4,13,3.5,W),("star",2,4,21,3.5,W),
                 ("star",2,6,21,3.5,W),("star",2,4,21,5.5,W)]
    if lane=="id_BU8_401" and case==4: configs.append(("star",2,8,21,3.5,W))
    if case is not None: configs=[configs[case]]
    for fam,m,L,n,r,w in configs:
        row=shell(bg,fam,m,L,n,r,w,save_operators=save_operators);rows.append(row)
        print(lane,m,L,n,r,{k:row[k] for k in ("cap_rank","cap_kernel_dim","flat_exact_constraint_max",
             "algebraic_residual","raw_seed_bulk_gauge_rms","projected_seed_bulk_gauge_rms",
             "projected_cap_seed_residual","projected_seed_star_join_Z","offgrid_reduced_residual")},flush=True)
        output.write_text(json.dumps(dict(lane=lane,packet_sha256=None if bg is None else bg.manifest["packet_sha256"],
          scope="Finite tensor shell with exact flat outgoing cap, not true rotating-star infinity",
          flat_symbol=flat_identity_controls(),flat_reflections=reflection_controls(),rows=rows),indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("output",type=Path)
    p.add_argument("lane",choices=("flat","id_BU0_401","id_BU8_401"))
    p.add_argument("--case",type=int)
    p.add_argument("--save-operators",action="store_true")
    a=p.parse_args();main(a.packets,a.output,a.lane,a.case,a.save_operators)
