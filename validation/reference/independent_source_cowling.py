"""N09 independent one-jump scalar weak reference from original EOS bytes.

No compose_eos imports. Direct analytic piece laws, radial DOP853
background, split exact EOS knots in integration quadrature; no production
interpolator. Shared physical barotrope and ideal conversion assumptions.
"""
import io,json,zipfile,hashlib,math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh
from numpy.polynomial.legendre import leggauss
from independent_cowling import C_SI,G_SI,C_KM_S,nodes
GEO=G_SI*1.602176634e32/C_SI**4*1e6
ROOT=Path(__file__).resolve().parents[2]
class Source:
    def __init__(self,model):
        a=json.loads((ROOT/"specs/production/source_baseline_lock.json").read_text())["archive"]
        raw=(ROOT/a["path"]).read_bytes()
        assert hashlib.sha256(raw).hexdigest()==a["sha256"]
        c=a["contracts"][0 if model=="M2" else 1]
        with zipfile.ZipFile(io.BytesIO(raw)) as z,zipfile.ZipFile(io.BytesIO(z.read(a["nested_member"]))) as w:
            blob=w.read(c["member"])
        self.digest=hashlib.sha256(blob).hexdigest();assert self.digest==c["sha256"]
        d=json.loads(blob);self.model=model;self.s=d["surface"];self.a=self.s["rest_energy_MeV"]
        o=d["outer"];self.on,self.op,self.oF,self.og=map(np.array,(o["n_fm3"],o["p_MeV_fm3"],o["F_MeV"],o["gamma"]))
        self.om=self.oF+self.op/self.on
        self.oh=np.log(self.om/self.a)
        u=d["upper"];self.un,self.up,self.ue=map(np.array,(u["n"],u["p"],u["epsilon"]))
        self.um=(self.up+self.ue)/self.un
        self.j=u["sharp_interfaces"][0];assert len(u["sharp_interfaces"])==1
        self.us=self.um.copy();self.us[self.j+1]=self.us[self.j]
        self.uh=np.log(self.us/self.a);self.ht=self.uh[self.j]
        b=d["lower_bridge"];assert b["kind"]=="causal_exponential_n_over_mu"
        self.k=b["kappa"];self.bl,self.bw=b["mu_left_MeV"],b["mu_width_MeV"]
        x,y=b["endpoint_states"];self.bn=x["n"];self.bp=x["p"];self.by=self.bn/self.bl;self.bdy=y["n"]/(self.bl+self.bw)-self.by
        self.bh=math.log((self.bl+self.bw)/self.a)
        self.hs=math.log1p(self.s["gamma"]/(self.s["gamma"]-1)*self.s["p0"]/self.s["n0"]/self.a)
        self.knots=np.unique(np.r_[self.hs,self.oh,self.bh,self.uh])
    def state(self,h,side="high"):
        arr=np.asarray(h,float);sh=arr.shape;h=arr.reshape(-1)
        if np.any(~np.isfinite(h)) or np.any(h<0) or np.any(h>self.uh[-1]+1e-14):raise ValueError("source support")
        mu=self.a*np.exp(h);n=np.empty(len(h));p=n.copy();e=n.copy();q=n.copy()
        mask=h<=self.hs
        x=h[mask];g=self.s["gamma"];z=self.a*np.expm1(x)*(g-1)/g
        nn=self.s["n0"]*(z/(self.s["p0"]/self.s["n0"]))**(1/(g-1))
        nn=np.minimum(nn,self.s["n0"]);pp=self.s["p0"]*(nn/self.s["n0"])**g
        n[mask]=nn;p[mask]=pp;e[mask]=self.a*nn+pp/(g-1);q[mask]=mu[mask]/(g*z)
        mask=(h>self.hs)&(h<=self.oh[-1])
        j=np.clip(np.searchsorted(self.om,mu[mask],side="right")-1,0,len(self.og)-1)
        g=self.og[j];q0=self.op[j]/self.on[j];dm=mu[mask]-self.om[j]
        x=np.empty_like(dm);near=abs(g-1)<1e-10
        x[near]=dm[near]/q0[near];x[~near]=np.log1p(dm[~near]*(g[~near]-1)/(g[~near]*q0[~near]))/(g[~near]-1)
        nn=self.on[j]*np.exp(x);pp=self.op[j]*np.exp(g*x)
        n[mask]=nn;p[mask]=pp;e[mask]=mu[mask]*nn-pp;q[mask]=mu[mask]*nn/(g*pp)
        mask=(h>self.oh[-1])&(h<=self.bh)
        t=np.clip((mu[mask]-self.bl)/self.bw,0,1);k=self.k;den=np.expm1(k)
        z=k*t;phi=np.expm1(z)/den;dp=k*np.exp(z)/den
        f0=(np.expm1(z)/k-t)/den;f1=((np.exp(z)*(z-1)+1)/k**2-t*t/2)/den
        y=self.by+self.bdy*phi;nn=mu[mask]*y
        pp=self.bp+self.bw*(self.by*(self.bl*t+self.bw*t*t/2)+self.bdy*(self.bl*f0+self.bw*f1))
        n[mask]=nn;p[mask]=pp;e[mask]=mu[mask]*nn-pp;q[mask]=mu[mask]*(y+mu[mask]*self.bdy*dp/self.bw)/nn
        mask=h>self.bh
        mm=mu[mask];hh=h[mask]
        j=np.clip(np.searchsorted(self.us,mm,side="right")-1,0,len(self.un)-2)
        at=abs(hh-self.ht)<=8*np.finfo(float).eps*max(1.,abs(self.ht))
        j[at]=self.j-1 if side=="low" else self.j+1
        if np.any(j==self.j):raise ValueError("coexistence not resolved")
        a,b=self.um[j],self.um[j+1];w=b-a;t=np.clip((mm-a)/w,0,1)
        A=w*self.un[j];D=self.up[j+1]-self.up[j];B=3*D-2*A-w*self.un[j+1];C=-2*D+A+w*self.un[j+1]
        pp=self.up[j]+t*(A+t*(B+t*C));nn=(A+t*(2*B+3*C*t))/w;dn=(2*B+6*C*t)/w**2
        ee=mm*nn-pp;qq=mm*dn/nn
        if np.any(at):
            row=self.j if side=="low" else self.j+1
            pp[at]=self.up[self.j];nn[at]=self.un[row];ee[at]=self.ue[row]
            qq[at]=self.um[row]*dn[at]/nn[at]
        n[mask]=nn;p[mask]=pp;e[mask]=ee;q[mask]=qq
        if np.any(~np.isfinite(np.r_[p,e,n,q])) or np.any(n<=0) or np.any(q<=0):raise ValueError("nonpositive/nonfinite source state")
        return tuple(x.reshape(sh) for x in (p*GEO,e*GEO,n,q))
    def central(self,nc):
        if self.un[self.j]<nc<self.un[self.j+1]:raise ValueError("central density gap")
        if nc<=self.un[self.j]:
            return brentq(lambda h:float(self.state(h,"low")[2])-nc,1e-15,self.ht,xtol=1e-15)
        return brentq(lambda h:float(self.state(h,"high")[2])-nc,self.ht,self.uh[-1],xtol=1e-15)

def background(e,nc,hs,*,tol=1e-10,max_step=.03,r0=1e-4):
    hc=e.central(nc);p,eps,_,_=e.state(hc)
    init=[4*math.pi*float(eps)*r0**3/3,hc-2*math.pi*float(eps/3+p)*r0*r0]
    phases=[("high",e.ht),("low",hs)] if hc>e.ht else [("low",hs)]
    segments=[];start=r0
    for side,end in phases:
        begin=init[1]
        def fun(r,y):
            m,h=y;pp,ee,_,_=e.state(np.clip(h,end,begin),side)
            return [4*math.pi*r*r*float(ee),-(m+4*math.pi*r**3*float(pp))/(r*(r-2*m))]
        def event(r,y):return y[1]-end
        event.terminal=True;event.direction=-1
        sol=solve_ivp(fun,(start,1000.),init,method="DOP853",rtol=tol,atol=[tol*.01,tol*.001],max_step=max_step,events=event,dense_output=True)
        if not sol.success or len(sol.t_events[0])!=1:raise RuntimeError("radial event failed")
        stop=float(sol.t_events[0][0]);m=float(sol.y_events[0][0,0])
        segments.append(dict(side=side,rlo=0. if not segments else start,rhi=stop,hhi=hc if not segments else begin,hlo=end,sol=sol.sol,nfev=sol.nfev))
        start=stop;init=[m,end]
    R=start;M=m;phi0=.5*math.log1p(-2*M/R)+hs
    def states(seg,r):
        r=np.asarray(r,float);m,h=seg["sol"](np.maximum(r,r0))
        m=np.where(r<r0,4*math.pi*float(eps)*r**3/3,m)
        h=np.where(r<r0,hc-2*math.pi*float(eps/3+p)*r*r,h)
        h=np.clip(h,seg["hlo"],seg["hhi"])
        pp,ee,n,q=e.state(h,seg["side"])
        lam=-.5*np.log1p(-2*np.divide(m,r,out=np.zeros_like(r),where=r>0));phi=phi0-h
        g=np.divide(m+4*math.pi*r**3*pp,r*(r-2*m),out=np.zeros_like(r),where=r>0)
        return n,q,phi,lam,g
    return dict(hc=hc,hs=hs,M=M,R=R,segments=segments,states=states,controls=dict(tol=tol,max_step=max_step,r0=r0))
def phase_mesh(e,b,seg,N):
    # Every exact smooth source knot in the traversed domain plus uniform r
    # subdivision and geometric near-surface enthalpy levels.
    a,c=seg["rlo"],seg["rhi"];lo,hi=seg["hlo"],seg["hhi"]
    h=e.knots[(e.knots>lo)&(e.knots<hi)]
    if seg is b["segments"][-1]:h=np.unique(np.r_[h,np.geomspace(lo,min(hi,max(lo*1.01,1e-3)),120)[1:-1]])
    rlo=np.full(len(h),max(a,b["controls"]["r0"]));rhi=np.full(len(h),c)
    valid=h<seg["sol"](max(a,b["controls"]["r0"]))[1]
    h=h[valid];rlo=rlo[valid];rhi=rhi[valid]
    for i in range(48):
        mid=(rlo+rhi)/2;z=seg["sol"](mid)[1];mask=z>h
        rlo=np.where(mask,mid,rlo);rhi=np.where(mask,rhi,mid)
    r=np.sort(np.r_[np.linspace(a,c,max(16,round(N*(c-a)/b["R"]))+1),(rlo+rhi)/2])
    # Drop indistinguishable source/mesh duplicates, preserve endpoints.
    keep=np.r_[True,np.diff(r)>1e-12*max(1.,b["R"])]
    r=r[keep];r[0]=a;r[-1]=c
    return r
def spectrum_source(e,b,law,N,gauss=6,count=8,profile_points=720):
    R=b["R"];M=b["M"];z,w=leggauss(gauss);t=(z+1)/2
    rows=[];cols=[];K=[];B=[];meta=[];nd=0
    # Scale density tracer globally; no phase-specific normalization.
    nscale=float(e.state(b["hc"])[2])
    for j,seg in enumerate(b["segments"]):
        r=phase_mesh(e,b,seg,N);x=r/R;dx=np.diff(x);xx=x[:-1,None]+dx[:,None]*t
        n,q,phi,lam,g=b["states"](seg,(xx*R).ravel())
        n=n.reshape(xx.shape)/nscale;q=q.reshape(xx.shape);phi=phi.reshape(xx.shape);lam=lam.reshape(xx.shape)
        aa=xx*xx*n*np.exp(2*phi-lam);bb=6*n*np.exp(2*phi+lam);dd=xx*xx*n*q*np.exp(lam)
        basis=np.stack((1-t,t),axis=-1);u=basis[None,:,:]*xx[:,:,None]**2
        du=2*xx[:,:,None]*basis[None,:,:]+xx[:,:,None]**2*np.array([-1.,1.])[None,None,:]/dx[:,None,None]
        wt=dx[:,None]*w[None,:]/2
        ke=np.einsum("eg,eg,egi,egj->eij",wt,aa,du,du)+np.einsum("eg,eg,egi,egj->eij",wt,bb,u,u)
        be=np.einsum("eg,eg,egi,egj->eij",wt,dd,u,u)
        ids=np.arange(len(x))+nd
        if j and law=="rapid":ids-=1
        nd=int(ids[-1]+1)
        ij=np.stack((ids[:-1],ids[1:]),axis=-1)
        rows.extend(np.repeat(ij,2,axis=1).ravel());cols.extend(np.tile(ij,(1,2)).ravel())
        K.extend(ke.ravel());B.extend(be.ravel())
        meta.append(dict(seg=seg,x=x,ids=ids))
    # Interface terms in x coordinate. U=x²F at traces.
    interface_mass=None
    if len(meta)==2:
        a,c=meta;rt=a["seg"]["rhi"];xt=rt/R
        nh=float(e.state(e.ht,"high")[2])/nscale;nl=float(e.state(e.ht,"low")[2])/nscale
        _,_,_,lam,g=b["states"](a["seg"],np.array([rt]));coef=xt**2*math.exp(float(lam[0]))/(R*float(g[0]))
        if law=="rapid":
            ids=[a["ids"][-1]];v=np.array([xt**2]);block=coef*(nh-nl)*np.outer(v,v)
        elif law=="slow":
            ids=[a["ids"][-1],c["ids"][0]];v=xt**2*np.array([nh,-nl]);block=coef/(nh-nl)*np.outer(v,v)
        else:raise ValueError("conversion required")
        for i,k in enumerate(ids):
            for j,l in enumerate(ids):rows.append(k);cols.append(l);K.append(0.);B.append(block[i,j])
        interface_mass=dict(r_km=rt,law=law,n_high=nh,n_low=nl,block=block.tolist())
    n,q,phi,lam,g=b["states"](meta[-1]["seg"],np.array([R]))
    s=float(n[0]/nscale*np.exp(lam[0])/(R*g[0]))
    rows.append(nd-1);cols.append(nd-1);K.append(0.);B.append(s)
    K=coo_matrix((K,(rows,cols)),shape=(nd,nd)).tocsc();B=coo_matrix((B,(rows,cols)),shape=(nd,nd)).tocsc()
    S=diags(1/np.sqrt(K.diagonal()));Ks=(S@K@S).tocsc();Bs=(S@B@S).tocsc()
    eig,vec=eigsh(Ks,k=count,M=Bs,sigma=0.,which="LM",tol=1e-11,v0=np.linspace(1.,2.,nd),maxiter=8000)
    ix=np.argsort(eig);eig=eig[ix];vec=S@vec[:,ix];out=[]
    for l,v in zip(eig,vec.T):
        if l<=0:raise RuntimeError("nonpositive eigenvalue")
        v/=np.max(abs(v));f=C_KM_S/(2*math.pi*R)*math.sqrt(l)
        modes=[];nw=[];nv=[]
        for p in meta:
            x=p["x"];a=v[p["ids"]]
            # Interpolate finite-element F at uniform physical radius; node
            # diagnostic on actual internal FE nodes as well.
            mid=.5*(x[1:]+x[:-1]);fm=.5*(a[1:]+a[:-1]);dF=np.diff(a)/np.diff(x)
            n,q,phi,lam,g=b["states"](p["seg"],mid*R)
            W=-R*mid**2*np.exp(2*phi-lam)*(2*mid*fm+mid**2*dF)
            n,q,phi,lam,g=b["states"](p["seg"],x*R);V=np.exp(2*phi)*x**2*a
            # Use the same physical phase-local component cutoff as N07.
            nw.append(nodes(W));nv.append(nodes(V))
            uu=np.linspace(x[0],x[-1],profile_points);ww=np.interp(uu,mid,W);vv=np.interp(uu,x,V)
            modes.append(dict(r_km=(uu*R).tolist(),W=ww.tolist(),V=vv.tolist()))
        k=K@v;m=l*(B@v);res=float(np.linalg.norm(k-m)/(np.linalg.norm(k)+np.linalg.norm(m)))
        out.append(dict(frequency_hz=f,sigma_bar=math.sqrt(l/(M/R)),W_by_phase=nw,V_by_phase=nv,W_total=sum(nw),V_total=sum(nv),matrix_residual=res,profiles=modes))
    return dict(N=N,gauss=gauss,dof=nd,source_sha256=e.digest,hc=b["hc"],surface_h=b["hs"],M_geom_km=M,R_km=R,background_controls=b["controls"],interface_mass=interface_mass,surface_mass=s,modes=out,scope="independent finite-element spectrum, no mode labels from frequency ordering")
