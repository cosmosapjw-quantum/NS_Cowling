"""Independent radial polynomial and saved-field readback for center coupling."""
import argparse,json
from pathlib import Path
from functools import lru_cache
import numpy as np
from numpy.polynomial import Polynomial,Chebyshev,Legendre
from scipy.special import lpmv,gammaln
import center as m
from center import a,c,cap,old,NormalizedPoint,W,AZ,N
import readback as collar_readback

@lru_cache(None)
def polynomials(ell,p):
    t=Polynomial([0.,1.]);q=2*t*t-1
    f=[t**int(l)*Chebyshev.basis(k).convert(kind=Polynomial)(q) for l in ell for k in range(p)]
    return [[x.deriv(d) for x in f] for d in range(3)]

def poly_radial(ell,p,r,R):
    # Expand in powers of t independently of the differentiated product code.
    return np.array([[f(r/R)/R**d for f in fs]
        for d,fs in enumerate(polynomials(tuple(int(x) for x in ell),p))]).reshape(3,len(ell),p)

def poly_solid(l,k,X):
    a0=abs(k);x,y,z=X;rho2=x*x+y*y+z*z
    q=Legendre.basis(l).convert(kind=Polynomial).deriv(a0)
    v=0.
    for j,coef in enumerate(q.coef):
        if abs(coef)<1e-13:continue
        power=l-a0-j
        assert power>=0 and power%2==0
        v+=coef*z**j*rho2**(power//2)
    return (-1)**a0*(x+1j*np.sign(k)*y)**a0*v

def polynomial_checks():
    rng=np.random.default_rng(20261203);errors=[];radial=[]
    for l in range(9):
        for k in range(-l,l+1):
            for X in rng.uniform(-.6,.6,size=(5,3)):
                r=np.linalg.norm(X);phi=np.arctan2(X[1],X[0])
                ref=r**l*lpmv(abs(k),l,X[2]/r)*np.exp(1j*k*phi)
                val=poly_solid(l,k,X)
                errors.append(abs(val-ref)/max(1.,abs(ref)))
            assert (poly_solid(l,k,np.zeros(3))==0) if l else (poly_solid(l,k,np.zeros(3))==1)
        for r in (0.,.003,-.17,.43,.8):
            q=poly_radial([l],7,r,.8);v=m.radial([l],7,r,.8)
            radial.append(m.norm(v-q)/max(1.,m.norm(v)))
    return dict(solid_harmonic_samples=len(errors),max_scaled_solid_error=max(errors),radial_samples=len(radial),max_scaled_radial_error=max(radial))

def background_check(bg):
    pts=(0.,.5,.9,1.);base=np.array([bg.potentials(0.,mu) for mu in pts])
    rows=[]
    for r in (.08,.04,.02,.01,.005):
        v=np.array([bg.potentials(r/(1+r),mu) for mu in pts])
        rows.append(dict(r=r,radial_change=m.norm(v-base),radial_over_r2=m.norm(v-base)/r**2,
                    angular_contrast=m.norm(v[1:]-v[0])))
    return dict(center_angular_contrast=m.norm(base[1:]-base[0]),rows=rows)

def direct_core(cs,x,mms):
    st=cs["st"];nq=len(st["ang"][0])+5
    th,wg,_,P,Pt,Ptt=cap.angular(AZ,st["L"],nq)
    _,V,Vt,Vtt=c.fluid_angular(AZ,st["L"],th)
    cuts=[m.cut_at(st,t) for t in th]
    accum={k:[] for k in ("E","D","Z","Euler","metric")}
    for s in (.073,.233,.413,.697,.917):
        for j,t in enumerate(th):
            r=cuts[j]*s;h=min(c.STEP,r/12)
            pt=NormalizedPoint(st["maps"][0],np.array([r,t]),h)
            B,_=c.physical_basis(pt,r,t,P[j],Pt[j],Ptt[j],V[j],Vt[j],Vtt[j],(1.,0.,0.,0.,0.))
            jet=np.einsum("djp,jp->dj",poly_radial(cs["ell"],cs["p"],r,cs["R"]),x.reshape(cs["Q"],cs["p"]))
            data=np.einsum("dkij,dj->ki",B,jet)
            E,T,*_=cap.frame_jets(r,t)
            args=(None,np.linalg.inv(E),np.linalg.inv(T),True,False,True,None)
            y=a.eval_local(pt,data,*args);f=a.eval_local(pt,mms.data(pt,0),*args) if mms is not None else {k:np.zeros_like(v) for k,v in y.items()}
            for k in accum:
                accum[k].append(np.sqrt(wg[j]/5)*(y[k] if k=="metric" else y[k]-f[k]))
    return {k:m.norm(v) for k,v in accum.items()}

def check(packets,folder,output,pattern="BU?_L*_n*_p*.json"):
    rows=[];controls=polynomial_checks();backgrounds={}
    for p in sorted(folder.glob(pattern)):
        r=json.loads(p.read_text());name=r["packet"];L=r["L"];n=r["n"];p0=r["p"]
        bg=cap.load_packet(packets,name)
        backgrounds[name]=background_check(bg)
        # Read the actual exterior operators for boundary identity, not a
        # guessed physical continuation at infinity.
        ext=c.source_map(bg,name,L,folder.parent/"G23_tensor_cap/BU8_L8.json")
        st=a.state(bg,L,n,ext,max(20,2*L+8));st["cut_radius"]=r.get("cut_radius")
        c.chart_at=m.DEFAULT_CHART if st["cut_radius"] is None else m.spherical_chart(st["cut_radius"])
        cs=m.core_state(st,p0);mms=m.MMS(L)
        with np.load(p.with_suffix(".npz"),allow_pickle=False) as z:
            x,y=z["core"],z["collar_gap"]
            B=np.vstack([z["projected_value"],z["projected_radial"]]);G=z["collar_cut"]
            T=z["core_affine_map"];off=z["core_offset"]
            u=y[st["ids"][1][-1]]
            d=st["D"][1][-1]@y[st["ids"][1]]/c.DEPTH
            aa=ext["H"].conj().T@u
            direct=direct_core(cs,x,mms)
            e=max(abs(v-r["core_test"]["metric_norm" if k=="metric" else k])/max(1.,abs(v)) for k,v in direct.items())
            col=collar_readback.check(st,y,mms)
            e2=max(abs(v-r["collar_test"][k])/max(1.,abs(v)) for k,v in col.items())
            # Exact affine reconstruction and matching projected derivative.
            row=dict(file=p.name,core_check=direct,collar_check=col,core_scaled_difference=e,
                collar_scaled_difference=e2,map_error=m.norm(B@T-np.eye(len(B))),
                map_offset_error=m.norm(B@off),affine_reconstruction=m.norm(x-T@(G@y)-off),
                trace_match=m.norm(B@x-G@y),trace_file_error=m.norm(G@y-z["trace"]),
                dirichlet_map_error=m.norm(z["projected_value"]@z["core_dirichlet_map"]-np.eye(cs["Q"])),
                exterior_trace_error=m.norm(u-ext["H"]@aa),exterior_radial_error=m.norm(d-ext["TH"]@aa),
                core_radius_match=abs(float(z["R"])-cs["R"]))
            rows.append(row)
            print(p.name,{k:v for k,v in row.items() if not isinstance(v,dict)},flush=True)
    output.write_text(json.dumps(dict(polynomial_controls=controls,backgrounds=backgrounds,rows=rows),indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets",type=Path);p.add_argument("folder",type=Path);p.add_argument("output",type=Path)
    p.add_argument("--pattern",default="BU?_L*_n*_p*.json")
    q=p.parse_args();check(q.packets,q.folder,q.output,q.pattern)
