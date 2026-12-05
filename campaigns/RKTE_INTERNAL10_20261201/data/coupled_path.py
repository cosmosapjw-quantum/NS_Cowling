"""Finite-time quasi-static cooling on a conserved baryon coordinate.
Only homogeneous core source on n>=0.20; taper to full strength at 0.25.
No thermal conduction, opacity, crust sources, or dynamical radial inertia.
"""
import numpy as np,json,math,time,sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from scipy.interpolate import PchipInterpolator,RegularGridInterpolator
from scipy.optimize import root_scalar
from scipy.integrate import simpson
try:
 from compose_eos.rkte_lagrangian_star import star,CONV,MSKM,MN,C
 from compose_eos.rkte_helmholtz import HelmholtzEOS
except ImportError:
 from rkte_lagrangian_star import star,CONV,MSKM,MN,C
 from rkte_helmholtz import HelmholtzEOS
from compose_eos.rkte_urca_full import rates, G as GF,GA,HB,HC
from compose_eos.rkte_urca_shell import mu_net,MREF
from validation.rkte_internal08.sfho_isochore import muf,lepton
MP=938.27201;I0=11513*np.pi**8/60480
RAW=np.load('sfho_slices.npy');ROWS=json.load(open('beta_slices.json'))
EOS=HelmholtzEOS(ROWS,RAW,degree=9)
v=np.load('micro_slice.npy');t=np.unique(v[:,0]);n=np.unique(v[:,1]);y=np.unique(v[:,2]);v=v[np.lexsort((v[:,2],v[:,1],v[:,0]))]
MI=RegularGridInterpolator((t,np.log(n),y),v[:,3:].reshape(len(t),len(n),len(y),2))
TARGET=2.1;A=TARGET*MSKM
def src(job):
 n,T,Y,aff,order,cut=job
 m=np.r_[MI([T,np.log(n),Y]).ravel(),1e-12]
 pf=HC*np.cbrt(3*np.pi**2*n*np.array([1-Y,Y,Y]));ef=np.hypot(pf,m)
 mus=np.array([muf(n*(1-Y),m[0],T),muf(n*Y,m[1],T),lepton(n,Y,T)[0]])
 eta=aff/T;d,c,q=rates(T,m,mus,eta,order=order,cutoff=cut)
 th=1 if pf[0]>=pf[1]+pf[2] else max(0,1-3*(pf[1]+pf[2]-pf[0])**2/(8*pf[1]*pf[2]))
 mpi=139.57039
 pref=21/(16*np.pi**9)*GF*GA**2*(ef[0]**3*ef[1]/mpi**4)*pf[0]**4*pf[1]/(pf[0]**2+mpi**2)**2*T**7*th/(HC**3*HB)
 x=eta/np.pi
 gm=pref*MREF*mu_net(eta)
 qm=pref*T*I0*(1+(22020*x*x+5670*x**4+420*x**6+9*x**8)/11513)
 return np.array([d,c,q,gm,qm])
def shoot(s,Y,nc,x,refine=False):
    sf=PchipInterpolator(x,s);yf=PchipInterpolator(x,Y)
    sf0=lambda a:float(sf(np.clip(a/A,0,1)));yf0=lambda a:float(yf(np.clip(a/A,0,1)))
    kw=dict(rtol=5e-10 if refine else 3e-9,max_step=.12 if refine else .22)
    def evaluate(n):
        if not .3<n<.9:raise ValueError(('shoot branch',n))
        return star(EOS,n,sf0,yf0,nprofile=257,**kw)
    hist=[];target_tol=5e-9
    for k in range(9):
        zz=evaluate(nc);err=zz['Mb']-TARGET;hist.append((nc,err,zz))
        if abs(err)<=target_tol:
            zz['shoot_count']=len(hist);return zz
        if len(hist)==1:
            # derivative estimate from preceding Internal09 branch is a proposal only.
            slope=2.4
        else:
            n0,e0,_=hist[-2]
            slope=(err-e0)/(nc-n0) if nc!=n0 else 2.4
            if not .1<slope<20.:slope=2.4
        nc-=float(np.clip(err/slope,-.003,.003))
    best=min(hist,key=lambda v:abs(v[1]))
    if abs(best[1])>2e-8:raise ValueError(('mass shooting residual',[(x,e) for x,e,_ in hist]))
    zz=best[2];zz['shoot_count']=len(hist);return zz

def source(z,x,order,pool,save=False):
    # Interpolate profile on normalized baryon labels. Outer source exactly zero.
    pr=z['profile'];a=pr[:,0]/pr[-1,0];p=np.column_stack([PchipInterpolator(a,pr[:,j])(x) for j in range(1,pr.shape[1])])
    r,m,n,T,Y,s,mu,nu,P,e=p.T
    u=np.clip((n-.20)/.05,0,1);gate=u*u*(3-2*u)
    ids=np.where(gate>0)[0]
    jobs=[(float(n[j]),float(T[j]),float(Y[j]),float(-mu[j]),order,48) for j in ids]
    ar=np.array(list(pool.map(src,jobs)))
    dY=np.zeros(len(x));ds=np.zeros(len(x));Qp=np.zeros(len(x))
    q=(ar[:,2]+ar[:,4])/n[ids]*gate[ids];g=(ar[:,0]-ar[:,1]+ar[:,3])/n[ids]*gate[ids]
    lapse=np.exp(nu[ids]);dY[ids]=lapse*g;ds[ids]=(-mu[ids]*dY[ids]-lapse*q)/T[ids];Qp[ids]=q
    # Use interpolated source directions to compute global redshift luminosity and independently first-law directional work.
    f=PchipInterpolator(x,ds);h=PchipInterpolator(x,dY);qf=PchipInterpolator(x,Qp)
    aa=pr[:,0]/A;lum=simpson(np.exp(2*pr[:,8])*qf(np.clip(aa,0,1)),x=pr[:,0])/(MN*MSKM)
    first=simpson(np.exp(pr[:,8])*(pr[:,4]*f(np.clip(aa,0,1))+pr[:,7]*h(np.clip(aa,0,1))),x=pr[:,0])/(MN*MSKM)
    diag=dict(lum=float(lum),first=float(first),maxds=float(max(abs(ds))),maxdY=float(max(abs(dY))),source_points=len(ids))
    return np.r_[ds,dY],diag,(p,ids,ar)
def run(N,steps,order,pool,pert=0.,duration=.04,refine=False):
    old=np.load('reaction_source.npz')['profile'];u=old[:,0]/old[-1,0]
    x=np.unique(np.r_[np.linspace(0,.92,N),u[u>.92]])
    grid_N=N;N=len(x)
    s=PchipInterpolator(u,old[:,6])(x);Y=PchipInterpolator(u,old[:,5])(x)
    # one specified composition tangent: central Y shift with zero surface value.
    Y=Y+pert*(1-x)**2
    state=np.r_[s,Y];nc=.692;h=duration/steps;loss=0.;rec=[];profiles=[];states=[]
    z=shoot(state[:N],state[N:],nc,x,refine=refine);nc=z['nc'];m0=z['M']
    tag=f'N{grid_N}_K{steps}_O{order}_P{pert:+g}'
    for k in range(steps+1):
        v,d,aux=source(z,x,order,pool);rec.append(dict(t=k*h,M=z['M'],R=z['R'],Mb=z['Mb'],nc=z['nc'],loss=loss,energy_res=z['M']-m0+loss,**d));profiles.append(z['profile']);states.append(state.copy())
        print('PATH',grid_N,steps,order,pert,json.dumps(rec[-1]),flush=True)
        np.savez_compressed(tag+'.npz',x=x,states=states,profiles=profiles)
        Path(tag+'.json').write_text(json.dumps(rec,indent=2))
        if k==steps:break
        mid=state+.5*h*v;zm=shoot(mid[:N],mid[N:],nc,x,refine=refine)
        vm,dm,_=source(zm,x,order,pool);state+=h*vm;loss+=h*dm['lum']
        if min(state[:N])<0:raise ValueError('negative entropy')
        z=shoot(state[:N],state[N:],zm['nc'],x,refine=refine);nc=z['nc']
    tag=f'N{grid_N}_K{steps}_O{order}_P{pert:+g}'
    np.savez_compressed(tag+'.npz',x=x,states=states,profiles=profiles)
    Path(tag+'.json').write_text(json.dumps(rec,indent=2));return rec
def main():
    with ProcessPoolExecutor(max_workers=8) as pool:
        # bounded, one physical path; check time and shell refinements separately.
        for N,K,O,p,ref in [(17,2,4,0.,False),(17,4,4,0.,False),(33,4,4,0.,False),(17,4,4,1e-4,False),(17,4,4,-1e-4,False)]:
            run(N,K,O,pool,p,refine=ref)
if __name__=='__main__':main()
