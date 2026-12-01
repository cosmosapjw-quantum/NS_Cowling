"""Bounded stationary radiation campaign on Internal13's npemu_129 snapshot.
Matter fixed, vacuum at n=0.22; no crust opacities, pairs or dynamic metric.
All luminosities at infinity in particles/s or MeV/s.
"""
import numpy as np,json,time,os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from scipy.special import expit
from scipy.integrate import quad
from compose_eos.rkte_nc_transport import *
from compose_eos.rkte_spectral_urca import spectral,nodes
from compose_eos.rkte_urca_shell import f5
from validation.rkte_internal13.transport_campaign import core_interp,state,MI,MSKM
MMU=105.6583755

def coeff(a):
    n,T,Yp,Ye,Ymu,alpha,E,w,ang,order=a;El=E/alpha;wl=w/alpha
    ls=state(n,T,Ye,Ymu,True);D=[];U=[];rat=[];norm=[]
    masses=MI([T,np.log(n),Yp]).ravel()
    for l,(m,mu,aff) in enumerate(ls):
      Yl=[Ye,Ymu][l];ml=[1e-12,MMU][l]
      for sg in [1,-1]:
        D.append([spectral(T,m,mu,aff,e,sg,4,48.)[:2] for e in El])
        j,chi,pref,ratio=mu_spectrum(n,T,Yp,Yl,masses,ml,aff,El,sg)
        U.append(np.stack([j,chi],axis=1));rat.append(ratio)
        norm.append([float(np.dot(wl,phase_density(El)*j)),float(pref*(1+ratio)*quad(lambda z:z*z*f5(z-sg*aff/T),0,100)[0])])
    K,g,db=nc_kernel(n,Yp,T,masses,El,wl,angle_order=ang,response_order=order)
    f=.6*expit(-El/T)+.03*np.exp(-El/(3*T));p=pair_entropy(K,wl*phase_density(El),El,T,f)
    eq=expit(-El/T);gain=K.T*(wl*El**2)[None,:]/(wl*El**2)[:,None]
    q=scatter(eq,K,gain);eqrel=float(max(abs(q))/max(np.max(K),1e-300))
    return np.array(D).transpose(1,0,2),np.array(U).transpose(1,0,2),K,g,dict(db=db,eq=eqrel,pair=p,ratio=rat,mu_norm=norm)

def build(N,EO,ang=16,order=20):
    tag=f'N{N}_E{EO}_A{ang}_O{order}'
    path=Path(tag+'.npz')
    if path.exists():return tag
    rc,it,calc=core_interp('npemu_129')
    u=np.linspace(0,1,N+1);edges=rc*(1-(1-u)**2)
    r=(edges[:-1]+edges[1:])/2
    mass,n,nu,p,T,Yp,Ye,Ymu=calc(r);alpha=np.exp(nu)
    B=1-2*mass*MSKM/r
    a=edges**2*np.exp(-2*it(edges)[:,2])
    rg,wg=gauss(6);rr=(edges[:-1,None]+edges[1:,None])/2+np.diff(edges)[:,None]/2*rg
    met=it(rr);v=np.sum(wg*rr**2*np.exp(-3*met[:,:,2])/np.sqrt(1-2*met[:,:,0]*MSKM/rr),axis=1)*np.diff(edges)/2
    tr=float(max(T*alpha));E,w=nodes(np.array([0.,.5,1.,2.,3.,4.,6.,8.,12.,16.,24.,32.,40.])*tr,EO)
    start=time.perf_counter()
    with ProcessPoolExecutor(max_workers=8) as pool:
      zz=list(pool.map(coeff,[(ni,ti,yp,ye,ym,al,E,w,ang,order) for ni,ti,yp,ye,ym,al in zip(n,T,Yp,Ye,Ymu,alpha)]))
    D,U,K,g=[np.array([z[i] for z in zz]) for i in range(4)]
    audit=[z[4] for z in zz];p=[z['pair'] for z in audit]
    info=dict(N=N,EO=EO,angle_order=ang,response_order=order,groups=len(E),rc=float(rc),db_max=max(z['db'] for z in audit),eq_max=max(z['eq'] for z in audit),g_range=[float(g.min()),float(g.max())],entropy_min=min(z['entropy'] for z in p),entropy_rel=max(abs(z['entropy']-z['pair_entropy'])/max(abs(z['entropy']),1e-300) for z in p),mu_norm_rel=max(abs(x/y-1) for a in audit for x,y in a['mu_norm'] if y>1e-200),proton_ratio_range=[min(min(z['ratio']) for z in audit),max(max(z['ratio']) for z in audit)],runtime=time.perf_counter()-start)
    np.savez_compressed(path,r=r,edges=edges,A=a,V=v,alpha=alpha,E=E,w=w,D=D,U=U,K=K,g=g,n=n,T=T,Yp=Yp,Ye=Ye,Ymu=Ymu)
    Path(tag+'_audit.json').write_text(json.dumps(info,indent=2));print('COEFF',tag,json.dumps(info),flush=True);return tag
def species(args):
    tag,nmu,case,sp=args
    z=np.load(tag+'.npz');A,V,al,E,w,D,U,K,g=[z[k] for k in ['A','V','alpha','E','w','D','U','K','g']]
    j=D[:,:,sp,0];chi=D[:,:,sp,1]
    if case!='DU':
        j=j+U[:,:,sp,0];chi=chi+U[:,:,sp,1]
    if case not in ['iso','matched']:K=np.zeros_like(K);g=np.zeros_like(g)
    mode='matched' if case=='matched' else 'iso'
    start=time.perf_counter()
    f,F,cc,sc,o=solve(A,V,al,E,w,j,chi,K,g,nmu,mode,tol=3e-13)
    wphase=w*phase_density(E);weight=4*np.pi*1e54*V[:,None]*al[:,None]*wphase[None,:]
    mean=f.mean(2)
    ccdu=weight*(D[:,:,sp,0]*(1-mean)-D[:,:,sp,1]*mean)
    ccmu=weight*(U[:,:,sp,0]*(1-mean)-U[:,:,sp,1]*mean) if case!='DU' else np.zeros_like(ccdu)
    o.update(species=sp,du_energy=float(np.sum(ccdu*E)),mu_energy=float(np.sum(ccmu*E)),du_number=float(ccdu.sum()),mu_number=float(ccmu.sum()),seconds=time.perf_counter()-start)
    return f,F,ccdu,ccmu,sc,o
def run(tag,nmu,case):
    name=f'{tag}_M{nmu}_{case}';start=time.perf_counter()
    with ProcessPoolExecutor(max_workers=4) as pool: zz=list(pool.map(species,[(tag,nmu,case,i) for i in range(4)]))
    F=np.array([z[1] for z in zz]);cc=np.array([z[2]+z[3] for z in zz]);sc=np.array([z[4] for z in zz])
    energy=[z[-1]['energy'] for z in zz];number=[z[-1]['number'] for z in zz]
    q=json.load(open(tag+'_audit.json'))
    out=dict(tag=tag,nmu=nmu,case=case,N=q['N'],EO=q['EO'],groups=q['groups'],energy=energy,number=number,total_energy=float(sum(energy)),net_matter_Ye_number=float(number[0]-number[1]),net_matter_Ymu_number=float(number[2]-number[3]),species=[z[-1] for z in zz],seconds=time.perf_counter()-start)
    np.savez_compressed(name+'.npz',f=np.array([z[0] for z in zz]),F=F,cc=cc,ccdu=np.array([z[2] for z in zz]),ccmu=np.array([z[3] for z in zz]),sc=sc)
    Path(name+'.json').write_text(json.dumps(out,indent=2));print('RUN',name,json.dumps({k:v for k,v in out.items() if k!='species'}),flush=True);print('RES',[(z['iterations'],z['residual'],z['energy_balance_relative'],z['nc_shell_number_relative']) for z in out['species']],flush=True);return out

def main():
    out=[]
    tag=build(16,3)
    for case in ['DU','DU_MU','iso','matched']:
        out.append(run(tag,4,case));Path('campaign.json').write_text(json.dumps(out,indent=2))
    tag=build(32,3)
    for case in ['DU_MU','iso','matched']:
        out.append(run(tag,4,case));Path('campaign.json').write_text(json.dumps(out,indent=2))
    # one independent angular and energy refinement of the matched closure
    for N,EO,M in [(32,3,8),(32,4,4),(64,3,4)]:
        tag=build(N,EO)
        out.append(run(tag,M,'matched'));Path('campaign.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
