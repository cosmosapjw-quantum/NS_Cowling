"""Build actual source Jacobian and conservative radial blocks on saved trajectories.
Source in proper time, s/Y per baryon, density derivative in log n.
No heat or neutrino transport; absorption diagnostics separate.
"""
import numpy as np,json,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from scipy.interpolate import PchipInterpolator
from scipy.linalg import eigh
from compose_eos.rkte_helmholtz_fast import FastHelmholtzEOS
from compose_eos.rkte_lagrangian_star import CONV,MN,MSKM
from validation.rkte_internal10.coupled_path import src
from compose_eos.rkte_transported_radial import *
E=FastHelmholtzEOS(json.load(open('beta_slices.json')),np.load('sfho_slices.npy'),degree=9)
def proper(n,s,Y,order):
    if n<=.20:return np.zeros(2)
    e,p,T,mu,_=E.scalar(n,s,Y);z=src((n,T,Y,-mu,order,48 if order<=4 else 64))
    gate=np.clip((n-.20)/.05,0,1);gate=gate**2*(3-2*gate)
    g=(z[0]-z[1]+z[3])/n*gate;Q=(z[2]+z[4])/n*gate
    return np.array([(-mu*g-Q)/T,g])
def job(a):
    n,s,Y,order,scale=a;v=np.array([np.log(n),s,Y]);h=scale*np.array([2e-4,2e-5,2e-6])
    def f(z):return proper(np.exp(z[0]),z[1],z[2],order)
    F=f(v);J=np.stack([(f(v+np.eye(3)[i]*h[i])-f(v-np.eye(3)[i]*h[i]))/(2*h[i]) for i in range(3)],1)
    return np.r_[F,J.ravel()]
def source_table(bg,pool,N=33,order=4):
    x=np.unique(np.r_[np.linspace(0,.94,N),.96,1.])
    rr=np.clip(bg['inverse'](x),1.01e-5,bg['R']*(1-1e-7));b=bg['eval'](rr)
    a=np.array(list(pool.map(job,[(n,s,y,order,1.) for n,s,y in zip(b['n'],b['s'],b['Y'])])))
    return x,a,b
def project(b,x,tab):
    B=b['b'];r=B['r'];a=PchipInterpolator(x,tab,axis=0)(B['a'])
    F=a[:,:2];J=a[:,2:].reshape(len(r),2,3);l=np.exp(B['nu'])
    # independent local thermodynamic terms and perturbation of lapse from metric constraints
    Jq=l[:,None,None]*(J[:,:,0,None]*b['D'][:,None,:]+F[:,:,None]*b['V'][:,None,:])
    Ju=l[:,None,None]*(np.einsum('qij,qjk->qik',J[:,:,1:],b['ufield'])+J[:,:,0,None]*b['Du'][:,None,:]+F[:,:,None]*b['Vu'][:,None,:])
    Jq0=l[:,None,None]*J[:,:,0,None]*b['D'][:,None,:]
    Ju0=l[:,None,None]*np.einsum('qij,qjk->qik',J[:,:,1:],b['ufield'])
    H=b['H'];w=b['measure'];mass=b['A']
    def proj(z):return np.concatenate([np.linalg.solve(mass,H.T@(w[:,None]*z[:,j,:])) for j in range(2)],axis=0)
    return proj(Jq),proj(Ju),proj(Jq0),proj(Ju0)
def main():
    f=np.load('path17.npz');ts=np.array([r['t'] for r in json.load(open('path17.json'))]);x=f['x'];knots_list=[np.unique(np.r_[np.linspace(0,.94,N),.97,.99,1.]) for N in [17,33]]
    bgs=[];t=time.perf_counter()
    for p,u in zip(f['profiles'],f['states']):
        s,Y=np.split(u,2);bgs.append(background(E,float(p[0,3]),x,s,Y))
    print('BACKGROUNDS',[(b['M'],b['R'],b['Mb']) for b in bgs],flush=True)
    tables=[];audit=[]
    with ProcessPoolExecutor(max_workers=8) as pool:
        for i,bg in enumerate(bgs):
            a,v,b=source_table(bg,pool,33,4);tables.append((a,v));print('SOURCE',i,len(a),time.perf_counter()-t,flush=True)
            if i in [0,8]:
                ids=np.flatnonzero(b['n']>.24)[::7]
                args=[(b['n'][j],b['s'][j],b['Y'][j],8,.5) for j in ids]
                zz=np.array(list(pool.map(job,args)))
                for j,z in zip(ids,zz):
                    # derivative scale is chosen in physical units; report componentwise errors and norms.
                    diff=z-v[j];audit.append(dict(t=float(ts[i]),x=float(a[j]),n=float(b['n'][j]),T=float(b['T'][j]),coarse=v[j].tolist(),fine=z.tolist(),rel=float(np.linalg.norm(diff)/max(np.linalg.norm(z),1e-30))))
    np.savez_compressed('source_tables.npz',times=ts,x=tables[0][0],tables=np.array([v for a,v in tables]))
    # static eigenmode reference with three distinct FE meshes
    fem=[]
    for i in [0,4,8]:
        for N in [96,192,384]:
            f=frozen_fem(E,bgs[i],N);fem.append(dict(t=float(ts[i]),N=N,f=f.tolist()));print('FEM',ts[i],N,f,flush=True)
    configs=[]
    for N,k,knots in [(192,12,knots_list[0]),(384,18,knots_list[1])]:
        Bs=[];freq=[];defect=[]
        for i,bg in enumerate(bgs):
            b=blocks(E,bg,bgs[0],N,k,knots);D,L,D0,L0=project(b,*tables[i])
            if i==0:
                vals,V=eigh(b['K'],b['M']);sel= min(6,k);V=V[:,:sel]
            mm=V.T@b['M']@V;kk=V.T@b['K']@V;cc=V.T@b['C'];cp=V.T@b['Cp'];dd=D@V;dd0=D0@V
            ff=CK*np.sqrt(eigh(kk,mm,eigvals_only=True))/(2*np.pi);freq.append(ff.tolist())
            # instantaneous relaxed response of the specific original initial Y perturbation
            hu=(1-knots)**2;u=np.r_[np.zeros(len(knots)),hu];q=-np.linalg.solve(kk,cc@u);qp=-np.linalg.solve(kk,cp@u)
            qnorm=float(np.sqrt(q@mm@q));p_norm=float(np.sqrt((q-qp)@mm@(q-qp)))/max(qnorm,1e-300)
            qf=b['U']@V@q
            # compare projection to actual plus/minus hydrostatic readback at t=0 (near surface not authoritative)
            if i==0:
                pr1=np.load('pathhalfplus.npz')['profiles'][0];pr2=np.load('pathhalfminus.npz')['profiles'][0]
                dp=(PchipInterpolator(pr1[:,0]/pr1[-1,0],pr1[:,1])(b['b']['a'])-PchipInterpolator(pr2[:,0]/pr2[-1,0],pr2[:,1])(b['b']['a']))/1e-4
                W=b['w']*b['b']['W']*(b['b']['r']**2*np.exp(-b['b']['nu']))**2*4*np.pi
                U=b['U']@V;refq=np.linalg.solve(mm,U.T@(W*dp));err=float(np.sqrt(np.sum(W*(qf-dp)**2)/np.sum(W*dp**2)))
                err_proj=float(np.linalg.norm(q-refq)/np.linalg.norm(refq))
                defect.append(dict(q=q.tolist(),refq=refq.tolist(),relative_field=err,relative_projection=err_proj,pressure_only_relative=p_norm, surface_pred=float(np.array([legval(1.,np.eye(k)[j]) for j in range(k)])@V@q)))
            Bs.append((mm,kk,cc,cp,dd,L,dd0,L0))
            print('BLOCKS',N,i,'freq',ff[:3],flush=True)
        tag=f'N{N}_K{k}_U{len(knots)}'
        arr=dict(times=ts,knots=knots,V=V)
        for j,name in enumerate(['M','K','C','Cp','D','L','D0','L0']):arr[name]=np.array([z[j] for z in Bs])
        np.savez_compressed(tag+'.npz',**arr)
        configs.append(dict(tag=tag,freq=freq,hydro_check=defect))
    out=dict(fem=fem,configs=configs,source_audit=audit,backgrounds=[{k:b[k] for k in ['M','R','Mb']} for b in bgs],runtime=time.perf_counter()-t)
    Path('blocks_results.json').write_text(json.dumps(out,indent=2));print('DONE',json.dumps(out),flush=True)
if __name__=='__main__':main()
