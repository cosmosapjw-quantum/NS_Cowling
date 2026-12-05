"""Frozen-geometry matter/radiation IMEX trajectory.
Radiation BE with full nonlinear Pauli scattering at coefficients evaluated
on the previous material state; matter receives the opposite integrated source.
No hydrostatic readjustment, no moving metric or radiation momentum feedback.
"""
import numpy as np,json,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import brentq
from compose_eos.rkte_nc_transport import solve,phase_density
from run_nc import coeff
from validation.rkte_internal13.transport_campaign import M

def rad_worker(a):
    A,V,al,E,w,j,chi,K,g,nmu,old,dt=a
    return solve(A,V,al,E,w,j,chi,K,g,nmu,'matched',tol=3e-13,old=old,dt=dt)

def evolve(N,steps,duration=.04):
    tag=f'N{N}_E3_A16_O20';z=np.load(tag+'.npz');q=np.load(tag+'_M4_matched.npz')
    r,A,V,al,E,w,n=[z[k] for k in ['r','A','V','alpha','E','w','n']]
    T=z['T'].copy();Y=np.stack([z['Ye'],z['Ymu']],1);f=q['f'].copy();nmu=f.shape[-1]
    D,U,K,g=[z[k] for k in ['D','U','K','g']]
    nb=4*np.pi*1e54*V*al**3*n;W=4*np.pi*1e54*V[:,None]*w[None,:]*phase_density(E)[None,:]
    en=np.array([M.matter(ni,ti,*yi)['e'] for ni,ti,yi in zip(n,T,Y)])
    def radN(f):return np.sum(W[None,:,:]*f.mean(-1),axis=(1,2))
    def radE(f):return float(np.sum(W[None,:,:]*f.mean(-1)*E[None,None,:]))
    def lepton(Y,f):
        nr=radN(f);return np.array([nb@Y[:,0]+nr[1]-nr[0],nb@Y[:,1]+nr[3]-nr[2]])
    er0=float((nb*al)@en);re0=radE(f);l0=lepton(Y,f)
    y0=Y.copy();T0=T.copy();e0=en.copy();f0=f.copy();escape_e=0.;escape_l=np.zeros(2);dt=duration/steps;out=[];states=[]
    thermal=np.array([e-M.matter(ni,.1,*yi)['e'] for e,ni,yi in zip(en,n,Y)])
    Escale=float((nb*al)@thermal);Lscale=float(np.max(abs(l0)))
    t0=time.perf_counter()
    with ProcessPoolExecutor(max_workers=8) as pool:
      for i in range(steps):
        if i:
            zz=list(pool.map(coeff,[(ni,ti,yi.sum(),yi[0],yi[1],ai,E,w,16,20) for ni,ti,yi,ai in zip(n,T,Y,al)]))
            D,U,K,g=[np.array([v[k] for v in zz]) for k in range(4)]
        jj=D[:,:,:,0]+U[:,:,:,0];xx=D[:,:,:,1]+U[:,:,:,1]
        out0=list(pool.map(rad_worker,[(A,V,al,E,w,jj[:,:,sp],xx[:,:,sp],K,g,nmu,f[sp],dt) for sp in range(4)]))
        fn=np.array([v[0] for v in out0]);F=np.array([v[1] for v in out0]);cc=np.array([v[2] for v in out0]);sc=np.array([v[3] for v in out0])
        lum=float(np.sum(F*E[None,:]));num=F.sum(1);dE=-np.sum((cc+sc)*E[None,None,:],axis=(0,2))/(al*nb)
        dY=np.stack([cc[0].sum(1)-cc[1].sum(1),cc[2].sum(1)-cc[3].sum(1)],1)/nb[:,None]
        ee=en+dt*dE;yy=Y+dt*dY
        if np.any(yy<=0) or np.any(yy.sum(1)>=.13):raise ValueError("material composition left domain")
        tt=[];echeck=[]
        for ni,ei,yi in zip(n,ee,yy):
            t=brentq(lambda t:M.matter(ni,t,*yi)['e']-ei,.1,4.95,xtol=2e-11)
            tt.append(t);echeck.append(M.matter(ni,t,*yi)['e'])
        T=np.array(tt);Y=yy;en=np.array(echeck);f=fn
        escape_e+=dt*lum;escape_l+=dt*np.array([num[1]-num[0],num[3]-num[2]])
        # cancellation-safe budgets relative to increments, not rest-mass totals.
        mat=float((nb*al)@(en-e0));rad=float(np.sum(W[None,:,:]*(f-f0).mean(-1)*E[None,None,:]))
        lepm=np.array([nb@(Y[:,j]-y0[:,j]) for j in range(2)]);dNr=np.sum(W[None,:,:]*(f-f0).mean(-1),axis=(1,2))
        lepR=np.array([dNr[1]-dNr[0],dNr[3]-dNr[2]]);lr=lepm+lepR+escape_l
        rec=dict(t=(i+1)*dt,lum=lum,escape_E=escape_e,material_E_change=mat,rad_E_change=rad,energy_res=mat+rad+escape_e,relative_budget=float(abs(mat+rad+escape_e)/max(abs(mat),abs(rad),escape_e,1.)),lepton_res=lr.tolist(),lepton_scale_rel=float(np.linalg.norm(lr)/max(np.linalg.norm(lepm),np.linalg.norm(lepR),np.linalg.norm(escape_l),1.)),max_T_change=float(max(abs(T-T0))),center_T=float(T[0]),outer_T=float(T[-1]),max_Y_change=np.max(abs(Y-y0),0).tolist(),max_mat_inverse=float(max(abs(en-ee))),max_rad_balance=max(v[-1]['energy_balance_relative'] for v in out0),max_abs_dE=float(max(abs(dE))),min_dE=float(min(dE)),max_dE=float(max(dE)))
        out.append(rec);states.append(np.column_stack([r,n,T,Y,en,dE,dY]));print('STEP',N,steps,json.dumps(rec),flush=True)
        name=f'transient_N{N}_K{steps}';Path(name+'.json').write_text(json.dumps(out,indent=2));np.savez_compressed(name+'.npz',r=r,T0=T0,Y0=y0,e0=e0,thermal=thermal,states=np.array(states),f_final=f,flux=F,f_initial=f0)
    return out
if __name__=='__main__':
    import sys
    N,K=int(sys.argv[1]),int(sys.argv[2]);duration=float(sys.argv[3]) if len(sys.argv)>3 else .04
    evolve(N,K,duration)
