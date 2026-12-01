"""Replay on exact Internal14 coefficients; outputs in current data dir."""
import json,time,os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from numpy.polynomial.legendre import legval,legint
from compose_eos.rkte_nc_angular import *
from compose_eos.rkte_nc_transport import solve,angular_matrix
from compose_eos.rkte_spectral_urca import phase_density
def job(a):return differential(*a)
def prepare(N,aq=16):
    name=f'N{N}_E3_A16_O20.npz';d=np.load(name)
    cache=Path(f'angular_N{N}_A{aq}.npz')
    if cache.exists():return d,np.load(cache)
    v=np.load('micro_slice.npy');tt=np.unique(v[:,0]);nn=np.unique(v[:,1]);yy=np.unique(v[:,2]);v=v[np.lexsort((v[:,2],v[:,1],v[:,0]))]
    MI=RegularGridInterpolator((tt,np.log(nn),yy),v[:,3:].reshape(len(tt),len(nn),len(yy),2))
    args=[(n,y,T,MI([T,np.log(n),y]).ravel(),d['E']/al,d['w']/al,aq,20) for n,y,T,al in zip(d['n'],d['Yp'],d['T'],d['alpha'])]
    with ProcessPoolExecutor(max_workers=4) as pool:z=list(pool.map(job,args))
    c=z[0][0];Kc=np.stack([a[1] for a in z]);db=np.array([a[2] for a in z])
    np.savez_compressed(cache,c=c,Kc=Kc,db=db)
    return d,np.load(cache)
def run(N,M,aq=16,pq=96):
    d,k=prepare(N,aq);c,Kc=k['c'],k['Kc'];P,rep=rotation_projection(c,M,pq)
    P2,rep2=rotation_projection(c,M,pq*2)
    # Use refined angular-bin quadrature in the solver.
    BB=[blocks(a,P2) for a in Kc]
    K=Kc.sum(-1);g=multipoles(c,Kc,1)[1]
    err=np.max(abs(K-d['K']))/np.max(d['K'])
    rowerr=max(np.max(abs(B.reshape(len(d['E']),M,len(d['E']),M).sum(-1)-a[:,None,:]))/np.max(a) for B,a in zip(BB,K))
    moment=multipoles(c,Kc,6);m=(np.arange(M)+.5)*2/M-1
    # cell mean first moment differs by finite-bin projection; measure, do not enforce.
    err1=float(np.max(abs(P2@m-c[:,None]*m[None,:])))
    moments=[]
    for l in range(1,min(M,7)):
        edges=np.linspace(-1,1,M+1);z=np.diff(legval(edges,legint([0]*l+[1])))*M/2;den=z@z
        if den>1e-12:moments.append([l,float(np.max(abs(np.einsum('i,qij,j->q',z,P2,z)/den-legval(c,[0]*l+[1]))))])
    E,w=d['E'],d['w'];A,V,alpha=d['A'],d['V'],d['alpha']
    fs=[];fluxes=[];forces=[];reports=[]
    for sp in range(4):
        j=d['D'][:,:,sp,0]+d['U'][:,:,sp,0];chi=d['D'][:,:,sp,1]+d['U'][:,:,sp,1]
        f,F,cc,sc,o=solve(A,V,alpha,E,w,j,chi,K,g,M,tol=3e-13,angular_blocks=BB)
        fs.append(f);fluxes.append(F);reports.append(o)
        forces.append([source_moments(a,b,c,x,E,w,al) for a,b,c,x,al in zip(f,BB,j,chi,alpha)])
    fs=np.array(fs);fluxes=np.array(fluxes);forces=np.array(forces)
    oldname=Path(f'N{N}_E3_A16_O20_M{M}_matched.npz');old=None
    if oldname.exists():
        old=np.load(oldname);oldforces=[]
        for sp in range(4):
            j=d['D'][:,:,sp,0]+d['U'][:,:,sp,0];chi=d['D'][:,:,sp,1]+d['U'][:,:,sp,1]
            oldforces.append([source_moments(a,angular_matrix(b,g0,M,'matched'),c,x,E,w,al) for a,b,g0,c,x,al in zip(old['f'][sp],d['K'],d['g'],j,chi,alpha)])
        oldforces=np.array(oldforces);oldL=float(np.sum(old['F']*E));L=float(np.sum(fluxes*E))
        oldsum=oldforces.sum(0);newsum=forces.sum(0);vol=V*alpha**3;norm=np.sum(vol*abs(oldsum[:,1]))
        comp=dict(old_L=oldL,L_delta_rel=L/oldL-1,force_L1_rel=float(np.sum(vol*abs(newsum[:,1]-oldsum[:,1]))/max(norm,1e-300)),nc_force_L1_rel=float(np.sum(vol*abs(newsum[:,2]-oldsum[:,2]))/max(np.sum(vol*abs(oldsum[:,2])),1e-300)))
    else:oldforces=np.zeros_like(forces);comp={}
    out=dict(N=N,M=M,aq=aq,pq=pq*2,raw_db=float(k['db'].max()),projection_repair=float(rep2.max()),projection_refinement=float(np.max(np.sum(abs(P2-P),axis=-1))),K_baseline_error=float(err),K_row_error=float(rowerr),first_moment_max_error=err1,multipole_projection_errors=moments,total_L=float(np.sum(fluxes*E)),max_energy_balance=max(o['energy_balance_relative'] for o in reports),max_NC_number_balance=max(o['nc_shell_number_relative'] for o in reports),min_f=float(fs.min()),max_f=float(fs.max()),compare=comp)
    # weighted low multipole error using equilibrium flux; not dominated by tiny rates.
    W=w*phase_density(E);eql=expit(-E[None,:]/alpha[:,None]/d['T'][:,None])
    H=W[None,:,None]*eql[:,:,None]*(1-eql[:,None,:])*K
    out['weighted_P2_gap']=float(np.sum(H*abs(moment[2]-abs(g)))/H.sum())
    out['weighted_P3_gap']=float(np.sum(H*abs(moment[3]-g))/H.sum())
    label=f'N{N}_M{M}_A{aq}'
    np.savez_compressed(label+'.npz',r=d['r'],E=E,flux=fluxes,f=fs,forces=forces,oldforces=oldforces,moment=moment,g=g,K=K,P=P2,c=c)
    Path(label+'.json').write_text(json.dumps(out,indent=2));print(json.dumps(out),flush=True)
    return out
if __name__=='__main__':
    import sys
    cases=[tuple(map(int,s.split(','))) for s in sys.argv[1:]] or [(16,4,16),(32,4,16),(32,8,16)]
    for a in cases:run(*a)
