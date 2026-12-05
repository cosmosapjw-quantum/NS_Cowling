import json,numpy as np,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from scipy.special import expit
from compose_eos.rkte_moving_cell import *
from compose_eos.rkte_radiation_force import angular_kernel,boost,polar
from compose_eos.rkte_spectral_urca import spectral,nodes,phase_density
from compose_eos.rkte_nc_transport import mu_spectrum
from validation.rkte_internal13.transport_campaign import M,MI,state
def rates_for(a):
 n,T,Ye,Ymu,beta,E,w,na,sp=a;mu=np.tile(polar(na),len(E));en=np.repeat(E,na);ec,_,D=boost(en,mu,beta)
 ls=state(n,T,Ye,Ymu,True);m,chem,aff=ls[sp//2];sg=1 if sp%2==0 else -1
 du=np.array([spectral(T,m,chem,aff,e,sg,4,48.)[:2] for e in ec])
 ms=MI([T,np.log(n),Ye+Ymu]).ravel()
 j,c,*_=mu_spectrum(n,T,Ye+Ymu,[Ye,Ymu][sp//2],ms,m[-1],aff,ec,sg)
 a= D[:,None]*(du+np.stack([j,c],1))
 return a[:,0],a[:,1],ec
def main():
 z=np.load('N32_E3_A16_O20.npz');out=[]
 for i,Ks in [(0,4),(0,8),(16,4)]:
    n=float(z['n'][i]);a=M.isentrope(n,.08,True);T=a['T'];Y=np.array([a['Ye'],a['Ymu']]);beta=.08
    E,w=nodes(np.array([0.,.5,1.,2.,3.,4.,6.,8.,12.,16.,24.,32.,40.])*T,1);na=4
    en=np.repeat(E,na);p=en*np.tile(polar(na),len(E));W=np.repeat(w*phase_density(E)/na,na)
    f=np.tile(.65*expit(-en/T),(4,1))
    D,Em,Sm,Q=primitives_to_conserved(M,n,T,Y,beta);Em0=Em;Sm0=Sm;Q0=Q.copy();f0=f.copy()
    sr0=D*M.matter(n,T,*Y)['s']+entropy_radiation(f,W[None,:])
    duration=2e-4;dt=duration/Ks;rec=[];states=[];start=time.perf_counter()
    # Long-double accumulators keep small transfers separate from rest energy.
    Ee=np.longdouble(Em);Ss=np.longdouble(Sm);Ll=Q.astype(np.longdouble)
    with ProcessPoolExecutor(max_workers=4) as pool:
      for k in range(Ks):
        ms=MI([T,np.log(n),Y.sum()]).ravel();A,db=angular_kernel(n,Y.sum(),T,ms,E,w,na,beta)
        rates=list(pool.map(rates_for,[(n,T,Y[0],Y[1],beta,E,w,na,sp) for sp in range(4)]))
        fn=[];entropy=[];err=[]
        matter=M.matter(n,T,*Y)
        for sp,(j,c,ec) in enumerate(rates):
          new,res=be_cell(f[sp],j,c,A,W,dt);fn.append(new);err.append(res)
          entropy.append(source_entropy(new,j,c,A,W,ec,T,matter[['mu_e','mu_mu'][sp//2]],1 if sp%2==0 else -1))
        fn=np.array(fn);df=fn-f
        dE=float(np.sum(df*(W*en)));dS=float(np.sum(df*(W*p)));dN=df@W
        Ee-=np.longdouble(dE);Ss-=np.longdouble(dS);Ll-=np.array([dN[1]-dN[0],dN[3]-dN[2]],np.longdouble)
        n,T,Y,beta,pr=recover(M,D,float(Ee),float(Ss),Ll.astype(float),[beta,T])
        f=fn;mat=primitives_to_conserved(M,n,T,Y,beta)
        er=float(np.longdouble(mat[1])-np.longdouble(Em0)+np.sum((f-f0)*(W*en)))
        mr=float(np.longdouble(mat[2])-np.longdouble(Sm0)+np.sum((f-f0)*(W*p)))
        nr=(f-f0)@W;lr=mat[3]-Q0+np.array([nr[1]-nr[0],nr[3]-nr[2]])
        se=D*M.matter(n,T,*Y)['s']+entropy_radiation(f,W[None,:])-sr0
        a0=np.array(entropy);ep=float(max(abs(a0[:,0]-a0[:,1])/np.maximum(abs(a0[:,0]),1e-300)))
        rec.append(dict(t=(k+1)*dt,n=n,T=T,Y=Y.tolist(),beta=beta,energy_res=er,momentum_res=mr,flavor_res=lr.tolist(),primitive_res=pr,entropy_increment=se,entropy_source=float(a0[:,0].sum()),entropy_identity=ep,db=db,newton=max(err),radiation_energy_change=float(np.sum((f-f0)*(W*en))),radiation_momentum_change=float(np.sum((f-f0)*(W*p))),min_f=float(f.min()),max_f=float(f.max())))
        states.append(f.copy());print('MOVING',i,Ks,json.dumps(rec[-1]),flush=True)
    name=f'moving_cell_{i}_K{Ks}';np.savez_compressed(name+'.npz',E=E,w=w,initial=f0,states=np.array(states),records=np.array([[v['t'],v['T'],v['beta']] for v in rec]))
    out.append(dict(name=name,steps=Ks,initial=dict(n=float(z['n'][i]),T=a['T'],Y=[a['Ye'],a['Ymu']],beta=.08),records=rec,runtime=time.perf_counter()-start))
    Path('moving_cells.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
