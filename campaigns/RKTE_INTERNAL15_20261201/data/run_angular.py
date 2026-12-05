"""Build angle-resolved and velocity-linearized collision kernels on saved states."""
import numpy as np,json,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from scipy.special import expit
from compose_eos.rkte_radiation_force import *
from compose_eos.rkte_spectral_urca import spectral
from compose_eos.rkte_nc_transport import mu_spectrum
from validation.rkte_internal13.transport_campaign import M,MI,state

def coeff(a):
 n,T,yp,ye,ym,al,E,w,na,D,U,h,do_der=a;el=E/al;wl=w/al;ms=MI([T,np.log(n),yp]).ravel()
 K,db=angular_kernel(n,yp,T,ms,el,wl,na)
 if do_der:
    Kp,dp=angular_kernel(n,yp,T,ms,el,wl,na,h);Km,dm=angular_kernel(n,yp,T,ms,el,wl,na,-h)
    Kd=(Kp-Km)/(2*h);der=[];ls=state(n,T,ye,ym,True)
    for l,(m,mu,aff) in enumerate(ls):
      for sg in [1,-1]:
        def cc(x):
          E0=el*(1+x)
          du=np.array([spectral(T,m,mu,aff,e,sg,4,48.)[:2] for e in E0])
          j,c,*_=mu_spectrum(n,T,yp,[ye,ym][l],ms,m[-1],aff,E0,sg)
          return (1+x)*(du+np.stack([j,c],axis=1))
        der.append((cc(h)-cc(-h))/(2*h))
    cd=np.array(der).transpose(1,0,2)
 else:Kd=np.zeros_like(K);cd=np.zeros_like(D);dp=dm=0.
 return K,Kd,cd,max(db,dp,dm)

def build(N,na,do_der=True,h=2e-4,tag0=None):
 tag=f'N{N}_E3_A16_O20';z=np.load(tag+'.npz')
 name=f'N{N}_M{na}_full'+('' if do_der else '_static')+('' if h==2e-4 else f'_h{h:g}')
 if Path(name+'_kernels.npz').exists():return name
 E,w,D,U=z['E'],z['w'],z['D'],z['U'];start=time.perf_counter()
 args=[(ni,ti,yp,ye,ym,al,E,w,na,d,u,h,do_der) for ni,ti,yp,ye,ym,al,d,u in zip(z['n'],z['T'],z['Yp'],z['Ye'],z['Ymu'],z['alpha'],D,U)]
 with ProcessPoolExecutor(max_workers=8) as pool:res=list(pool.map(coeff,args))
 K,Kd,cd=[np.array([r[j] for r in res]) for j in range(3)]
 np.savez_compressed(name+'_kernels.npz',K=K,Kd=Kd,cd=cd)
 rec=dict(name=name,N=N,M=na,velocity_derivative=do_der,h=h,raw_db=max(r[3] for r in res),runtime=time.perf_counter()-start)
 Path(name+'_kernel_audit.json').write_text(json.dumps(rec,indent=2));print('KERNEL',json.dumps(rec),flush=True)
 return name

def stationary_all(N,na,name):
 z=np.load(f'N{N}_E3_A16_O20.npz');a=np.load(name+'_kernels.npz');K=a['K']
 E,w,al=z['E'],z['w'],z['alpha'];f=[];F=[];records=[]
 vol=4*np.pi*1e54*z['V']*al**3
 for sp in range(4):
    j=z['D'][:,:,sp,0]+z['U'][:,:,sp,0];chi=z['D'][:,:,sp,1]+z['U'][:,:,sp,1]
    ff,fl,hist=stationary(z['A'],z['V'],al,E,w,j,chi,K,na)
    force=np.array([four_force(x,jj,cc,kk,E/aa,w/aa,na)[0] for x,jj,cc,kk,aa in zip(ff,j,chi,K,al)])
    energy=float(E@fl);from_force=float(np.dot(vol*al**2,force[:,0]))
    records.append(dict(sp=sp,energy=energy,balance=abs(energy-from_force)/max(abs(energy),1e-300),residual=hist[-1],iterations=len(hist)-1))
    f.append(ff);F.append(fl)
 np.savez_compressed(name+'_stationary.npz',f=f,F=F)
 out=dict(name=name,energy=float(sum(x['energy'] for x in records)),species=records)
 Path(name+'_stationary.json').write_text(json.dumps(out,indent=2));print('STATIONARY',json.dumps(out),flush=True)
 return out

def main():
 out=[]
 for N,na,dd in [(16,4,True),(32,4,True),(16,8,False)]:
   name=build(N,na,dd);out.append(stationary_all(N,na,name));Path('angular_campaign.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
