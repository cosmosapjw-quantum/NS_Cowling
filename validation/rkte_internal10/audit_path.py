import numpy as np,json,time
from pathlib import Path
from scipy.interpolate import RegularGridInterpolator,PchipInterpolator
from compose_eos.rkte_helmholtz import HelmholtzEOS,electron
from compose_eos.rkte_helmholtz_fast import FastHelmholtzEOS
from compose_eos.rkte_lagrangian_star import EOS as OldEOS
import coupled_path as c
raw=np.load('sfho_slices.npy');rows=json.load(open('beta_slices.json'));e=FastHelmholtzEOS(rows,raw,degree=9);old=OldEOS(rows,raw)
# Independently compare to the chemical-potential table (interpolation is not exact ground truth).
a=raw[(raw[:,1]>=.1)&(raw[:,1]<=1.1)&(raw[:,2]>=.02)&(raw[:,2]<=.13)]
a=a[np.lexsort((a[:,2],a[:,1],a[:,0]))];ts=np.unique(a[:,0]);ns=np.unique(a[:,1]);ys=np.unique(a[:,2])
afftab=RegularGridInterpolator((ts,np.log(ns),ys),a[:,6].reshape(len(ts),len(ns),len(ys)))
fits=[]
for deg in [5,7,9]:
 for omit in [None,3.0199517]:
  m=HelmholtzEOS(rows,raw,degree=deg,omit_T=omit)
  b=m.fitrows;b=b[(b[:,1]>=.2)&(b[:,1]<=.9)&(b[:,2]>=.04)&(b[:,2]<=.10)]
  if omit is not None:b=b[np.isclose(b[:,0],omit)]
  rr=[]
  for T,n,Y,p,S,_,q4,_,q6,q7 in b:
   mu,fe,pe,se=electron(n,Y,T);f,pp,s,cv,my=m.helm(n,T,Y)
   rr.append([f-939.56535*(1+q6)-fe,(pp-n*p-pe)/max(abs(n*p+pe),1e-9),s-S-se,my-(939.56535*q4+mu),cv])
  z=np.array(rr);fits.append(dict(degree=deg,omitted_T=omit,N=len(z),rms=np.sqrt(np.mean(z[:,:4]**2,axis=0)).tolist(),max_abs=np.max(abs(z[:,:4]),axis=0).tolist(),min_cv=float(min(z[:,4]))))
paths={};profiles={}
def rd(N,K,p):
 tag=f'N{N}_K{K}_O4_P{p:+g}';base=Path('.') if K==2 else Path('v2_'+tag)
 return json.load(open(base/(tag+'.json'))),np.load(base/(tag+'.npz'))
for key,N,K,p in [('coarse',17,2,0.),('time',17,4,0.),('space',33,4,0.),('plus',17,4,1e-4),('minus',17,4,-1e-4),('halfplus',17,4,5e-5),('halfminus',17,4,-5e-5)]:
 r,z=rd(N,K,p);assert len(r)==K+1
 paths[key]=r;profiles[key]=dict(x=z['x'],states=z['states'],profiles=z['profiles'])
# Specific initial Y perturbation, compare two step sizes; finite-time directional derivative, not full propagator.
tan=[]
for p,k1,k2 in [(1e-4,'plus','minus'),(5e-5,'halfplus','halfminus')]:
 a1=profiles[k1];a2=profiles[k2];x=a1['x'];N=len(x)
 d=(a1['states']-a2['states'])/(2*p);r1=paths[k1];r2=paths[k2]
 ds=d[-1,:N];dy=d[-1,N:]
 tan.append(dict(h=p,central_Y=float(dy[0]),central_s=float(ds[0]),dM=[(u['M']-v['M'])/(2*p) for u,v in zip(r1,r2)],dR=[(u['R']-v['R'])/(2*p) for u,v in zip(r1,r2)],dnc=[(u['nc']-v['nc'])/(2*p) for u,v in zip(r1,r2)],weighted_norm_Y=float(np.sqrt(np.trapezoid(dy*dy,x)/np.trapezoid((1-x)**4,x))),x=x.tolist(),ds=ds.tolist(),dy=dy.tolist()))
# Path state audit including causality, local first law; source samples at first/final profile.
checks=[];compare=[];nrate=0
for j,pr in enumerate(profiles['space']['profiles']):
 a,r,m,n,T,Y,s,mu,nu,P,en=pr.T;mask=(n>0)&(n<.9)
 ep,pp,*_=e.state(n[mask]*np.exp(1e-5),s[mask],Y[mask]);em,pm,*_=e.state(n[mask]*np.exp(-1e-5),s[mask],Y[mask])
 c2=(pp-pm)/(n[mask]*np.exp(1e-5)*ep-n[mask]*np.exp(-1e-5)*em)
 err=np.abs((ep-em)/(2e-5)-P[mask]/n[mask])/np.maximum(abs(P[mask]/n[mask]),1e-9)
 # stability in thermodynamic variables at homogeneous core only: Hessian of e(s,Y).
 core=np.flatnonzero(n>=.2);hh=[]
 for k in core:
  h=1e-5;de1=e.scalar(n[k],s[k]+h,Y[k]);de2=e.scalar(n[k],s[k]-h,Y[k]);dy1=e.scalar(n[k],s[k],Y[k]+h);dy2=e.scalar(n[k],s[k],Y[k]-h)
  H=np.array([[(de1[2]-de2[2])/(2*h),(dy1[2]-dy2[2])/(2*h)],[(de1[3]-de2[3])/(2*h),(dy1[3]-dy2[3])/(2*h)]])
  hh.append([float(np.linalg.eigvalsh((H+H.T)/2)[0]),float(abs(H[0,1]-H[1,0]))])
 checks.append(dict(j=j,N=len(c2),cs2=[float(min(c2)),float(max(c2))],max_first_law_rel=float(max(err)),min_H_eig=float(min(x[0] for x in hh)),max_cross_asym=float(max(x[1] for x in hh)),core_count=len(core)))
 if j not in [0,len(profiles['space']['profiles'])-1]:continue
 for k in core[np.unique(np.linspace(0,len(core)-1,7).astype(int))]:
  N=n[k];T0=T[k];Y0=Y[k];mu0=mu[k]
  table=-939.56535*float(afftab([T0,np.log(N),Y0]).item())-electron(N,Y0,T0)[0]
  oldaff=-old.scalar(N,s[k],Y0)[3]
  q4=c.src((N,T0,Y0,-mu0,4,48));q8=c.src((N,T0,Y0,-mu0,8,64));qt=c.src((N,T0,Y0,table,8,64))
  g=lambda z:z[0]-z[1]+z[3]
  Q=lambda z:z[2]+z[4]
  den=q8[0]+q8[1]+abs(q8[3])
  compare.append(dict(j=j,a=float(a[k]/a[-1]),n=float(N),T=float(T0),Y=float(Y0),aff_new=float(-mu0),aff_table=float(table),aff_old=float(oldaff),rate4=float(g(q4)),rate8=float(g(q8)),table_rate=float(g(qt)),quad_net_norm=float(abs(g(q4)-g(q8))/max(den,1e-30)),quad_Q_rel=float(abs(Q(q4)/Q(q8)-1)),table_net_norm=float(abs(g(qt)-g(q8))/max(den,1e-30)),table_Q_rel=float(abs(Q(qt)/Q(q8)-1))))
# summarize profiles decimated without fabricating full arrays
out=dict(fits=fits,paths=paths,tangents=tan,profile_checks=checks,rate_checks=compare,native=json.load(open('native_validation.json')))
out['profile_decimated']={}
for key in ['time','space']:
 z=profiles[key];x=z['x'];N=len(x)
 for j in [0,len(z['profiles'])-1]:
  b=z['profiles'][j];ix=np.unique(np.r_[np.arange(0,len(b),8),len(b)-1]);out['profile_decimated'][f'{key}_{j}']=b[ix].tolist()
out['tangent_decimated']={}
for x in tan:
 a=np.array(x['x']);idx=np.unique(np.r_[np.arange(0,len(a),4),len(a)-1]);out['tangent_decimated'][str(x['h'])]=np.column_stack([a,x['ds'],x['dy']])[idx].tolist()
Path('path_audit.json').write_text(json.dumps(out,indent=2))
print('FITS',json.dumps(fits));print('CHECKS',json.dumps(checks));print('RATES',json.dumps(compare));print('TANGENTS',json.dumps([{k:v for k,v in a.items() if k not in ['x','ds','dy']} for a in tan]))
