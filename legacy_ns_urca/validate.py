"""Independent SciPy oracle + numerical evidence. No trajectory computation delegated to Python."""
import json,math,os,sys,time
from pathlib import Path
import numpy as np,pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.linalg import eigh
from scipy.optimize import brentq
R=Path(__file__).resolve().parent/'results'; C=299792.458; HBARC=197.3269804; conv=1.3238333135663825e-6; MS=1.4766250385; fq=2*np.pi*1000/C
checks=[]
def ck(name,value,limit,comparison='<='):
 ok=bool(np.isfinite(value) and (value<=limit if comparison=='<=' else value>=limit)); checks.append({'check':name,'value':float(value),'limit':float(limit),'comparison':comparison,'pass':ok})
def rel(a,b):return abs(a-b)/max(1e-30,abs(b))
# Direct inversion in original composition coordinates, independent of rate eigendecomposition.
camp=pd.read_csv(R/'campaign.csv'); active=camp[camp.branch==2].copy(); lossrows=[]
for name, group in active.groupby('name'):
 q=pd.read_csv(R/(name+'_quadrature.csv')); N=int(group.iloc[0].N); i=q.i.to_numpy(int); 
 n=q.n.to_numpy(); nu=q.nu.to_numpy(); M1=q.Me.to_numpy(); M2=q.Mmu.to_numpy(); H11=q.H11.to_numpy(); H12=q.H12.to_numpy(); H22=q.H22.to_numpy(); d=np.stack((q.d1,q.d2),axis=-1); H=np.stack((np.stack((H11,H12),axis=-1),np.stack((H12,H22),axis=-1)),axis=1); M=np.stack((M1,M2),axis=-1)
 for _,row in group.iterrows():
  k=int(row['mode']); f=row.f_kHz+1j*row.damp_Hz/1000; s=1j*2*np.pi*1000*f*np.exp(-nu)
  mat=M[:,:,None]*H+np.eye(2)*s[:,None,None]; dx=np.linalg.solve(mat,(M*d)[...,None])[...,0]; K=q.Kf.to_numpy()-n*np.sum(d*dx,axis=1)
  ss=1j*fq*f; Ksp=q.Kf.to_numpy().astype(complex)
  for j in [1,2]:
   rates=q['r'+str(j)].to_numpy(); w=q['w'+str(j)].to_numpy(); Ksp-=w*rates/(ss+rates)
  ck(f'{name}/mode{k}: direct inverse vs spectrum',np.max(np.abs(K-Ksp)/np.maximum(1,np.abs(K))),2e-10)
  ydf=pd.read_csv(R/(name+f'_mode{k}.csv')); r=ydf.r.to_numpy(); z=ydf.zeta_real.to_numpy()+1j*ydf.zeta_imag.to_numpy(); y=np.zeros_like(z); y[1:]=z[1:]/r[1:]**3
  # y(0) is recoverable from the exported first small element via solving row 0.
  grad=q[['g0','g1','g01']].to_numpy(); mass=q[['m0','m1','m01']].to_numpy(); loc=(q.kg.to_numpy()*K)[:,None]*grad-(q.Q.to_numpy()+fq*fq*f*f*q.W.to_numpy())[:,None]*mass
  ad=np.bincount(i,weights=loc[:,0].real,minlength=len(y))+np.bincount(i+1,weights=loc[:,1].real,minlength=len(y))+1j*(np.bincount(i,weights=loc[:,0].imag,minlength=len(y))+np.bincount(i+1,weights=loc[:,1].imag,minlength=len(y)))
  ao=np.bincount(i,weights=loc[:,2].real)+1j*np.bincount(i,weights=loc[:,2].imag); y[0]=-ao[0]/ad[0]*y[1]
  residual=ad*y;residual[:-1]+=ao*y[1:];residual[1:]+=ao*y[:-1];ck(f'{name}/mode{k}: independent complex matrix residual',np.max(np.abs(residual))/np.max(np.abs(ad*y)),2e-9)
  def quadform(a):return a[:,0]*abs(y[i])**2+a[:,1]*abs(y[i+1])**2+2*a[:,2]*np.real(y[i].conj()*y[i+1])
  gg=quadform(grad); mm=quadform(mass); norm=np.sum(q.W*mm);loss=np.sum(q.kg*gg*(q.w1*q.r1/(abs(ss+q.r1)**2)+q.w2*q.r2/(abs(ss+q.r2)**2)))
  damp=1000*loss/(2*fq*norm);ck(f'{name}/mode{k}: exact damping identity',abs(damp-row.damp_Hz),2e-6);ck(f'{name}/mode{k}: native residual',row.resid,1e-9);ck(f'{name}/mode{k}: passivity',row.damp_Hz,-1e-9,'>=')
  # Physical reaction-channel work at real oscillation frequency, on complex eigenfunction.
  # This is a real-frequency diagnostic, not an exact species decomposition of complex damping.
  omega=2*np.pi*1000*row.f_kHz*np.exp(-nu); dxr=np.linalg.solve(M[:,:,None]*H+1j*omega[:,None,None]*np.eye(2),(M*d)[...,None])[...,0];aff=np.einsum('nij,nj->ni',H,dxr)-d;Kr=q.Kf.to_numpy()-n*np.sum(d*dxr,axis=1); work=n[:,None]*M*abs(aff)**2
  ck(f'{name}/mode{k}: local real-frequency work',np.max(abs(Kr.imag-np.sum(work,axis=1)/omega)/np.maximum(1,abs(Kr))),2e-10)
  rates=np.stack((q.DUe,q.DUmu*row.mu_scale,q.MUe,q.MUmu*row.mu_scale),axis=1); af=np.stack((aff[:,0],aff[:,1],aff[:,0],aff[:,1]),axis=1); per=n[:,None]*rates*abs(af)**2/omega[:,None]*(q.kg.to_numpy()*gg)[:,None]; ph=1000*per.sum(axis=0)/(2*fq*fq*row.f_kHz*norm)
  total=per.sum(); profile=pd.read_csv(R/(name+'_profile.csv')); # quadrature points for loss diagnostics; chemical threshold locality evaluated using midpoint profile interpolated to r.
  deg=np.interp(q.r,profile.r,profile.muon_deg_ratio); locT=row.Tinf*np.exp(-nu); de=np.interp(q.r,profile.r,profile.du_e);dm=np.interp(q.r,profile.r,profile.du_mu)
  lossrows.append(dict(name=name,mode=k,Tinf=row.Tinf,damp_exact=row.damp_Hz,damp_real_work=sum(ph),DUe=ph[0],DUmu=ph[1],MUe=ph[2],MUmu=ph[3],weak_deg_fraction=float(per[deg>.2][:,[1,3]].sum()/total) if total>0 else 0,near_DU_fraction=float((per[abs(de)<5*locT,0].sum()+per[abs(dm)<5*locT,1].sum())/total) if total>0 else 0,Tlocmax=float(np.max(locT))))
  if name=='grid512' and k==0:
   pd.DataFrame({'r':q.r,'DUe':per[:,0],'DUmu':per[:,1],'MUe':per[:,2],'MUmu':per[:,3]}).to_csv(R/'loss_profile.csv',index=False)
 # independently solve the real symmetric generalized eigenvalue problem (small/medium meshes)
 if N<=384:
  a=pd.read_csv(R/(name+'_matrix.csv')); Mx=np.diag(a.Md)+np.diag(a.Mo[:-1],1)+np.diag(a.Mo[:-1],-1)
  for b,p in [(0,'eq'),(1,'fr')]:
   A=np.diag(a['Ad_'+p])+np.diag(a['Ao_'+p][:-1],1)+np.diag(a['Ao_'+p][:-1],-1)
   eig=eigh(A,Mx,subset_by_index=[0,1],eigvals_only=True,driver='gvx'); fs=np.sqrt(eig)/fq
   rr=camp[(camp.name==name)&(camp.branch==b)].sort_values('mode');
   for k,v in enumerate(fs):ck(f'{name}/mode{k}/branch{b}: scipy generalized eig',rel(v,rr.iloc[k].f_kHz),2e-7)
loss=pd.DataFrame(lossrows);loss.to_csv(R/'dissipation.csv',index=False)
# Independently construct the cold EoS by vectorized equilibrium solve; use independent TOV in radius.
# Eos at arbitrary h via PCHIP. h=0 surface event. Compare 3 stars.
soft=.1;gamma=.7;mn=939.;me=.51099895;mmu=105.6583755; nt=.08
n=np.geomspace(nt,1.5,20001);u=n/.16;S=32*u**gamma;lo=np.full(n.shape,me);hi=4*S
for _ in range(60):
 mu=(lo+hi)/2; ne=np.maximum(mu**2-me**2,0)**1.5/(3*np.pi**2*HBARC**3);nm=np.maximum(mu**2-mmu**2,0)**1.5/(3*np.pi**2*HBARC**3);flag=mu+8*S*(ne+nm)/n>4*S;hi=np.where(flag,mu,hi);lo=np.where(flag,lo,mu)
mu=(lo+hi)/2
# independent 24-point energy integral (rather than analytical lepton energy)
from numpy.polynomial.legendre import leggauss
xx,ww=leggauss(24);y=(xx+1)/2;wt=ww/2
lep=[]
for m in [me,mmu]:
 pf=np.sqrt(np.maximum(mu**2-m*m,0));nl=pf**3/(3*np.pi**2*HBARC**3);e=nl*np.sum(3*wt[None,:]*y[None,:]**2*np.sqrt(m*m+pf[:,None]**2*y[None,:]**2),axis=1);p=nl*mu-e;k=nl*pf**2/(3*mu);lep.append((nl,e,p,k,pf))
(ne,ee,pe,k_e,pfe),(nm,em,pm,k_m,pfm)=lep;x=(ne+nm)/n;g=1-2*x;f=15.8*u*(u-2-soft)/(1+soft*u);fp=15.8*(soft*u*u+2*u-2-soft)/(1+soft*u)**2;fpp=2*15.8*(1+soft)**2/(1+soft*u)**3
E=n*(mn+f+S*g*g)+ee+em;P=n*(u*fp+gamma*S*g*g)+pe+pm;Kf=n*(2*u*fp+u*u*fpp+gamma*(gamma+1)*S*g*g)+k_e+k_m
H11=8*S+pfe**2/(3*ne/n*mu);H22=np.full_like(n,np.inf);mask=nm>0;H22[mask]=8*S[mask]+pfm[mask]**2/(3*nm[mask]/n[mask]*mu[mask]);H12=8*S;d1=4*gamma*S*g-pfe**2/(3*mu);d2=4*gamma*S*g-pfm**2/(3*mu)
# Schur decomposition for the constrained and full equilibrium responses.
DK=n*d1*d1/H11;DK[mask]+=n[mask]*(d2[mask]-H12[mask]*d1[mask]/H11[mask])**2/(H22[mask]-H12[mask]**2/H11[mask]);Ke=Kf-DK
A=(E[0]-3*P[0])/nt;kappa=P[0]/nt**(4/3);h=np.log((E+P)/(n*A));ht=h[0];Hn=PchipInterpolator(n,h);hh=[PchipInterpolator(h,v*conv) for v in [P,E,Kf,Ke]]
def therm(hh0):
 if hh0<=0:return np.zeros(4)
 if hh0<ht:
  nn=(A*np.expm1(hh0)/(4*kappa))**3;p=kappa*nn**(4/3);return np.array([p,A*nn+3*p,4*p/3,4*p/3])*conv
 return np.array([p(hh0) for p in hh])
shoot=[]
for nc in [.43,.65,.8]:
 hc=float(Hn(nc));pc,ec,*_=therm(hc);r0=1e-4;h0=hc-2*np.pi*(ec/3+pc)*r0*r0;m0=4*np.pi/3*ec*r0**3
 def rhs(r,y):
  m,h=y;p,ep,*_=therm(h);return [4*np.pi*r*r*ep,-(m+4*np.pi*r**3*p)/(r*(r-2*m))]
 def event(r,y):return y[1]
 event.terminal=True;event.direction=-1
 sol=solve_ivp(rhs,(r0,30),[m0,h0],rtol=3e-11,atol=1e-13,events=event,dense_output=True,max_step=.03); Rstar=sol.t_events[0][0]; Mstar=sol.y_events[0][0,0]; ns=.5*np.log1p(-2*Mstar/Rstar)
 ref=camp[(camp.name==f'm{nc:.2f}_T09')&(camp.branch==0)&(camp['mode']==0)].iloc[0];ck(f'nc{nc}: independent TOV M',rel(Mstar/MS,ref.M_sun),2e-5);ck(f'nc{nc}: independent TOV R',rel(Rstar,ref.R_km),2e-5)
 # Outward and inward Gondek matching. Scale Delta p by pc.
 for b in [0,1]:
  def puls(f):
   om=f*fq;ri=Rstar-2e-4;rm=.55*Rstar;rst=1e-3
   def fun(r,y):
    m,h=sol.sol(r);p,e,kfr,ke=therm(h);K=ke if b==0 else kfr;g=(m+4*np.pi*r**3*p)/(r*(r-2*m));dp=-(p+e)*g;el=1/(1-2*m/r);nu=ns-h;xi,z=y;D=z*pc
    return [-(3*xi+D/K)/r+g*xi,(xi*((om*om*el*np.exp(-2*nu)*(e+p)*r-4*dp+r*dp*dp/(e+p)-8*np.pi*el*(e+p)*p*r))+D*(dp/(e+p)-4*np.pi*(e+p)*r*el))/pc]
   Kc=therm(hc)[3 if b==0 else 2];o=solve_ivp(fun,(rst,rm),[1,-3*Kc/pc],rtol=3e-9,atol=1e-11,max_step=.04).y[:,-1]
   m,h=sol.sol(ri);p,e,*_=therm(h);gs=Mstar/(Rstar*(Rstar-2*Mstar));el=1/(1-2*Mstar/Rstar);factor=om*om*el*np.exp(-2*ns)*Rstar+4*gs+Rstar*gs*gs
   zz=-(e+p)*factor*(Rstar-ri)/(4*pc); inn=solve_ivp(fun,(ri,rm),[1,zz],rtol=3e-9,atol=1e-11,max_step=.04).y[:,-1]
   return (o[0]*inn[1]-o[1]*inn[0])/(np.linalg.norm(o)*np.linalg.norm(inn))
  for k in [0,1]:
   ff=camp[(camp.name==f'm{nc:.2f}_T09')&(camp.branch==b)&(camp['mode']==k)].iloc[0].f_kHz; root=brentq(puls,ff-.06,ff+.06,xtol=1e-9);ck(f'nc{nc}/mode{k}/branch{b}: independent shooting',rel(root,ff),1e-3);shoot.append(dict(nc=nc,branch=b,mode=k,shoot_kHz=root,FE_kHz=ff,M=Mstar/MS,R=Rstar))
pd.DataFrame(shoot).to_csv(R/'shooting_oracle.csv',index=False)
# Frozen/relaxed ordering, finite-grid convergence, limiting cases.
for name,g in camp.groupby('name'):
 for k,gg in g.groupby('mode'):
  a=gg.set_index('branch');ck(f'{name}/mode{k}: endpoint stiffness order',a.loc[0].f_kHz-a.loc[1].f_kHz,1e-10)
  # Numerical checks only; no theorem claiming a finite complex frequency is bracketed by the endpoints.
for k in [0,1]:
 g=active[(active['mode']==k)&active.name.str.startswith('grid')].set_index('N');ck(f'grid1024 vs512 mode{k} frequency',rel(g.loc[512].f_kHz,g.loc[1024].f_kHz),1e-4);ck(f'grid1024 vs512 mode{k} damping',rel(g.loc[512].damp_Hz,g.loc[1024].damp_Hz),3e-4)
 z=camp[(camp.name=='factor0')&(camp['mode']==k)].set_index('branch');ck(f'zero rate frozen mode{k}',abs(z.loc[2].f_kHz-z.loc[1].f_kHz),1e-9);ck(f'zero rate no damping{k}',abs(z.loc[2].damp_Hz),1e-10)
 z=camp[(camp.name=='factor1000000.0')&(camp['mode']==k)].set_index('branch');ck(f'large rate frequency equilibrium mode{k}',rel(z.loc[2].f_kHz,z.loc[0].f_kHz),2e-4)
for _,row in active[(active['mode']==0)&active.name.str.startswith('matchedmass')].iterrows():
 ck(row['name']+': matched gravitational mass',abs(row.M_sun-1.8),2e-5)
# distinct reaction channel thresholds, evaluated in the most central quadrature point
for nc,ee,mm0 in [(.43,False,False),(.65,True,False),(.8,True,True)]:
 q=pd.read_csv(R/f'm{nc:.2f}_T09_quadrature.csv').iloc[0]
 ck(f'{nc}: central electron threshold classification',float(bool(q.DUe>0)!=ee),0)
 ck(f'{nc}: central muon threshold classification',float(bool(q.DUmu>0)!=mm0),0)
fail=[x for x in checks if not x['pass']];out={'count':len(checks),'passed':len(checks)-len(fail),'failures':fail,'checks':checks};(R/'analysis.json').write_text(json.dumps(out,indent=2));print('Checks',out['passed'],'/',len(checks));print('failures',fail);print('independent shooting',pd.DataFrame(shoot).to_string(index=False))

if fail: raise SystemExit(1)
