"""Bounded closure checks reusing saved stellar profiles.
This driver is a cheaper targeted alternative to the broad first-law sweep.
"""
import json,numpy as np
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import root_scalar
from scipy.interpolate import PchipInterpolator
from compose_eos.rkte_lagrangian_star import *
E=EOS(json.load(open('beta_slices.json')),np.load('sfho_slices.npy'))
def small(z):return {k:v for k,v in z.items() if k!='profile'}
def solve(seed,sf,yf=None,pstop=0.,N=801,model=E,target=2.1):
 kw=dict(rtol=2e-9,max_step=.13,pstop=pstop); calls=0
 def f(n):
  nonlocal calls;calls+=1
  if not .22<n<.94:raise ValueError('secant outside declared branch')
  return star(model,n,sf,yf,nprofile=3,**kw)['Mb']-target
 q=root_scalar(f,x0=seed,x1=seed+1e-4,method='secant',xtol=2e-10,maxiter=12)
 if not q.converged:raise ValueError('shoot failed')
 z=star(model,q.root,sf,yf,nprofile=N,**kw);z['shoot_calls']=calls
 if abs(z['Mb']-target)>1e-7:raise ValueError('baryon residual')
 return z
def first(job):
 key=job
 a=np.load('nonbarotropic_base.npz')['profile'];A=a[-1,0];baseY=PchipInterpolator(a[:,0],a[:,5]);nc=float(a[0,3])
 ac=lambda v:np.clip(v,0,A)
 ss=lambda v:1-.3*(ac(v)/A)**2
 yy=lambda v:(1-ac(v)/A)**2
 y0=lambda v:baseY(ac(v))
 if key=='tail':
  z=solve(.6919,lambda a:.08,model=EOS(json.load(open('beta_slices.json')),np.load('sfho_slices.npy'),cut=1e-5),N=401)
  return dict(key=key,**small(z))
 cut=.3 if key=='wall' else 0.
 s0=lambda a:.08*ss(a)
 z=solve(nc+.025 if cut else nc,s0,y0,pstop=cut,N=1601)
 h=.008
 ds=ss;dy=lambda a:.1*yy(a) if key=='both' else 0*a
 zp=solve(z['nc'],lambda a:s0(a)+h*ds(a),lambda a:y0(a)+h*dy(a),pstop=cut,N=3)
 zm=solve(z['nc'],lambda a:s0(a)-h*ds(a),lambda a:y0(a)-h*dy(a),pstop=cut,N=3)
 dr=(zp['R']-zm['R'])/(2*h);fd=(zp['M']-zm['M'])/(2*h);pred=energy_variation(z,ds,dy)
 wall=-4*np.pi*z['R']**2*cut*CONV*dr/MSKM
 return dict(key=key,base=small(z),h=h,pred=pred,fd=fd,wall=wall,rel=abs(pred+wall-fd)/abs(fd),rel_without_wall=abs(pred-fd)/abs(fd),dr=dr,mb_err=max(abs(zp['Mb']-2.1),abs(zm['Mb']-2.1)))
def react(key):
 d=np.load('reaction_source.npz');a=d['profile'];A=a[-1,0];ac=lambda v:np.clip(v,0,A)
 s0=PchipInterpolator(a[:,0],a[:,6]);y0=PchipInterpolator(a[:,0],a[:,5])
 ds=PchipInterpolator(a[:,0],d['ds']);dy=PchipInterpolator(a[:,0],d['dy'])
 sfun=lambda v:s0(ac(v));yfun=lambda v:y0(ac(v))
 z=solve(float(a[0,3]),sfun,yfun,N=1601)
 h=.007124641165528727
 Fs=lambda a:ds(ac(a)) if key=='thermal' else 0*a
 Fy=lambda a:dy(ac(a)) if key=='chemical' else 0*a
 p=solve(z['nc'],lambda a:sfun(a)+h*Fs(a),lambda a:yfun(a)+h*Fy(a),N=3)
 m=solve(z['nc'],lambda a:sfun(a)-h*Fs(a),lambda a:yfun(a)-h*Fy(a),N=3)
 return dict(key=key,base=small(z),h=h,mass_deriv=(p['M']-m['M'])/(2*h),radius_deriv=(p['R']-m['R'])/(2*h),energy_deriv=energy_variation(z,Fs,Fy),mb_err=max(abs(p['Mb']-2.1),abs(m['Mb']-2.1)))
def worker(key):
 try:return first(key) if key in ['both','wall','tail'] else react(key)
 except Exception as e:return dict(key=key,error=repr(e))
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=5) as p:
  out=[]
  for x in p.map(worker,['both','wall','tail','thermal','chemical']):
   out.append(x);print(json.dumps(x),flush=True);Path('closure_checks.json').write_text(json.dumps(out,indent=2))
