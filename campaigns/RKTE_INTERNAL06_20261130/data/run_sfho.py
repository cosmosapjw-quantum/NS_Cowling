"""SFHo npe, homogeneous phase. DU V-A Eq A10-A12, MU neutron-spectator FSA
Eq C14 of Alford et al. 2021. No nucleon width, pairing or global hot TOV."""
import numpy as np,json,time
from pathlib import Path
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.special import expit
from scipy.integrate import quad
from full_urca import rates,HC,HB,G,GA
from rkte_urca_shell import mu_net,MREF
MN=939.56535;MP=938.27201;ML=.51099895
rows=np.array(json.loads(Path('SFHo_core_slice.json').read_text())['rows'])
def muf(d,m,t):
 pF=HC*np.cbrt(3*np.pi**2*d);ef=np.hypot(pF,m)
 def density(mu):
  base=max(mu*mu-m*m,0)**1.5/(3*np.pi**2*HC**3) if mu>m else 0
  def dos(x):
   e=mu+t*x
   return e*np.sqrt(max((e-m)*(e+m),0.)) if e>m else 0.
  c=quad(lambda x:expit(-x)*(dos(x)-dos(-x)),0,48,epsabs=1e-7,points=[min(48,max(0,(mu-m)/t))])[0]*t/(np.pi**2*HC**3)
  return base+c
 return brentq(lambda mu:density(mu)-d,m-50*t,ef+50*t,xtol=1e-10)
def model(T,n):
 a=rows[(rows[:,0]==T)&(rows[:,1]==n)];a=a[a[:,2].argsort()];assert np.all(a[:,-1]==3)
 p=PchipInterpolator(a[:,2],a[:,3:-1],axis=0,extrapolate=False)
 def state(y):
  pb,S,Q3,Q4,Q6,Q7,mnr,mpr=p(y);m=np.array([MN*mnr,MP*mpr,ML]);den=n*np.array([1-y,y,y]);mu=np.array([muf(d,v,T) for d,v in zip(den,m)])
  eta=(-MN*Q4-mu[2])/T;pf=HC*np.cbrt(3*np.pi**2*den);ef=np.hypot(pf,m)
  # C14 F=12*I; net normalized MU convolution, MREF at equilibrium.
  theta=1 if pf[0]>=pf[1]+pf[2] else max(0,1-3*(pf[1]+pf[2]-pf[0])**2/(8*pf[1]*pf[2]))
  mpi=139.57039
  pref=21/(16*np.pi**9)*G*GA**2*(ef[0]**3*ef[1]/mpi**4)*pf[0]**4*pf[1]/(pf[0]**2+mpi**2)**2*T**7*theta/(HC**3*HB)
  return eta,m,mu,pref*MREF*mu_net(eta),float(n*pb),float(n*MN*(1+Q7)),float(pf[1]+pf[2]-pf[0])
 y0=brentq(lambda y:state(y)[0],a[0,2],a[-1,2],xtol=1e-11)
 def val(y,order,cutoff=40,constant=False):
  e,m,mu,mu_netv,pb,eb,margin=state(y);r=rates(T,m,mu,e,order=order,cutoff=cutoff,constant=constant)
  return r[0]-r[1]+mu_netv,r,e,mu_netv,pb,eb,margin
 cold=val(y0,8);scale=max(cold[1][0],cold[1][1],1e-10)
 # root for combined DU + MU; physical composition varies throughout.
 def root_order(order,cutoff=40):
  lo=max(a[0,2],y0-.03);hi=min(a[-1,2],y0+.03)
  return brentq(lambda y:val(y,order,cutoff)[0]/scale,lo,hi,xtol=2e-9)
 y6=root_order(6);y10=root_order(10);z=val(y10,10);ref=val(y10,14,48);norm=val(y0,10);const=val(y0,10,constant=True)
 return dict(T=T,n=n,Y_thermo=y0,Y_kinetic_6=y6,Y_kinetic_10=y10,eta_kinetic=z[2],mu_delta_MeV=z[2]*T,DU_decay_thermo=norm[1][0],DU_capture_thermo=norm[1][1],DU_emiss_thermo=norm[1][2],DU_decay_kinetic=z[1][0],DU_capture_kinetic=z[1][1],DU_emiss_kinetic=z[1][2],MU_net_kinetic=z[3],net_kinetic=z[0],fine_residual=ref[0],fine_rate_relative=float(np.max(abs(z[1]-ref[1])/np.maximum(abs(ref[1]),1e-300))),fine_residual_fraction=float(abs(ref[0])/max(ref[1][0],ref[1][1],abs(ref[3]),1e-300)),constant_decay_ratio=float(const[1][0]/max(norm[1][0],1e-300)),constant_capture_ratio=float(const[1][1]/max(norm[1][1],1e-300)),P_b_thermo=norm[4],P_b_kinetic=z[4],energy_b_kinetic=z[5],margin_MeV=z[6])
out=[];start=time.perf_counter()
for T in np.unique(rows[:,0]):
 for n in np.unique(rows[:,1]):
  try:r=model(T,n);r['status']='computed'
  except Exception as e:r=dict(T=T,n=n,status='error',error=repr(e))
  out.append(r);print(json.dumps(r),flush=True);Path('SFHo_full_rates.json').write_text(json.dumps(out,indent=2))
print('runtime_s',time.perf_counter()-start)
