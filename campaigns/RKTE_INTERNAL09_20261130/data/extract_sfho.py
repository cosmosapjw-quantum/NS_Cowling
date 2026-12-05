"""Extract exact T,n,Y slices; no EOS extrapolation."""
import numpy as np,sys,json,hashlib
from pathlib import Path
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.special import expit
from scipy.integrate import quad
p=Path(sys.argv[1]); MN=939.56535; HC=197.3269804; ME=.51099895
Ts=np.loadtxt(p/'eos.t',skiprows=2); ns=np.loadtxt(p/'eos.nb',skiprows=2); ys=np.loadtxt(p/'eos.yq',skiprows=2)
ts={1,26,38,43}; ni={i+1 for i,n in enumerate(ns) if n>=1e-6}; vals={}
for file in ['eos.thermo']:
 with (p/file).open() as f:
  next(f)
  for l in f:
   z=l.split(); i,j,k=map(int,z[:3])
   if i in ts and j in ni: vals[i,j,k]=list(map(float,z[3:10]))
A=np.array([[Ts[i-1],ns[j-1],ys[k-1],*v] for (i,j,k),v in sorted(vals.items())])
np.save('sfho_slices.npy',A)
def electron(n,Y,T):
 # exact ideal electron-positron gas; massless diagnostic acceptable only if mu>>m_e.
 d=n*Y; pf=HC*np.cbrt(3*np.pi**2*d); ef=np.hypot(pf,ME)
 def fd(E,mu):return expit((mu-E)/T)
 def mom(mu):
  # split around Fermi surface; integral stable at low T
  pmax=np.sqrt(max((max(ME,mu)+45*T)**2-ME**2,0.))
  def g(p):
   E=np.hypot(p,ME);return p*p*(fd(E,mu)-fd(E,-mu))
  return quad(g,0,pmax,epsabs=1e-7,epsrel=2e-9,points=[min(pmax,np.sqrt(max(mu*mu-ME*ME,0.)))])[0]/(np.pi**2*HC**3)
 mu=brentq(lambda u:mom(u)-d,0,ef+50*T,xtol=1e-9)
 pmax=np.sqrt(max((max(ME,mu)+45*T)**2-ME**2,0.));mid=min(pmax,np.sqrt(max(mu*mu-ME*ME,0.)))
 def z(p,kind):
  E=np.hypot(p,ME);a=fd(E,mu)+fd(E,-mu)
  return p*p*a*(E if kind==0 else p*p/(3*E))
 E,P=[quad(lambda p:z(p,k),0,pmax,epsabs=1e-7,epsrel=2e-9,points=[mid])[0]/(np.pi**2*HC**3) for k in [0,1]]
 return mu,P,E,(E+P-mu*d)/(T*n)
out=[]
for T in np.unique(A[:,0]):
 for n in np.unique(A[:,1]):
  if T>.1 and n<.1:continue
  a=A[(A[:,0]==T)&(A[:,1]==n)]; f=PchipInterpolator(a[:,2],a[:,3:]); 
  def aff(Y):return -MN*f(Y)[3]-electron(n,Y,T)[0]
  lo,hi=ys[0],ys[-1]
  if aff(lo)*aff(hi)>0:out.append([T,n,None,None,None,None,None,None]);continue
  y=brentq(aff,lo,hi,xtol=1e-10);v=f(y);mu,p,e,s=electron(n,y,T)
  out.append([T,n,y,n*v[0]+p,n*MN*(1+v[6])+e,v[1]+s,MN*v[5]+(mu*n*y-p)/n,aff(y)])
Path('beta_slices.json').write_text(json.dumps(out))
for T in np.unique(A[:,0]):
 a=np.array([r for r in out if r[0]==T and r[2] is not None]); print(T,len(a),'density range',a[0,1],a[-1,1], 'bad dp',np.sum(np.diff(a[:,3])<=0),'S min max',a[:,5].min(),a[:,5].max(),flush=True)
 print(a[(a[:,1]>.15)&(a[:,1]<1.1)][::4],flush=True)
print('SHA256',hashlib.sha256(Path('sfho_slices.npy').read_bytes()).hexdigest(),hashlib.sha256(Path('beta_slices.json').read_bytes()).hexdigest())
