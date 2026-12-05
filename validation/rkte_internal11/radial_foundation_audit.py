"""Foundation checks: fixed-coefficient high-frequency port, moving-coordinate covariance,
and low-frequency mechanical resolvent bound. All finite-dimensional statements.
"""
import numpy as np,json
from scipy.linalg import eigh,eigvals,expm
from scipy.integrate import solve_ivp
from pathlib import Path
from compose_eos.rkte_radial_momentum import System,CK
def frozen_checks(f):
 z=np.load(f);out=[]
 for i,t in enumerate(z['times']):
  M,K,C,D,L=[z[k][i] for k in ['M','K','C','D','L']]
  e,V=eigh(K,M);w=CK*np.sqrt(e)
  S=System(f);actual=np.array(S.acoustic(t))
  v=np.einsum('ik,ij,jl->kl',V,C@D,V)
  pred=np.diag(v)/(2*e)
  # Compare static compliance norm bound on exact complex response to prescribed input.
  u=np.r_[np.zeros(len(z['knots'])),(1-z['knots'])**2];q0=-np.linalg.solve(K,C@u);rat=[]
  for s in [1.,10.,50.,.1*w[0]*1j,.5*w[0]*1j]:
   q=-np.linalg.solve(K+(s/CK)**2*M,C@u);d=q-q0
   norm=lambda a:np.sqrt(np.real(a.conj()@K@a))
   y=abs(s/w[0])**2;bound=y/(1-y)
   rat.append(dict(s=[float(np.real(s)),float(np.imag(s))],observed=float(norm(d)/norm(q0)),bound=float(bound)))
  out.append(dict(t=float(t),frequency=(w/(2*np.pi)).tolist(),decay_exact=actual[:,0].tolist(),decay_leading=pred.tolist(),decay_rel_max=float(max(abs(actual[:,0]-pred)/np.maximum(abs(actual[:,0]),1e-30))),norm_L=float(np.linalg.norm(L,2)),omega0=float(w[0]),resolvent=rat))
 return out
def covariance():
 # A real actual block at t=0; rescale physical momentum as in System.
 S=System('N384_K18_U36.npz');k=S.k;u=S.u
 z0=S.initial('Y');z0[:k]+=.05*np.eye(k)[1] # excite a fast wave; nontrivial basis dependence
 J=np.zeros((k,k));J[0,1]=-1;J[1,0]=1;speed=80.
 def Q(t):return expm(speed*t*J)
 def change(t,z,inv=False):
  q,p,x=S.split(z);T=Q(t);T=T.T if inv else T
  return np.r_[T@q,T@p,x]
 def f(t,z,connection=True):
  q,p,x=S.split(z);T=Q(t);M,K,C,D,L,*_=S.matrices(t)
  mm=T.T@M@T;kk=T.T@K@T;cc=T.T@C;dd=D@T
  # q=T q_tilde, p=T p_tilde; T orthogonal.
  gam=speed*J
  return np.r_[S.refw*np.linalg.solve(mm,p)-(gam@q if connection else 0),-CK**2/S.refw*(kk@q+cc@x)+(gam.T@p if connection else 0),dd@q+L@x]
 tt=np.linspace(0,.01,101)
 # independent numerical integrations of time dependent coordinate representations
 a=solve_ivp(S.rhs,(0,.01),z0,rtol=1e-10,atol=1e-12,t_eval=tt,method='DOP853')
 b=solve_ivp(lambda t,z:f(t,z,True),(0,.01),z0,rtol=1e-10,atol=1e-12,t_eval=tt,method='DOP853')
 c=solve_ivp(lambda t,z:f(t,z,False),(0,.01),z0,rtol=1e-10,atol=1e-12,t_eval=tt,method='DOP853')
 assert a.success and b.success and c.success
 def err(q):
  zz=np.array([change(t,v) for t,v in zip(tt,q.y.T)])
  return float(max(np.linalg.norm(zz-a.y.T,axis=1)/np.linalg.norm(a.y.T,axis=1)))
 return dict(rotation_rad_s=speed,full_error=err(b),omitted_connection_error=err(c))
def scalar_bound():
 # Manufactured exact constant-M,K oscillator with q_*(t)=sin(bt)
 # w(0)=w'(0)=0. Bound for sqrt(2E)=sqrt(K w^2+M w'^2/c^2).
 om=120.;b=4.;T=.3
 t=np.linspace(0,T,1001);q0=np.sin(b*t)
 w=b*b/(om*om-b*b)*(np.sin(b*t)-b/om*np.sin(om*t))
 v=b*b/(om*om-b*b)*(b*np.cos(b*t)-b*np.cos(om*t))
 amp=np.sqrt(w*w+(v/om)**2)
 # K=1, M/c^2=1/om^2; |q*''|/om integrated, sin positive on interval.
 bound=b/om*(1-np.cos(b*t))
 assert np.max(amp-bound)<1e-12
 return dict(omega=om,beta=b,T=T,max_amp=float(max(amp)),final_bound=float(bound[-1]),max_amp_minus_bound=float(max(amp-bound)))
if __name__=='__main__':
 out=dict(frozen={f.stem:frozen_checks(f) for f in Path('.').glob('N*_K*_U*.npz') if len(f.stem.split('_'))==3},covariance=covariance(),manufactured=scalar_bound())
 Path('foundation_results.json').write_text(json.dumps(out,indent=2));print('COVARIANCE',out['covariance'],'BOUND',out['manufactured'],flush=True)
 for f,r in out['frozen'].items():
  print(f,'initial',r[0],'final_decay',r[-1]['decay_exact'],flush=True)
