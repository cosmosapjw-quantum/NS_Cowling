"""Momentum-form finite inertia in a fixed transported basis.
M_geo has no c^-2; E_mech = p^T M^-1 p/(2c^2)+q^T K q/2.
Time interpolation piecewise linear; source is open, no passive assumption.
"""
import numpy as np,json,time
from scipy.integrate import solve_ivp
from scipy.linalg import eigh,eigvals,expm
from pathlib import Path
CK=299792.458
class System:
 def __init__(self,f,full=True,source=True):
    z=np.load(f);self.t=z['times'];self.M=z['M'];self.K=z['K'];self.C=z['C' if full else 'Cp'];self.D=z['D' if full else 'D0'];self.L=z['L' if full else 'L0'];self.knots=z['knots']
    self.k=self.M.shape[1];self.u=self.L.shape[1];self.refw=CK*np.sqrt(eigh(self.K[0],self.M[0],eigvals_only=True)[0]);self.source=source
 def matrices(self,t):
    i=min(max(np.searchsorted(self.t,t,side='right')-1,0),len(self.t)-2);dt=self.t[i+1]-self.t[i];a=np.clip((t-self.t[i])/dt,0,1)
    def v(x):return (1-a)*x[i]+a*x[i+1]
    M,K,C,D,L=[v(x) for x in [self.M,self.K,self.C,self.D,self.L]]
    if not self.source:D=D*0;L=L*0
    Md=(self.M[i+1]-self.M[i])/dt;Kd=(self.K[i+1]-self.K[i])/dt;Cd=(self.C[i+1]-self.C[i])/dt
    return M,K,C,D,L,Md,Kd,Cd
 def split(self,z):return z[:self.k],z[self.k:2*self.k],z[2*self.k:2*self.k+self.u]
 def rhs(self,t,z,work=False):
    q,p,u=self.split(z);M,K,C,D,L,Md,Kd,Cd=self.matrices(t);v=self.refw*np.linalg.solve(M,p)
    ans=np.r_[v,-CK**2/self.refw*(K@q+C@u),D@q+L@u]
    if work:
        rate=-v@C@u+.5*q@Kd@q-.5*v@Md@v/CK**2
        return np.r_[ans,rate]
    return ans
 def qs(self,t,u):
    M,K,C,D,L,Md,Kd,Cd=self.matrices(t);Q=-np.linalg.solve(K,C);q=Q@u;ud=D@q+L@u
    qd=-np.linalg.solve(K,Kd@q+Cd@u+C@ud)
    return q,qd,ud
 def energy(self,t,z):
    q,p,u=self.split(z);M,K,*_=self.matrices(t);v=self.refw*np.linalg.solve(M,p)
    return float(.5*(v@M@v/CK**2+q@K@q))
 def A(self,t):
    M,K,C,D,L,*_=self.matrices(t);k=self.k;u=self.u;w=self.refw
    return np.block([[np.zeros((k,k)),w*np.linalg.inv(M),np.zeros((k,u))],[-CK**2/w*K,np.zeros((k,k)),-CK**2/w*C],[D,np.zeros((u,k)),L]])
 def acoustic(self,t):
    z=eigvals(self.A(t));w=z[z.imag>1000];w=w[w.imag.argsort()]
    return [[float(a.real),float(a.imag/(2*np.pi))] for a in w]
 def initial(self,kind):
    if kind=='f':
       q=np.eye(self.k)[0];p=np.zeros(self.k);u=np.zeros(self.u)
    else:
       u=np.r_[np.zeros(len(self.knots)),(1-self.knots)**2];q,qd,_=self.qs(0.,u);p=self.M[0]@qd/self.refw
    return np.r_[q,p,u]
 def run(self,kind,tol=2e-9,method='DOP853'):
    z0=self.initial(kind);tt=np.linspace(0,.04,801);t0=time.perf_counter()
    # separate intervals at coefficient-derivative changes
    rec=[];z=np.r_[z0,0.]
    for i in range(len(self.t)-1):
       a,b=self.t[i:i+2];use=tt[(tt>=a-1e-12)&(tt<=b+1e-12)]
       use=np.unique(np.r_[a,use[(use>a)&(use<b)],b])
       r=solve_ivp(lambda t,z:self.rhs(t,z,True),(a,b),z,method=method,rtol=tol,atol=tol*1e-3,t_eval=use)
       if not r.success:raise RuntimeError(r.message)
       rec.extend([(t,v.copy()) for t,v in zip(r.t[1:] if i else r.t,r.y.T[1:] if i else r.y.T)])
       z=r.y[:,-1]
    rows=[];e0=self.energy(0.,z0)
    for t,z in rec:
       q,p,u=self.split(z);M=self.matrices(t)[0];qs=self.qs(t,u)[0];e=self.energy(t,z)
       rows.append([t,float(np.sqrt(q@M@q)),float(np.sqrt((q-qs)@M@(q-qs))),float(q[0]),float(u[len(self.knots)]),float(u[0]),e/e0,(e-e0-z[-1])/max(abs(e0),1e-30)])
    return np.array(rows),np.array([z for t,z in rec]),dict(kind=kind,rtol=tol,runtime=time.perf_counter()-t0,energy_res=float(max(abs(np.array(rows)[:,-1]))),energy_final=float(rows[-1][-2]),central_Y=float(rows[-1][4]),central_s=float(rows[-1][5]),qnorm=float(rows[-1][1]),q_qs_max=float(max(np.array(rows)[:,2])))
 def reduced(self,u0,tt):
    r=solve_ivp(lambda t,u:self.qs(t,u)[2],(0,.04),u0,rtol=1e-10,atol=1e-12,t_eval=tt,method='DOP853',max_step=.001)
    assert r.success
    q=np.array([self.qs(t,u)[0] for t,u in zip(tt,r.y.T)])
    return r.y.T,q
def main():
 out=[]
 for f in sorted(Path('.').glob('N*_K*_U*.npz')):
    S=System(f);tag=f.stem
    ac=[S.acoustic(t) for t in [0.,.02,.04]]
    print('ACOUSTIC',tag,ac,flush=True)
    for kind in ['Y','f']:
      for full,src,tol in [(True,True,2e-9),(True,True,2e-7),(False,True,2e-9)]+([(True,False,2e-9)] if kind=='f' else []):
        A=System(f,full,src);r,z,res=A.run(kind,tol);name=f'{tag}_{kind}_{int(full)}_{int(src)}_{tol:g}'
        if kind=='Y':
            u,q=A.reduced(A.initial(kind)[2*A.k:],r[:,0]);uc=z[:,2*A.k:2*A.k+A.u];qv=z[:,:A.k]
            res.update(reduced_Y=float(u[-1,len(A.knots)]),reduced_s=float(u[-1,0]),final_u_rel=float(np.linalg.norm(uc[-1]-u[-1])/np.linalg.norm(u[-1])),max_q_rel=float(np.max(np.linalg.norm(qv-q,axis=1)/np.maximum(np.linalg.norm(q,axis=1),1e-20))),final_q_rel=float(np.linalg.norm(qv[-1]-q[-1])/np.linalg.norm(q[-1])),final_Y_norm=float(np.sqrt(np.trapezoid(uc[-1,len(A.knots):]**2,A.knots)/np.trapezoid((1-A.knots)**4,A.knots))))
            np.savez_compressed(name+'.npz',rows=r,states=z,knots=A.knots,reduced_u=u,reduced_q=q)
        else:np.savez_compressed(name+'.npz',rows=r,states=z,knots=A.knots)
        res.update(tag=tag,full=full,source=src,name=name);out.append(res);print('RUN',json.dumps(res),flush=True)
    Path('propagation_results.json').write_text(json.dumps(dict(runs=out),indent=2))
    Path(tag+'_acoustic.json').write_text(json.dumps(ac,indent=2))
if __name__=='__main__':main()
