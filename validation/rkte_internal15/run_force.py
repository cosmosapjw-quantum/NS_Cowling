"""Fixed geometry, one radial mechanical velocity port, full angle collision tangent.
The open stationary radiation field is prescribed; material density/entropy/charge
and metric tangents are omitted. Thus the pole is a scoped velocity-only model,
not the physical stellar radial pole.
"""
import numpy as np,json,time
from pathlib import Path
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.optimize import root
from scipy.interpolate import PchipInterpolator
from scipy.special import expit
from concurrent.futures import ProcessPoolExecutor
from compose_eos.rkte_radiation_force import *
from validation.rkte_internal13.transport_campaign import M
from run_angular import coeff

def momentum_balance(z,f,force,nmu):
 E,w=z['E'],z['w'];mu=polar(nmu);mf=np.linspace(-1,1,nmu+1);A=z['A'];V=z['V'];al=z['alpha']
 W=w*phase_density(E)*E
 # radial upwind boundary face stress, zero incoming at outer boundary.
 N=len(V);F=np.zeros((N+1,len(E)))
 for i in range(1,N+1):
    left=f[i-1];right=f[i] if i<N else np.zeros_like(left)
    F[i]=CK*A[i]*np.mean(mu**2*np.where(mu[None,:]>0,left,right),axis=1)
 ang=-CK*np.diff(A)[:,None]/2*np.sum((1-mf[1:-1]**2)*f[:,:,:-1],axis=2)/nmu
 pred=(F[1:]-F[:-1]+ang)@W
 target=V*al**5*force[:,1]
 scale=np.max(abs(F[1:]@W))+np.max(abs(F[:-1]@W))+np.max(abs(ang@W))+1e-300
 return float(max(abs(pred-target))/scale),pred,target

class Port:
 def __init__(self,N,na,name,radial):
    self.z=np.load(f'N{N}_E3_A16_O20.npz');z=self.z
    a=np.load(name+'_kernels.npz');self.a=a;b=np.load(name+'_stationary.npz');f=b['f'];self.f=f
    self.N=N;self.na=na;self.name=name;self.E=E=z['E'];self.w=w=z['w'];self.al=al=z['alpha'];self.V=4*np.pi*1e54*z['V']*al**3
    self.mu=mu=polar(na);self.d=d=len(E)*na;self.b=np.interp(z['r'],np.array(radial['shape'])[:,0],np.array(radial['shape'])[:,1]);self.I=radial['I'];self.w0=2*np.pi*radial['f'][0]
    self.S=streaming(z['A'],z['V'],na,len(E))[0].astype(complex);self.O=[];self.beta_source=[];self.J=[];self.force=[];self.rad=[];self.static_checks=[];self.local=[]
    self.h=np.array([ni*M.matter(ni,ti,ye,ym)['e']+M.matter(ni,ti,ye,ym)['p'] for ni,ti,ye,ym in zip(z['n'],z['T'],z['Ye'],z['Ymu'])])
    for sp in range(4):
      jj=z['D'][:,:,sp,0]+z['U'][:,:,sp,0];cc=z['D'][:,:,sp,1]+z['U'][:,:,sp,1]
      Ks=a['K'];Kd=a['Kd'];dc=a['cd'][:,:,sp,:]
      L=[];B=[];G=[];stress=[];C0=[]
      for i in range(N):
        ei=E/al[i];wi=w/al[i];en=np.repeat(ei,na);m=np.tile(mu,len(E));W=np.repeat(wi*phase_density(ei)/na,na);x=f[sp,i].ravel();j=np.repeat(jj[i],na);c=np.repeat(cc[i],na)
        q,J=collision(x,j,c,Ks[i],W,True)
        db=-m*(np.repeat(dc[i,:,0],na)*(1-x)-np.repeat(dc[i,:,1],na)*x)+collision(x,np.zeros(d),np.zeros(d),Kd[i],W)
        B.append(db);L.append(J);G.append([W@(en*q),W@(en*m*q)])
        stress.append([W@(en*x),W@(en*m*x),W@(en*m*m*x)])
        C0.append([W@(en*(j*(1-x)-c*x)),W@(en*m*(j*(1-x)-c*x))])
        if i in [0,N//2]:
            v=closed_port(ei,wi,na,z['T'][i],self.h[i],jj[i],cc[i],Ks[i]);freq=self.w0/al[i];p=port_response(v['ev'],v['pr'],1j*freq)
            # equilibrium Ward identity for velocity source, independent rate derivative
            f0=expit(-en/z['T'][i]);F0=f0*(1-f0);b0=en*m/z['T'][i]*F0
            _,J0=collision(f0,j,c,Ks[i],W,True)
            db0=-m*(np.repeat(dc[i,:,0],na)*(1-f0)-np.repeat(dc[i,:,1],na)*f0)+collision(f0,np.zeros(d),np.zeros(d),Kd[i],W)
            res=np.linalg.norm(db0+J0@b0)/max(np.linalg.norm(J0@b0),1e-300)
            self.local.append(dict(i=i,sp=sp,n=float(z['n'][i]),T=float(z['T'][i]),frequency=float(freq/(2*np.pi)),bare=v['bare'],response=[p.real,p.imag],ratio=float(p.real/max(v['bare'],1e-300)),rho=v['rho'],inertia=v['rad_inertia'],h=float(self.h[i]),asym=v['asym'],null=v['null'],min_rate=float(v['ev'].min()),max_rate=float(v['ev'].max()),ward=float(res)))
      L=np.array(L);B=np.array(B);G=np.array(G);stress=np.array(stress)
      self.J.append(L);self.beta_source.append(B);self.force.append(G);self.rad.append(stress)
      self.O.append(self.S+sparse.block_diag([-al[i]*L[i] for i in range(N)],format='csr'))
      mom,pred,target=momentum_balance(z,f[sp],G,na)
      self.static_checks.append(dict(sp=sp,momentum_res=mom,energy=float((self.V*al**2)@G[:,0]),energy_cc=float((self.V*al**2)@np.array(C0)[:,0]),nc_momentum=np.array(G[:,1]-np.array(C0)[:,1]).tolist()))
    self.force=np.array(self.force);self.rad=np.array(self.rad);self.beta_source=np.array(self.beta_source);self.J=np.array(self.J)
 def response(self,s,retarded=True,return_field=False):
    N,d=self.N,self.d;E,w,al=self.E,self.w,self.al;mu=np.tile(self.mu,len(E));dr=[];raw=[];mom=[]
    for sp in range(4):
        B=self.beta_source[sp]*self.b[:,None]
        if retarded:
            v=spsolve(self.O[sp]+s*sparse.eye(N*d,format='csr'),(al[:,None]*B).ravel()).reshape(N,d)
        else:v=np.zeros_like(B)
        q=np.einsum('ijk,ik->ij',self.J[sp],v)+B
        Q=np.array([np.repeat(w/aa*phase_density(E/aa)/self.na,self.na)*np.repeat(E/aa,self.na)*mu for aa in al])
        pr=np.sum(Q*q,axis=1);raw.append(pr);mom.append(pr-self.b*self.force[sp,:,0]);dr.append(v)
    p=np.sum(mom,axis=0);Z=np.dot(self.V*al**2*self.b,p)/self.I
    return (Z,np.array(raw),np.array(mom),np.array(dr)) if return_field else Z
 def root(self):
    z0=1j*self.w0;a=-self.response(z0)/2
    def fun(x):
        d=x[0]+1j*x[1];s=z0+d
        # normalize by 2 i w0, preserving small shifts
        v=(2*z0*d+d*d+s*self.response(s))/(2*z0)
        return [v.real,v.imag]
    q=root(fun,[a.real,a.imag],tol=1e-9)
    return dict(leading=[float(a.real),float(a.imag)],delta=q.x.tolist(),success=bool(q.success),residual=float(np.linalg.norm(fun(q.x))))
def main():
 radial=json.load(open('radial_results.json'))['runs'][-1];out=[]
 for N,na in [(16,4),(32,4)]:
    name=f'N{N}_M{na}_full';P=Port(N,na,name,radial);z=P.z
    zz,raw,mom,df=P.response(1j*P.w0,True,True);fr=P.response(1j*P.w0,False)
    freq=np.unique(np.r_[np.geomspace(10.,1e6,22),P.w0/(2*np.pi)])
    cur=[]
    for f in freq:
        q=P.response(2j*np.pi*f);a=P.response(2j*np.pi*f,False);cur.append([float(f),q.real,q.imag,a.real])
    st=np.sum(P.force,axis=0);rad=np.sum(P.rad,axis=0)
    # Hydrostatic gravitational force scale on actual profile.
    from validation.rkte_internal13.transport_campaign import core_interp,MSKM,CONV
    rc,it,calc=core_interp('npemu_129');mass,n,nu,p,*_=calc(z['r']);B=1-2*mass*MSKM/z['r'];g=(mass*MSKM+4*np.pi*z['r']**3*p*CONV)/(z['r']**2*B)
    grav=CK*np.sqrt(B)*P.h*g
    rec=dict(name=name,N=N,frequency=P.w0/(2*np.pi),I=P.I,retarded=[zz.real,zz.imag],fixed=[fr.real,fr.imag],root=P.root(),static_checks=P.static_checks,local=P.local,max_rad_energy_fraction=float(max(rad[:,0]/P.h)),max_rad_pressure_fraction=float(max(rad[:,2]/p)),max_force_gravity=float(max(abs(st[:,1])/grav)),static_energy=float((P.V*P.al**2)@st[:,0]),curves=cur)
    np.savez_compressed(name+'_force.npz',r=z['r'],E=P.E,force=P.force,stress=P.rad,h=P.h,gravity=grav,beta=P.b,alpha=P.al,volume=P.V,velocity_response_raw=raw,velocity_response=mom,delta_f=df,velocity_source=P.beta_source,local_J=P.J)
    out.append(rec);Path('force_results.json').write_text(json.dumps(out,indent=2));print('FORCE',json.dumps({k:v for k,v in rec.items() if k not in ['curves','local','static_checks']}),flush=True)
    print('LOCAL',json.dumps(P.local),flush=True);print('MOMENTUM',[(v['sp'],v['momentum_res']) for v in P.static_checks],flush=True)
if __name__=='__main__':main()
