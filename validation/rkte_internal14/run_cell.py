import numpy as np,json
from pathlib import Path
from scipy.special import expit
from scipy.linalg import eigh
from compose_eos.rkte_nc_transport import phase_density,nc_kernel,mu_spectrum
from compose_eos.rkte_collision_cell import gram_generator
from compose_eos.rkte_nc_cell import nc_columns,decompose,memory
from compose_eos.rkte_spectral_urca import spectral
from validation.rkte_internal13.transport_campaign import state,M,MI
from validation.rkte_internal13.cell_campaign import hessian
def main():
 z=np.load('N32_E3_A16_O20.npz');out=[]
 for i in [0,16]:
    n=float(z['n'][i]);y0=M.isentrope(n,.08,True);T=y0['T'];y=np.array([y0['Ye'],y0['Ymu']]);Yp=y.sum();al=float(z['alpha'][i]);E=z['E']/al;w=z['w']/al;a=w*phase_density(E)/n;N=len(E)
    H,_,hs=hessian(n,T,y)
    j=[];c=[]
    mstar=MI([T,np.log(n),Yp]).ravel()
    for l,(m,mu,aff) in enumerate(state(n,T,*y,True)):
      for s in [1,-1]:
       p=np.array([spectral(T,m,mu,aff,e,s,4,48.)[:2] for e in E])
       q,r,*_=mu_spectrum(n,T,Yp,y[l],mstar,m[-1],aff,E,s)
       jj=p[:,0]+q;j.extend(jj);c.extend(jj*np.exp(E/T))
    Es=np.tile(E,4);aa=np.tile(a,4);fl=np.repeat([0,0,1,1],N);sg=np.repeat([1,-1,1,-1],N)
    GCC,B,C,Q,Qi,den=gram_generator(T,H,Es,aa,fl,sg,np.array(j),np.array(c))
    K,g,db=nc_kernel(n,Yp,T,mstar,E,w)
    BNC,pdb=nc_columns(T,H,E,a,K,Q,den);G=GCC+BNC@BNC.T
    # both CC and NC satisfy the same conservation covectors
    err=float(np.linalg.norm(C@BNC)/max(np.linalg.norm(C)*np.linalg.norm(BNC),1e-300))
    # Independent directional derivative of exact pair scattering flux, including
    # temperature dependence fixed by detailed balance: perturb Fermi affinities
    # at fixed T (radiation-only block).
    f0=expit(-E/T);rng=np.random.default_rng(141+i);v=rng.normal(size=N);F=f0*(1-f0)
    def cfun(f):
        G=K.T*a[None,:]/a[:,None]
        return (1-f)*(G@f)-f*(K@(1-f))
    h=1e-5;fp=expit(-E/T+h*v);fm=expit(-E/T-h*v)
    rad=(cfun(fp)-cfun(fm))/(2*h)
    b0=(BNC@BNC.T)[3:3+N,3:3+N];pred=-(b0@(den[:N]*F*v))/den[:N]
    deriv=float(np.linalg.norm(rad-pred)/np.linalg.norm(pred))
    arr=[];summary={}
    for key,g0 in [('CC',GCC),('CC_NC',G)]:
       ev,W,S=decompose(g0);A=g0[:3,:3];norm=np.linalg.norm(A,2)
       freq=np.geomspace(1,1e7,81);v=[]
       for k in [0.,1e3,1e5]:
        for f in freq:
          zz=1j*2*np.pi*f;R=memory(ev,W,S,zz,k)
          v.append([k,f,float(np.linalg.norm(R,2)/norm),float(eigh((R+R.conj().T)/2,eigvals_only=True)[0])])
       rr=memory(ev,W,S,1j*2*np.pi*2526.4,0.)
       rr0=A-g0[:3,3:]@np.linalg.solve(g0[3:,3:]+1j*2*np.pi*2526.4*np.eye(len(ev)),g0[3:,:3])
       summary[key]=dict(Cmin=float(min(ev)),Cmax=float(max(ev)),static_rel=float(np.linalg.norm(S,2)/norm),norm2526=float(np.linalg.norm(rr,2)/norm),direct_rel=float(np.linalg.norm(rr-rr0,2)/norm),min_Herm=float(eigh((rr+rr.conj().T)/2,eigvals_only=True)[0]))
       arr.append(dict(key=key,curve=v))
    rec=dict(n=n,T=T,Ye=float(y[0]),Ymu=float(y[1]),H=H.tolist(),edges=int(BNC.shape[1]),conservation_rel=err,pair_db=float(pdb),kernel_db=float(db),derivative_rel=deriv,summary=summary,curves=arr)
    print('CELL',json.dumps({k:v for k,v in rec.items() if k!='curves'}),flush=True)
    out.append(rec)
    np.savez_compressed(f'cell_nc_{i}.npz',GCC=GCC,G=G,BNC=BNC,conservation=C,E=E,a=a,H=H)
 Path('cell_nc_results.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
