"""Independent direct finite beta checks and Lorentz moment oracle."""
import json,numpy as np
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from scipy.special import expit
from compose_eos.rkte_radiation_force import *
from compose_eos.rkte_neutrino_kinetics import transport
from compose_eos.rkte_spectral_urca import nodes
from validation.rkte_internal13.transport_campaign import MI
from run_moving_cell import rates_for

def check(i):
 z=np.load('N32_E3_A16_O20.npz');a=np.load('N32_M4_full_kernels.npz');f=np.load('N32_M4_full_stationary.npz')['f'][:,i];q=np.load('N32_M4_full_force.npz')['velocity_source'][:,i]
 n,T,yp,ye,ym,al=[z[k][i] for k in ['n','T','Yp','Ye','Ymu','alpha']];E,w=z['E']/al,z['w']/al;na=4
 W=np.repeat(w*phase_density(E)/na,na);ms=MI([T,np.log(n),yp]).ravel()
 res=[]
 for hh in [2e-4,1e-4]:
    arr=[]
    for beta in [hh,-hh]:
       K,db=angular_kernel(n,yp,T,ms,E,w,na,beta)
       v=[]
       for sp in range(4):
          j,c,ec=rates_for((n,T,ye,ym,beta,E,w,na,sp))
          v.append(collision(f[sp].ravel(),j,c,K,W))
       arr.append(np.array(v))
    v=(arr[0]-arr[1])/(2*hh)
    err=[float(np.linalg.norm(x-y)/max(np.linalg.norm(x),1e-300)) for x,y in zip(v,q)]
    mom=np.repeat(w*phase_density(E)*E/na,na)*np.tile(polar(na),len(E))
    er2=[float(abs(mom@(x-y))/max(abs(mom@x),1e-300)) for x,y in zip(v,q)]
    res.append(dict(h=hh,field_rel=err,momentum_rel=er2))
 print('DIRECT',i,res,flush=True);return dict(i=i,n=float(n),T=float(T),checks=res)
def lorentz_oracle():
    # Isotropic comoving production C'=exp(-E'/T), no blocking of outgoing
    # lab f=0. The exact untruncated integral of E^3 exp(-E/T) is 6 T^4.
    T=2.;E,w=nodes(np.array([0.,.5,1.,2.,4.,8.,16.,32.,64.,96.])*T,20)
    x,v=gauss(64);en=E[:,None];mu=x[None,:];W=w[:,None]*phase_density(en)*v[None,:]/2
    base=6*T**4/(2*np.pi**2*HC**3);out=[]
    for beta in [0.,.08,.3,-.6]:
       ep,mp,D=boost(en,mu,beta);C=D*np.exp(-ep/T)
       G0=np.sum(W*en*C);G1=np.sum(W*en*mu*C);gam=1/np.sqrt(1-beta**2)
       out.append(dict(beta=beta,G0=float(G0),G1=float(G1),energy_rel=float(abs(G0/(gam*base)-1)),momentum_rel=float(abs(G1-gam*beta*base)/(gam*base))))
    return out
def main():
    with ProcessPoolExecutor(max_workers=2) as p:d=list(p.map(check,[0,16]))
    z=dict(direct=d,lorentz=lorentz_oracle());Path('derivative_checks.json').write_text(json.dumps(z,indent=2));print('CHECKS',json.dumps(z),flush=True)
if __name__=='__main__':main()
