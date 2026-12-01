import json,time,numpy as np
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from transport_campaign import run,core_interp,MI,transport,MSKM
from scipy.special import expit
from compose_eos.rkte_spectral_urca import nodes
from scipy.optimize import brentq
def main():
    out=[]
    with ProcessPoolExecutor(max_workers=8) as pool:
        for N,EO,tail in [(64,8,False),(128,8,False),(128,12,True)]:
            r=run('npemu_129',N,4,EO,pool,cluster=True,tail=tail);out.append(r)
            Path('boundary_results.json').write_text(json.dumps(out,indent=2))
    rc,it,calc=core_interp('npemu_129');energies=[3.8,11.,17.6,23.65];result=[]
    for N in [12,24]:
        r,w=nodes(np.linspace(0,rc,N+1),4);mass,n,nu,p,T,Yp,Ye,Ymu=calc(r);B=1-2*mass*MSKM/r;m=MI(np.c_[T,np.log(n),Yp]);v=[]
        for E in energies:
            kap=np.array([transport(ni,yp,ti,E*np.exp(-ni0),mi,24) for ni,yp,ti,ni0,mi in zip(n,Yp,T,nu,m)])
            v.append(float(np.dot(w,kap/np.sqrt(B))))
        result.append(dict(N=N,Einf=energies,tau_NC=v));print('NC',result[-1],flush=True)
    Path('nc_diagnostic.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
