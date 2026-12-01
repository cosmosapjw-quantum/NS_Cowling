import json,numpy as np
from pathlib import Path
from compose_eos.rkte_nc_transport import nc_kernel,CK
from compose_eos.rkte_neutrino_kinetics import transport
from compose_eos.rkte_nc_cell import decompose,memory
from validation.rkte_internal13.transport_campaign import MI
out=[]
for N,EO in [(32,3),(32,4)]:
 z=np.load(f'N{N}_E{EO}_A16_O20.npz');E=z['E'];w=z['w']
 for i in [0,16]:
    n,T,yp,al=[z[k][i] for k in ['n','T','Yp','alpha']];m=MI([T,np.log(n),yp]).ravel()
    K,g,db=nc_kernel(n,yp,T,m,E/al,w/al,32,32)
    k0=z['K'][i];g0=z['g'][i];t0=np.sum(k0*(1-g0),1)/CK;t1=np.sum(K*(1-g),1)/CK
    a=[]
    for e in [3.8,11.,17.6,23.65]:
        j=int(np.argmin(abs(E-e)));ref=transport(n,yp,T,E[j]/al,m,32)
        a.append(dict(Einf=float(E[j]),continuous=float(ref),discrete=float(t0[j]),refined_kernel=float(t1[j]),grid_error=float(t1[j]/ref-1),angular_response_error=float(t0[j]/t1[j]-1)))
    out.append(dict(N=N,EO=EO,n=float(n),T=float(T),sample=a,kernel_db=db))
    print('OPACITY',N,EO,i,[(v['Einf'],v['grid_error'],v['angular_response_error']) for v in a],flush=True)
res=[]
z=np.load('N32_E3_A16_O20.npz')
for i in [0,16]:
 a=np.load(f'cell_nc_{i}.npz');A=a['GCC'][:3,:3];B=a['G'][:3,:3];d0=decompose(a['GCC']);d1=decompose(a['G']);r=[]
 for f in [2526.4,2526.4/z['alpha'][i]]:
    x=memory(*d0,1j*2*np.pi*f);y=memory(*d1,1j*2*np.pi*f)
    r.append(dict(f=float(f),CC_norm=float(np.linalg.norm(x,2)),CC_NC_norm=float(np.linalg.norm(y,2)),difference_common_norm=float(np.linalg.norm(y-x,2)/np.linalg.norm(A,2)),norm_ratio=float(np.linalg.norm(y,2)/np.linalg.norm(x,2))))
 res.append(dict(n=float(z['n'][i]),lapse=float(z['alpha'][i]),A_CC=float(np.linalg.norm(A,2)),A_CC_NC=float(np.linalg.norm(B,2)),response=r))
Path('crosschecks.json').write_text(json.dumps(dict(opacity=out,memory=res),indent=2));print('MEMORY',json.dumps(res),flush=True)
