import numpy as np,json,sys
from pathlib import Path
from run_angular import build,stationary_all
from run_force import Port
if __name__=='__main__':
 N,M=int(sys.argv[1]),int(sys.argv[2]);name=build(N,M,True)
 if not Path(name+'_stationary.npz').exists():stationary_all(N,M,name)
 radial=json.load(open('radial_results.json'))['runs'][-1];P=Port(N,M,name,radial)
 q,raw,mom,df=P.response(1j*P.w0,True,True);f=P.response(1j*P.w0,False)
 st=np.sum(P.force,axis=0);rd=np.sum(P.rad,axis=0)
 rec=dict(name=name,N=N,M=M,retarded=[q.real,q.imag],fixed=[f.real,f.imag],root=P.root(),static_checks=P.static_checks,local=P.local,static_energy=float((P.V*P.al**2)@st[:,0]),max_rad_energy_fraction=float(max(rd[:,0]/P.h)))
 np.savez_compressed(name+'_force.npz',r=P.z['r'],force=P.force,stress=P.rad,beta=P.b,alpha=P.al,volume=P.V,h=P.h,velocity_response=mom,velocity_response_raw=raw,delta_f=df)
 Path(name+'_force_summary.json').write_text(json.dumps(rec,indent=2));print('REFINED',json.dumps({k:v for k,v in rec.items() if k not in ['static_checks','local']}),flush=True)
