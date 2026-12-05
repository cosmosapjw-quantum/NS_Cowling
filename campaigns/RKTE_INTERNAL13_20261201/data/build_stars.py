import numpy as np,json,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from compose_eos.rkte_multilepton import *
from compose_eos.rkte_lagrangian_star import star,match,MSKM
R=json.load(open('beta_slices.json'));A=np.load('sfho_slices.npy');M=BaryonFit(R,A)
def job(a):
 n,s,m=a
 return M.isentrope(n,s,m)
def main():
 t=time.perf_counter();out=json.load(open("stellar_results.json"))
 # keep one common s and two resolutions; no low-temperature extrapolation.
 for m in [True]:
  for N in [65,129]:
   ns=np.geomspace(.16,.94,N);s=.08
   with ProcessPoolExecutor(max_workers=8) as pool: core=list(pool.map(job,[(n,s,m) for n in ns]))
   tag=f'{"npemu" if m else "npe"}_{N}';Path(tag+'_core.json').write_text(json.dumps(core))
   B=EquilibriumBarotrope(R,A,core,s,m)
   seq=[]
   for nc in np.linspace(.3,.9,13):
    z=star(B,nc,lambda a:s,nprofile=3);seq.append({k:v for k,v in z.items() if k!='profile'})
   z=match(B,2.1,lambda a:s,bracket=(.3,.9),rtol=1e-9,max_step=.09,nprofile=801)
   p=z['profile'];np.savez_compressed(tag+'.npz',profile=p,core=np.array([[r[k] for k in ['n','T','Yp','Ye','Ymu','e','p']] for r in core]))
   n=np.geomspace(.16,.90,2001);h=1e-5
   a=np.array([B.scalar(x*np.exp(h),s) for x in n]);b=np.array([B.scalar(x*np.exp(-h),s) for x in n])
   cs=(a[:,1]-b[:,1])/(n*np.exp(h)*a[:,0]-n*np.exp(-h)*b[:,0])
   rec=dict(tag=tag,muons=m,N=N,star={k:v for k,v in z.items() if k!='profile'},center=p[0].tolist(),cs2_min=float(cs.min()),cs2_max=float(cs.max()),max_beta_res=max(abs(r['affinity']) for r in core),sequence=seq)
   out.append(rec);Path('stellar_results.json').write_text(json.dumps(out,indent=2));print('STAR',json.dumps({k:v for k,v in rec.items() if k!='sequence'}),flush=True)
 print('DONE',time.perf_counter()-t,flush=True)
if __name__=='__main__':main()
