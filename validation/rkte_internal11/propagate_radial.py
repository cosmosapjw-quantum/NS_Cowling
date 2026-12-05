import numpy as np,json
from pathlib import Path
from compose_eos.rkte_radial_momentum import System,CK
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
