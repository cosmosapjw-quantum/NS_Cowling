import json,time,numpy as np
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from compose_eos.rkte_nc_ray import solve_ray
from run_nc import build
def worker(a):
    tag,case,sp,order=a;z=np.load(tag+'.npz');j=z['D'][:,:,sp,0];chi=z['D'][:,:,sp,1];K=z['K']
    if case!='DU':j=j+z['U'][:,:,sp,0];chi=chi+z['U'][:,:,sp,1]
    if case!='iso':K=np.zeros_like(K)
    t=time.perf_counter();J,F,cc,sc,o=solve_ray(z['A'],z['V'],z['alpha'],z['E'],z['w'],j,chi,K,order)
    o.update(sp=sp,seconds=time.perf_counter()-t)
    return J,F,cc,sc,o
def run(tag,case,order=6):
    name=tag+'_ray_'+case+f'_B{order}'
    with ProcessPoolExecutor(max_workers=4) as pool:out=list(pool.map(worker,[(tag,case,sp,order) for sp in range(4)]))
    np.savez_compressed(name+'.npz',mean=np.array([z[0] for z in out]),F=np.array([z[1] for z in out]),cc=np.array([z[2] for z in out]),sc=np.array([z[3] for z in out]))
    r=dict(name=name,tag=tag,case=case,order=order,total_energy=sum(z[-1]['energy'] for z in out),energy=[z[-1]['energy'] for z in out],species=[z[-1] for z in out])
    Path(name+'.json').write_text(json.dumps(r,indent=2));print('RAY',name,r['total_energy'],[(z['iterations'],z['residual'],z['energy_balance_relative'],z['volume_relative']) for z in r['species']],flush=True)
    return r
if __name__=='__main__':
    out=[]
    for N,EO,c,o in [(16,3,'DU',6),(32,3,'DU_MU',6),(16,3,'iso',6),(32,3,'iso',6),(64,3,'iso',6),(128,3,'iso',6),(64,4,'iso',6),(64,3,'iso',10)]:
        tag=build(N,EO);r=run(tag,c,o);out.append(r);Path('ray_campaign.json').write_text(json.dumps(out,indent=2))
