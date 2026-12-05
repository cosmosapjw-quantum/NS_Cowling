import importlib.util,json,numpy as np
from pathlib import Path
from compose_eos.rkte_spectral_urca import spectral
from compose_eos.rkte_collision_cell import gram_generator,stable_effective,effective_matter
from transport_campaign import state,M
spec=importlib.util.spec_from_file_location('compose_eos._spectral_original','spectral_original.py')
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
rel=[];beta=[];mem=[]
for f in ['cell_1.npz','cell_2.npz']:
    z=np.load(f);i=int(f[5])-1;p=json.load(open('cell_results.json'))[i];n=p['n'];T=p['T'];y=[p['Ye'],p['Ymu']]
    b=M.matter(n,T,*y);beta.append(max(abs(b['mu_e']),abs(b['mu_mu'])))
    for m,mu,a in state(n,T,*y,True):
        for sign in [-1,1]:
            for E in [2*T,4*T,8*T,14*T,22*T]:
                old=np.array(mod.spectral(T,m,mu,a,E,sign,4,48.,True)[:2]);new=np.array(spectral(T,m,mu,a,E,sign,4,48.,True)[:2])
                rel.append(float(np.max(abs(old-new)/np.maximum(np.maximum(abs(old),abs(new)),1e-250))))
    G,B,c,Q,Qi,d=gram_generator(T,z['H'],z['Es'],z['a'],z['flavor'],z['sign'],z['J'],z['C'])
    vals=[]
    for escape in [0.,1e3,1e5]:
        G,B,*_=gram_generator(T,z['H'],z['Es'],z['a'],z['flavor'],z['sign'],z['J'],z['C'],escape)
        for freq in [0.,1.,2526.4,1e7]:
            s=stable_effective(B,2*np.pi*freq,escape);r=effective_matter(G,2*np.pi*freq)
            vals.append(dict(escape=escape,freq=freq,norm_ratio=float(np.linalg.norm(s,2)/np.linalg.norm(G[:3,:3],2)),difference_normalized=float(np.linalg.norm(s-r,2)/np.linalg.norm(G[:3,:3],2)),min_Hermitian=float(np.linalg.eigvalsh((s+s.conj().T)/2)[0])))
    mem.append(dict(n=n,active=int(np.count_nonzero(z['J']+z['C'])),bins=len(z['J']),vals=vals))
out=dict(spectral_cases=len(rel),max_relative=max(rel),max_beta_res=max(beta),cell=mem)
assert max(rel)<1e-10 and max(beta)<1e-7
Path('source_parity.json').write_text(json.dumps(out,indent=2));print(json.dumps(out))
