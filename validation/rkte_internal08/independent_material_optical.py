import numpy as np,json,zipfile,tarfile,hashlib
from scipy.optimize import nnls,linprog
from pathlib import Path
def blocks(z,k):
    txt=z.read(k).decode('latin1');out=[]
    for block in txt.split('Data Series Information'):
        name=next((l.split(';;;')[-1] for l in block.splitlines() if l.startswith('Name:;;;')),None)
        if name is None:continue
        a=[]
        for l in block.splitlines():
            v=l.split(';')
            if len(v)>=4 and v[0].isdigit():
                try:a.append(list(map(float,v[1:4])))
                except ValueError:continue
        if a:out.append((name,np.array(a)))
    return out
def mat(om,lam):
    x=om[:,None]/lam;return np.vstack([np.c_[x*x/(1+x*x),np.zeros(len(om))],np.c_[x/(1+x*x),om]])
def score(a,p):
    y=np.r_[a[:,1],a[:,2]];z=(p-y)/y;return dict(RMS=float(np.sqrt(np.mean(z*z))),maxabs=float(max(abs(z))),n=len(z))
with zipfile.ZipFile('GFZ_Rudolf2016.zip') as z:
    f=next(k for k in z.namelist() if k.endswith('G30M_GFZ_Frequency Sweep_.csv'))
    csr=next(k for k in z.namelist() if k.endswith('CSR_ALL_FlowCurve Data_.csv'))
    fs=blocks(z,f);c=next(a for k,a in blocks(z,csr) if k=='CSR G30M GFZ')
a_train=fs[0][1];y=np.r_[a_train[:,1],a_train[:,2]]
fits=[];curves=[]
for lo in [1e-2,1e-4,1e-8]:
    lam=np.geomspace(lo,1e5,176);A=mat(a_train[:,0],lam);B=A/y[:,None];sc=np.maximum(abs(B).max(axis=0),1e-20);D=B/sc
    res=linprog(np.r_[np.zeros(len(sc)),1.],A_ub=np.r_[np.c_[D,-np.ones(len(y))],np.c_[-D,-np.ones(len(y))]],b_ub=np.r_[np.ones(len(y)),-np.ones(len(y))],bounds=(0,None),method='highs')
    if not res.success:raise RuntimeError(res.message)
    delta=max(.02,float(res.x[-1])*1.1);coef,err=nnls(D,np.ones(len(y)),maxiter=20000);w=coef/sc
    ob=np.r_[1/lam,1]/sc;obsc=ob/np.max(ob)
    b=np.r_[np.ones(len(y))*(1+delta),np.ones(len(y))*(-1+delta)]
    def extrem(sign):
        rr=linprog(sign*obsc,A_ub=np.r_[D,-D],b_ub=b,bounds=(0,None),method='highs')
        if not rr.success:return dict(success=False,message=rr.message)
        return dict(success=True,eta=float(ob@rr.x),max_res=float(max(abs(D@rr.x-1))))
    rec=dict(lo=lo,minimax=float(res.x[-1]),delta=delta,eta_NNLS=float(np.r_[1/lam,1]@w),eta_lower=extrem(1),eta_upper=extrem(-1),scores={k:score(a,mat(a[:,0],lam)@w) for k,a in fs})
    fits.append(rec)
    if lo==1e-4:
        for k,a in fs:
            curves.append(dict(name=k,omega=a[:,0].tolist(),Gp=a[:,1].tolist(),Gpp=a[:,2].tolist(),prediction=(mat(a[:,0],lam)@w).tolist()))
    np.savez_compressed(f'GFZ_fit_{lo:g}.npz',lam=lam,weights=w)
mask=(c[:,0]>=1e-5)&(c[:,0]<=.001)
out=dict(source='doi:10.5880/GFZ.4.1.2016.001, G30M GFZ, 23 C, FS1 train, FS2/3 repeat; CSR separate test, not claimed same aliquot',fits=fits,csr=c.tolist(),plateau_median=float(np.median(c[mask,2])),plateau_min=float(min(c[mask,2])),plateau_max=float(max(c[mask,2])),plateau_count=int(mask.sum()),curves=curves)
Path('GFZ_results.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items() if k not in ['curves','csr']}))
with tarfile.open('J0437_XPSI_headline.tar.gz') as z:
    k=next(m for m in z.getmembers() if m.name.endswith('mrsamples_post_equal_weights.dat') and '/._' not in m.name)
    a=np.loadtxt(z.extractfile(k)); assert a.shape[1]==2
    M,R=a.T;rg=1.4766250385*M;u=2*rg/R;g=np.sqrt(1-u);b=R/g
    def q(x):return np.quantile(x,[.16,.5,.84]).tolist()
    samples=[]
    for p in [.16,.5,.84]:
        j=np.argmin(abs(u-np.quantile(u,p)));samples.append(dict(p=p,M=float(M[j]),R=float(R[j]),u=float(u[j]),b=float(b[j]),g=float(g[j])))
    out=dict(n=len(a),member=k.name,member_sha256=hashlib.sha256(z.extractfile(k).read()).hexdigest(),M=q(M),R=q(R),compactness_2GM_Rc2=q(u),g=q(g),b=q(b),samples=samples)
    Path('J0437_posterior_summary.json').write_text(json.dumps(out,indent=2));print(json.dumps(out))
