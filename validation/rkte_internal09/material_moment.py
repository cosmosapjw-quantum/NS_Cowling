"""Independent steady-shear moment constraint on same archived G30M GFZ sweep.
The plateau envelope is an engineering hypothesis, not a confidence region.
"""
import numpy as np,zipfile,json
from pathlib import Path
from scipy.optimize import linprog
def blocks(z,k):
 out=[]
 for b in z.read(k).decode('latin1').split('Data Series Information'):
    name=next((l.split(';;;')[-1] for l in b.splitlines() if l.startswith('Name:;;;')),None)
    if not name:continue
    a=[]
    for l in b.splitlines():
       v=l.split(';')
       if len(v)>=4 and v[0].isdigit():
          try:a.append(list(map(float,v[1:4])))
          except ValueError:continue
    if a:out.append((name,np.array(a)))
 return out
def matrix(omega,lam):
 x=omega[:,None]/lam
 return np.vstack([np.c_[x*x/(1+x*x),np.zeros(len(omega))],np.c_[x/(1+x*x),omega]])
def main():
 with zipfile.ZipFile(Path.home()/'research_runs/RKTE_INTERNAL08_20261130/data/GFZ_Rudolf2016.zip') as z:
    fs=blocks(z,next(k for k in z.namelist() if k.endswith('G30M_GFZ_Frequency Sweep_.csv')))
    c=next(a for k,a in blocks(z,next(k for k in z.namelist() if k.endswith('CSR_ALL_FlowCurve Data_.csv'))) if k=='CSR G30M GFZ')
 a=fs[0][1];y=np.r_[a[:,1],a[:,2]];p=c[(c[:,0]>=1e-5)&(c[:,0]<=1e-3),2];lo,hi=min(p),max(p)
 out=[]
 for lmin in [1e-2,1e-4,1e-8]:
    lam=np.geomspace(lmin,1e5,176)
    D=matrix(a[:,0],lam)/y[:,None]
    eta=np.r_[1/lam,1.]
    # rescale coefficients by both oscillatory and viscosity moment for conditioning
    scale=np.maximum(np.max(abs(D),axis=0),eta/hi);D=D/scale;E=eta/scale/hi
    cons=np.r_[D,-D];rhs=np.r_[np.full(len(y),1.02),np.full(len(y),-.98)]
    def bounds(obj,joint):
       A=cons if not joint else np.r_[cons,E[None,:],-E[None,:]]
       b=rhs if not joint else np.r_[rhs,1.,-lo/hi]
       o=obj/scale;os=max(abs(o).max(),1e-300);ans=[]
       for sign in [1,-1]:
          r=linprog(sign*o/os,A_ub=A,b_ub=b,bounds=(0,None),method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
          if not r.success:ans.append(dict(status=r.status,message=r.message));continue
          x=r.x/scale;ans.append(dict(value=float(obj@x),max_relative=float(max(abs(D@r.x-1))),eta=float(eta@x),min_weight=float(x.min())))
       return ans
    rec=dict(rate_min=lmin,eta_joint=bounds(eta,True),transient=[])
    for t in [.001,.01,.1,1.,10.,100.,1000.]:
       g=np.r_[np.exp(-lam*t),0.]
       rec['transient'].append(dict(t=t,free=bounds(g,False),joint=bounds(g,True),universal=float(hi/(np.e*t))))
    # minimax with independent moment envelope and all FS1 rows
    A=np.r_[np.c_[D,-np.ones(len(y))],np.c_[-D,-np.ones(len(y))],np.r_[E,0.][None,:],np.r_[-E,0.][None,:]]
    b=np.r_[np.ones(len(y)),-np.ones(len(y)),1.,-lo/hi]
    z=linprog(np.r_[np.zeros(len(scale)),1.],A_ub=A,b_ub=b,bounds=(0,None),method='highs')
    if z.success:
       w=z.x[:-1]/scale;rec['joint_minimax']=float(z.x[-1]);rec['minimax_eta']=float(eta@w);rec['held']={}
       for k,b in fs[1:]:
          yy=np.r_[b[:,1],b[:,2]];r=matrix(b[:,0],lam)@w/yy-1
          rec['held'][k]=dict(rms=float(np.sqrt(np.mean(r*r))),max=float(max(abs(r))))
    else:rec['joint_minimax']=None;rec['message']=z.message
    out.append(rec)
 Path('material_moment_results.json').write_text(json.dumps(dict(lo=float(lo),hi=float(hi),N=len(y),cases=out),indent=2))
 print(json.dumps(dict(lo=float(lo),hi=float(hi),cases=out)),flush=True)
if __name__=='__main__':main()
