"""High angular/radial and weighting probe at exact LFA C=.15/.165."""
import json,os,time,math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq,minimize_scalar
from compose_modes.rotating_modes import *
from compose_modes.background import solve_background
A=Path(__file__).parent
out={"scope":"local leading-order axial-led fits; not O3 or independent source profile arrays","rows":[]}
def write(): (A/"g21_cutoff_probe.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
def one(c,L,n,br,weight,nsamp):
 x=.5*(1-np.cos(np.pi*(np.arange(nsamp)+.5)/nsamp))
 p=Pencil(c,2,L,n,x,weighting=weight)
 f=lambda k:p.fit(k)[0]
 res=minimize_scalar(f,bounds=br,method="bounded",options={"xatol":2e-12,"maxiter":80})
 k=float(res.x);er,v,rank=p.fit(k)
 y=.5*(1-np.cos(np.pi*(np.arange(nsamp+3)+.27)/(nsamp+3)))
 t=Pencil(c,2,L,n,y,weighting="physical",project=False);checks=t.validate(k,v)
 tail=Pencil(c,2,L+2,n,y,weighting="physical",project=False);padded=np.zeros(tail.cols)
 for key in p.fields:padded[tail.sl[key]]=v[p.sl[key]]
 tailres=tail.validate(k,padded)
 pr=p.profile(v,np.linspace(.0,1.,101))
 return dict(kappa=k,residual=er,rank=rank,fit_calls=int(res.nfev)+1,offgrid=max(checks.values()),
             omitted_max=max(v for a,v in tailres.items() if int(a.split(":")[1])>L),
             profiles={str(key):a.tolist() for key,a in pr.items()},x=np.linspace(0,1,101).tolist())
for target in [.15,.165]:
 e=RestMassPolytrope(160.7001460058232)
 h=brentq(lambda h:solve_background(e,central_h=h,rtol=3e-11,max_step_h=.004).compactness-target,.18,.4,xtol=1e-12)
 b=solve_background(e,central_h=h,rtol=1e-11,max_step_h=.002)
 c=SlowRotationBackground.solve(b,rtol=2e-11,step=.02)
 for branch,br,ref in [("r",(.56,.62),.5907 if target==.15 else .5796),("i",(.395,.46),.4313 if target==.15 else .4206)]:
  for L,n,wt,m in [(10,16,"physical",32),(14,16,"physical",40),(18,16,"physical",40),(14,22,"physical",52),(14,16,"column_row",40)]:
   try:
    z=one(c,L,n,br,wt,m);r=dict(C=b.compactness,central_h=h,branch=branch,L=L,n=n,weight=wt,samples=m,reference=ref,relative=abs(z["kappa"]/ref-1),**z)
   except (ValueError,np.linalg.LinAlgError) as ex:r=dict(C=b.compactness,branch=branch,L=L,n=n,weight=wt,error=repr(ex))
   out["rows"].append(r);write();print({k:v for k,v in r.items() if k not in ("profiles","x")},flush=True)
