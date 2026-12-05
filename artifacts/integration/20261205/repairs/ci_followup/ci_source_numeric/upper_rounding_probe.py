from pathlib import Path
import sys,runpy,numpy as np,math,json,hashlib,os
R=Path("/home/cosmosapjw/ns_cowling_wt/integration_main_20261205");D=Path(str(R)+"_state/ci_source_numeric")
sys.path[:0]=[str(R/"python_frontend"),str(R)]
from compose_eos import stellar_background as bg,stellar_sharp as sh
t=runpy.run_path(str(R/"python_frontend/tests/production/test_native_source_state.py"))
class NP:
 def __init__(self,direction):self.direction=direction
 def __getattr__(self,k):return getattr(np,k)
 def exp(self,x):
  v=math.exp(float(x))
  return v if self.direction==0 else np.nextafter(v,math.inf if self.direction>0 else 0.)
rows=[]
targets={"M2":1.2294645398683282e-8,"M3":8.866133414858056e-9,"smooth":3.7107474314699476e-8}
for name in ["M2","M3","smooth"]:
 e,digest=t["load"](name);n=t["NativeSourceEOS"](e);cuts=e.break_h;rng=np.random.default_rng(4202)
 h=np.unique(np.r_[cuts,np.nextafter(cuts,0),np.nextafter(cuts,np.inf),.5*(cuts[:-1]+cuts[1:]),rng.uniform(0,e.h_max,257),np.geomspace(1e-20,e.h_surface_anchor,50)])
 h=h[(h>e.h_bridge_end)&(h<=e.h_max)]
 got,reg=n.evaluate_many(h)
 for direction in [-1,0,1]:
  try:
   bg.np=sh.np=NP(direction)
   ref=np.array([[e.state_at_enthalpy(float(q))[key] for key in t["KEYS"]] for q in h]).T
  finally:bg.np=sh.np=np
  errs=np.divide(abs(got-ref),abs(ref),out=np.zeros_like(ref),where=ref!=0)
  j=int(np.argmin(abs(errs[4]-targets[name])));mu=float(e.a*math.exp(float(h[j])));alt=float(e.a*NP(direction).exp(float(h[j])))
  arr=getattr(e,"_mu_search",e.barotrope.upper_mu)
  row=dict(source=name,direction_ulp=direction,max_relative=errs.max(axis=1).tolist(),worst_h=float(h[j]),native=got[:,j].tolist(),python=ref[:,j].tolist(),region=int(reg[j]),mu_native=mu,mu_reference=alt,native_piece=int(np.searchsorted(arr,mu,side="right")-1),reference_piece=int(np.searchsorted(arr,alt,side="right")-1),oracle_same_native_coordinate=t["oracle"](e,n,float(h[j])).tolist())
  rows.append(row);print(json.dumps(row),flush=True)
(D/"upper_rounding_probe.json").write_text(json.dumps(rows,indent=2)+"\n")
