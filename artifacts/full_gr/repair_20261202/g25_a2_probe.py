"""A2(a) fluid-only table reconstruction. Fixed background samples reused by frequency solves.
No historical exact EOS or elastic (b) claim."""
import os,sys,math,json
from pathlib import Path
import numpy as np
from scipy.optimize import root
from compose_modes.background import solve_background
from compose_modes.axial import AxialOperator
from compose_modes.exterior import ExteriorProblem,line_distance
from compose_modes.operators import C_KM
sys.path.insert(0,"artifacts/full_gr/G25")
from reference_probe import RNSPressureTable
S=Path(os.environ["REPAIR_SCRATCH"])
b=solve_background(RNSPressureTable(S/"tables/rns_source_eos_eosA"),
 central_h=RNSPressureTable(S/"tables/rns_source_eos_eosA").central_h_for_rho(4.110e15),max_step_h=.003)
out=dict(background=b.summary(),source="SA Table 2 A2(a); approximate RNS table, not DH splice",reference_Hz=9107.043,reference_tau_s=72.028558e-6,rows=[])
seed=(2*math.pi*out["reference_Hz"]-1j/out["reference_tau_s"])*b.radius_km/C_KM
for N,method in ((512,"collocation"),(1024,"collocation"),(2048,"collocation"),(2048,"contour")):
 op=AxialOperator(b,2);ext=ExteriorProblem.from_background(b,2,"axial")
 x0=.002; xs=np.geomspace(x0,1.,N+1); mids=(xs[:-1]+xs[1:])/2
 co=np.array([op.coeff(float(x),side="interior" if x==1 else None) for x in xs])
 cm=np.array([op.coeff(float(x)) for x in mids]);calls=0
 def inner(w):
  a=op.center_coefficient(w*C_KM/b.radius_km);y=np.array([1+a*x0*x0,2*a*x0],complex)
  def f(x,y,c):
   F,V,reg,gL=c
   return np.array([y[1],-(6/x+gL)*y[1]+(reg-w*w/F**2-3*gL/x)*y[0]])
  for j,h in enumerate(np.diff(xs)):
   p=f(xs[j],y,co[j]);q=f(mids[j],y+h*p/2,cm[j]);r=f(mids[j],y+h*q/2,cm[j]);s=f(xs[j+1],y+h*r,co[j+1])
   y+=h*(p+2*q+2*r+s)/6
  return op.to_master(1.,y,co[-1])
 def lines(w):
  om=w*C_KM/b.radius_km
  r=ext.collocation(om,b.radius_km,theta=1.6,points=128) if method=="collocation" else ext.contour(om,b.radius_km,theta=1.6,rtol=1e-10,budget=20000)
  v=np.asarray(r["state"],complex).copy();v[1]/=b.compactness
  return inner(w),v
 def fun(t):
  global calls
  calls+=1
  if calls>24:raise RuntimeError("repair root call cap")
  a,c=lines(complex(*t));z=np.linalg.det(np.stack([a/np.linalg.norm(a),c/np.linalg.norm(c)]))
  return [z.real,z.imag]
 try:
  z=root(fun,[seed.real,seed.imag],tol=1e-9,options={"maxfev":20});w=complex(*z.x)
  a,c=lines(w);mis=line_distance(a,c);om=w*C_KM/b.radius_km
  f=om.real/(2*math.pi);tau=-1/om.imag
  row=dict(N=N,method=method,success=bool(z.success),calls=calls,w=[w.real,w.imag],frequency_Hz=f,tau_s=tau,
      frequency_relative=abs(f/out["reference_Hz"]-1),tau_relative=abs(tau/out["reference_tau_s"]-1),mismatch=mis,
      background_samples=op.background_samples,interior_RK_rhs=4*N*(calls+1),exterior_evaluations=ext.evaluations)
  if mis<1e-7 and abs(w-seed)<.01:seed=w
 except Exception as ex:row=dict(N=N,method=method,error=repr(ex),calls=calls)
 out["rows"].append(row);print(row,flush=True)
 Path(__file__).with_name("g25_a2_probe.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
