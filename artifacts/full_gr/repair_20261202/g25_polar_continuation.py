"""Bounded full-GR polar solid/ocean matching *research probe*.
No DH or mode-count claim. G07 metric convention, G12 fluid frames.
Source KS 2411.03940v2 equations (33)-(41)."""
import math,json,numpy as np
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.optimize import root
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel
from compose_modes.lowfreq import AllVPolarMatching
from compose_modes.contours import SpectralWindow
from compose_modes.elastic_polar import polar_solid_block
from compose_modes.operators import C_KM
A=Path(__file__).parent
b=solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),completion="declared_analytic_to_zero"),central_h=.15,max_step_h=.01)
seed=.17153392682192117-6.928640655211625e-8j
out=dict(background=b.summary(),reference_fluid_k=[seed.real,seed.imag],rows=[],scope="local polar shell probe on synthetic analytic EOS; not source DH reference")
def put(row):
 out["rows"].append(row);(A/"g25_polar_continuation.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n");print(row,flush=True)
def solve(s,tol,method,k0):
 m=AllVPolarMatching(b,SpectralWindow(seed,.009,2,"polar"),rtol=tol,step=.018,method=method,center=.002,surface=5e-5,collocation_points=100)
 p=m.inside;qa=b.state_at_radius(.8*b.radius_km);qb=b.state_at_radius(.98*b.radius_km);ha=qa.h;hb=qb.h
 calls=0;used=0;last={}
 def matrix(k):
  nonlocal calls,used,last
  calls+=1
  if calls>20 or used>180000:raise RuntimeError("polar shell finite budget")
  if abs(k-seed)>=.009:raise RuntimeError("local disk exited")
  om=k*m.scale;w=p.frequency(om);I=p.low_center_basis(om,m.center*m.R)
  def fluid(h0,h1,y):
   sh=y.shape
   def fun(h,v):
    nonlocal used
    used+=sh[1]
    if used>180000:raise RuntimeError("operator cap")
    q=b.state_at_enthalpy(float(h));z=p.low_scaled(q,w,v.reshape(sh))[0]
    return (-z/(q.r_km*q.dPhi_dr)).reshape(-1)
   a=solve_ivp(fun,(h0,h1),y.reshape(-1),method="DOP853",rtol=tol,atol=tol*1e-3,max_step=b.central_h*.018)
   if not a.success:raise ValueError(a.message)
   return a.y[:,-1].reshape(sh)
  I=fluid(m.hi,ha,I)
  E=np.zeros((6,3),complex);E[0,:2]=I[0];E[1,:2]=I[1];E[3,:2]=I[2];E[2,:2]=p.low_scaled(qa,w,I)[1];E[4,2]=1
  def solid(h,v):
   nonlocal used
   used+=3
   if used>180000:raise RuntimeError("operator cap")
   q=b.state_at_enthalpy(float(h));return (-polar_solid_block(2,w,p.q(q),s,v.reshape(6,3))[0]/(q.r_km*q.dPhi_dr)).reshape(-1)
  a=solve_ivp(solid,(ha,hb),E.reshape(-1),method="DOP853",rtol=tol,atol=tol*1e-3,max_step=(ha-hb)/32)
  if not a.success:raise ValueError(a.message)
  F=a.y[:,-1].reshape(6,3)
  O,raw=m.surface_basis_V(om);O=fluid(m.hs,hb,O)
  G=np.vstack([O[0],O[1],p.low_scaled(qb,w,O)[1],O[2]])
  master=np.column_stack([p.surface_state_to_master(raw[:,j],om) for j in range(3)])
  if method=="compactified_collocation":ext=m.ext.collocation(om,b.radius_km,theta=m.theta,points=100,scale=m.L)
  else:ext=m.ext.contour(om,b.radius_km,theta=m.theta,rtol=tol*.1,budget=10000)
  v=ext["state"].copy();v[1]/=b.compactness
  wedge=master[0]*v[1]-master[1]*v[0]
  B=np.zeros((6,6),complex);B[:4,:3]=F[:4];B[:4,3:]=-G;B[4,:3]=F[5]*s;B[5,3:]=wedge
  # Scale the traction row by ratio to avoid declaring small mu a nullity.
  B[4]/=s
  sc=np.linalg.norm(B,axis=0);M=B/sc
  last=dict(B=B,M=M,sc=sc,F=F,G=G,E=E,master=master,v=v,solid_evals=a.nfev,inner_fluid=I,outer_fluid=O,w=w)
  return M
 try:
  def f(t):
   M=matrix(complex(*t));z=np.linalg.det(M)
   return [z.real,z.imag]
  r=root(f,[k0.real,k0.imag],tol=3e-9,options={"maxfev":16})
  k=complex(*r.x);M=matrix(k);u,sv,vh=np.linalg.svd(M);a=vh[-1].conj()/last["sc"]
  err=float(np.linalg.norm(last["B"]@a)/(np.linalg.norm(last["B"])*np.linalg.norm(a)))
  om=k*m.scale
  z=last["F"]@a[:3];g=last["G"]@a[3:];den=max(np.linalg.norm(z[:4]),np.linalg.norm(g),1e-300)
  # In the KS algebraic normalization total normal traction is x^2 e^-Phi X+T1.
  # Check both endpoints with independently evaluated fluid pressure.
  traction=[]
  for q,svv,fv in [(qa,last["E"]@a[:3],last["inner_fluid"]@a[:2]),(qb,z,last["outer_fluid"]@a[3:])]:
   x=q.r_km/b.radius_km;w=last["w"]
   _,X,T1,H2=polar_solid_block(2,w,p.q(q),s,svv)
   Xf=p.Hc*p.low_scaled(q,w,fv)[2]
   Z=x*x*np.exp(-q.Phi)*X+T1;Zf=x*x*np.exp(-q.Phi)*Xf
   traction.append(dict(x=x,total_normal_rel=float(abs(Z-Zf)/max(abs(Z),abs(Zf),1e-300)),
      X_discontinuity_relative=float(abs(X-Xf)/max(abs(X),abs(Xf),1e-300)),scaled_T2_abs=float(abs(svv[5]))))
  put(dict(traction=traction,ratio=s,rtol=tol,method=method,root_success=bool(r.success),k=[k.real,k.imag],frequency_Hz=om.real/(2*math.pi),Imomega_candidate_rad_s=om.imag,
           singular_values=sv.tolist(),relative_matrix_residual=err,metric_displacement_mismatch=float(np.linalg.norm(z[:4]-g)/den),
           scaled_T2_relative=float(abs(z[5])/den),outgoing_mismatch=float(abs(np.linalg.det(np.stack([last["master"]@a[3:],last["v"]])))/(np.linalg.norm(last["master"]@a[3:])*np.linalg.norm(last["v"]))),
           calls=calls,operator_evaluations=used,exterior_evaluations=m.ext.evaluations,
           admission="RESEARCH_LOCAL_ONLY",damping_status="DAMPING_UNRESOLVED"))
  return k
 except Exception as ex:
  put(dict(ratio=s,rtol=tol,method=method,error=repr(ex),calls=calls,operator_evaluations=used,exterior_evaluations=m.ext.evaluations,admission="UNRESOLVED"));return k0
k=seed
for s in (.003,.001,.0003,.0001):
 k=solve(s,3e-9,"compactified_collocation",k)
