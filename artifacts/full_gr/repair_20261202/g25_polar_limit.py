"""Numerical consistency audit against independently existing G12 fluid equations."""
import math,json,numpy as np
from pathlib import Path
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel
from compose_modes.lowfreq import LowFrequencyPolar
from compose_modes.elastic_polar import polar_solid_block
b=solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),completion="declared_analytic_to_zero"),central_h=.15,max_step_h=.01)
p=LowFrequencyPolar(b,"equilibrated",2);out=[]
for x in (.7,.8,.9,.95):
 for w in (.2-.001j,1.5-.02j):
  q=b.state_at_radius(x*b.radius_km);qq=p.q(q);H=qq[2]+qq[3]
  y=np.array([.1+.2j,.3-.1j,.05,-.07+.02j])
  f,h0,X=p.low_scaled(q,w,y,use_native=False)
  # well-prepared scaled tangential traction, chosen from independent fluid derivative
  t=H*(f[3]-math.exp(q.Lambda)*y[2]-(2-p.ell)*y[3])
  a=np.array([y[0],y[1],h0,y[2],y[3],t])
  # independent total derivative of algebraic H0 along fluid flow
  def H0(dx):return p.low_scaled(b.state_at_radius((x+dx)*b.radius_km),w,y+dx*f/x,use_native=False)[1]
  h0x=x*(H0(1e-6)-H0(-1e-6))/2e-6
  target=np.array([f[0],f[1],h0x,f[2],f[3]])
  for s in (1e-4,1e-6,1e-8):
   z,XX,T1,H2=polar_solid_block(2,w,qq,s,a)
   R=abs(z[:5]-target)
   # T2 derivative may be finite after dividing by s; no convergence assertion for sixth row.
   out.append(dict(x=x,w=[w.real,w.imag],ratio=s,fluid_5row_max=float(max(R)),
       fluid_X_error=float(abs(XX-p.Hc*X)),T1_abs=float(abs(T1)),T2_abs=float(abs(s*t)),scaled_T2_rhs_abs=float(abs(z[5]))))
print("max errors",[(s,max(r["fluid_5row_max"] for r in out if r["ratio"]==s),max(r["fluid_X_error"] for r in out if r["ratio"]==s)) for s in (1e-4,1e-6,1e-8)])
Path(__file__).with_name("g25_polar_limit.json").write_text(json.dumps(dict(rows=out,scope="local five-row fluid consistency; sixth row constraint singular; no global mode or interface certification"),indent=2)+"\n")
