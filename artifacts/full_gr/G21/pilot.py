"""Initial LAF collocation feasibility experiment, before frozen campaign."""
from compose_modes.rotating_modes import *
from compose_modes.background import solve_background
from scipy.optimize import brentq
import math,time,json
e=RestMassPolytrope(100.)
def bg(h):return solve_background(e,central_h=h,max_step_h=min(.002,h/60),rtol=1e-11)
h=brentq(lambda h:bg(h).compactness-.165,.1,.5,xtol=1e-12);b=bg(h)
c=SlowRotationBackground.solve(b,center_fraction=.001,rtol=2e-11,step=.02)
a=c.at_spin(float(C_KM/b.radius_km*math.sqrt(.008*b.compactness)),expansion_order=1,rotation_tolerance=.01)
rows=[]
for L,n in [(4,10),(6,10),(8,10),(10,10),(6,15),(8,15),(10,15),(6,18),(8,18),(10,18)]:
 t=time.monotonic();p=RotatingModeProblem(a,2,"axial_led",L,1);r=p.solve_r_branch(degree=n,bracket=(.54,.62))
 q=dict(L=L,n=n,kappa=r.kappa,residual=r.residual,offgrid=r.evidence["max_offgrid_residual"],weights=r.weights,rank=r.evidence["rank"],columns=r.evidence["columns"],seconds=time.monotonic()-t,
 peaks={k:float(max(abs(x) for x in v)) for k,v in r.profile.items() if k!="x"})
 rows.append(q);print(q,flush=True)
open("artifacts/full_gr/G21/pilot.json","w").write(json.dumps(dict(background=b.summary(),rows=rows),indent=2)+"\n")
