import math,json
from pathlib import Path
from compose_modes.radial import KRPolytrope,RadialProblem,C_KM
from compose_modes.background import solve_background
from compose_modes.radial_hp import p2_spectrum
from compose_modes.scaled_propagation import scaled_radial_phase
e=KRPolytrope(100.,1.)
b=solve_background(e,central_h=e.central_h_from_density(3.))
p=RadialProblem(b,"equilibrated")
out=dict(background=b.summary(),reference_Hz=29055.25186093047,target_Hz=2.9071702243371753,rows=[])
for N in [32,64,128,256]:
 z=p2_spectrum(p,N,8)
 lam=z["lambda_values"][8];f=math.sqrt(lam)*C_KM/(2*math.pi*b.radius_km)
 z.update(frequency_Hz=f,error_Hz=abs(f-out["reference_Hz"]))
 out["rows"].append(z)
 print(N,lam,f,z["error_Hz"],z["nodes"],flush=True)
for lam in (29.11934456353139,out["rows"][-1]["lambda_values"][8]):
 r=scaled_radial_phase(p,lam,flux_scale=1.4378039601184482,mesh=256,rtol=1e-10,budget=30000)
 out.setdefault("phase",[]).append(dict(lambda_value=lam,**r))
 print("phase",lam,r,flush=True)
Path(__file__).with_name("g19_radial.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
