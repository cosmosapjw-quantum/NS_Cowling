"""Bounded S-profile research run. Source model is a synthetic KR3 extension."""
import json
import os
import platform
from pathlib import Path

import numpy as np
from compose_modes.superfluid_coupled import CoreMaterial, CoupledCore, independent_counter_spectrum, kr3_background

OUT=Path(__file__).with_name("result.json")
star=kr3_background()
fluid=.11247297592073358-5.758341740254723e-5j
ref0=independent_counter_spectrum(star,CoreMaterial(0.,.2),degree=10)
ref1=independent_counter_spectrum(star,CoreMaterial(0.,.2),degree=14)
cross=.2*fluid.real/ref1[0]
data=dict(background=star.summary(),ritz10=ref0.tolist(),ritz14=ref1.tolist(),
          decoupled_crossing_sound=float(cross),cases=[],work={},python=platform.python_version(),
          numpy=np.__version__,openblas_threads=os.getenv("OPENBLAS_NUM_THREADS"),historical_fluid_k=[fluid.real,fluid.imag])
objects=[]
def run(label,alpha,cs,n,seeds,locked=False,method="collocation"):
    b=CoupledCore(star,CoreMaterial(alpha,float(cs)),steps=n,locked=locked)
    objects.append(b)
    for i,k in enumerate(seeds):
        r=b.mode(k,method)
        r.update(label=label,index=i,slope=alpha,sound=float(cs),n=n,locked=locked,exterior=method,
                 seed=[k.real,k.imag])
        data["cases"].append(r)
        data["work"]=dict(frequency_calls=sum(m.frequency_calls for m in objects),
            RK4_block_stages=sum(m.stages for m in objects),operator_matrix_constructions=sum(m.operator_builds for m in objects),
            exterior_evaluations=sum(m.match.ext.evaluations for m in objects),background_rhs=star.nfev)
        OUT.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
        print(label,i,r['k'],r['root_success'],r['relative_energy'],r['matrix_residual'],data["work"],flush=True)
        if sum(data["work"][t] for t in ["RK4_block_stages","operator_matrix_constructions","exterior_evaluations","background_rhs"])>=119000:
            raise SystemExit("S lane local resource guard")
    return data["cases"][-len(seeds):]
run("decoupled",0.,.2,128,[fluid,complex(ref1[0],0)])
run("locked-stratified",.04,.2,128,[fluid],locked=True)
run("coupled",.04,.2,128,[fluid,complex(ref1[0],-.000001)])
run("coupled-refined",.04,.2,256,[complex(*data["cases"][3]["k"])],method="ray")
for factor in [.97,1.,1.03]:
    c=cross*factor
    low,high=sorted([fluid.real,float(ref1[0]*c/.2)])
    run("crossing",.04,c,128,[complex(low-.00036,-.00002),complex(high+.00036,-.00002)])
