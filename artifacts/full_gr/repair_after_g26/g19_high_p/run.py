"""Apply the same real-frequency estimator to the distinct G19 high-p fixture."""
import json
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"g19_radial"))
from flux_width import ROOT,width,BackgroundEOS,MaterialModel,solve_background
case=next(q["request"] for q in json.loads((ROOT/"specs/full_gr/spherical_release_matrix.json").read_text())["diagnostics"] if q["id"]=="high_p_probe")
e=BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),completion="declared_analytic_to_zero")
base=solve_background(e,central_h=.15,max_step_h=.01)
fine=solve_background(e,central_h=.15,max_step_h=.003,rtol=2e-12,atol=2e-14)
common=dict(closure=case["perturbation"]["closure"],bracket_half=.0003,dr=2.e-6)
out={}
for name,b,opts in (("base",base,{}),("mesh96",base,dict(nodes=96)),("mesh192",base,dict(nodes=192)),
                     ("background",fine,{}),("center",base,dict(center=.00075)),("surface",base,dict(surface=5e-5)),
                     ("exterior",base,dict(waves=95,rtol=2e-12,order=20)),
                     ("joint",fine,dict(nodes=192,center=.00075,surface=5e-5,waves=95,rtol=2e-12,order=20))):
    r=width(b,case["k"][0],**common,**opts)
    out[name]=r
    (HERE/"transfer.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(name,r["omega_real"],r["omega_imag"],r["quartic_root"][1]*r["scale"],flush=True)
