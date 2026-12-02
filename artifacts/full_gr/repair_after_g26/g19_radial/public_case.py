"""Count an off-cut low-g disk through the package's public installed worker."""
import argparse
import json
from pathlib import Path
import sys
import compose_modes
from compose_modes import run_request, inspect_run

p=argparse.ArgumentParser()
p.add_argument("run",type=Path);p.add_argument("output",type=Path)
p.add_argument("--fixture",choices=("low_g_probe","high_p_probe"),default="low_g_probe")
p.add_argument("--require-installed",action="store_true")
a=p.parse_args()
if a.require_installed and not Path(compose_modes.__file__).resolve().is_relative_to(Path(sys.prefix).resolve()):
    raise RuntimeError("require installed wheel")
root=Path(__file__).resolve().parents[4]
rows=json.loads((root/"specs/full_gr/spherical_release_matrix.json").read_text())["diagnostics"]
fixture=next(r["request"] for r in rows if r["id"]==a.fixture)
k=fixture["k"]
domain=dict(kind="complex_disk",center=dict(real=k[0],imag=k[1],unit="Momega"),radius=.00005,
            seeds=[dict(real=k[0]+7e-8,imag=-4e-13,unit="Momega")],sheet="retarded_right_upper_ray")
acc=dict(backend="fortran_native",precision_digits=16,operator_budget=200000,frequency_budget=96,
         timeout_seconds=480,rtol=2e-8,mesh=24,center=.0015,surface=.0001,match=.45,step=.05,
         chart="allV",method="complex_contour",angle=1.5,collocation_points=96,count_n=4)
case=dict(case_id=a.fixture,operation="spectrum",background=fixture["background"],
          perturbation=fixture["perturbation"],spectral_domain=domain,accuracy=acc)
q=dict(schema="ns_cowling.full_gr.run.v1",cases=[case])
if a.run.exists():raise ValueError("fresh run required")
result=run_request(q,a.run)
assert result==inspect_run(a.run)
r=result["results"][0]["result"]
out=dict(import_file=compose_modes.__file__,prefix=sys.prefix,case=case,result=r)
a.output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print(r["execution"],[(x["status"],x["count"],x["recovered"]) for x in r["regions"]],[(m["omega"],m["root_status"]) for m in r["modes"]])
