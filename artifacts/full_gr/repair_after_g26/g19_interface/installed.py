"""From any cwd with installed wheel: python -I installed.py REPO OUTPUT."""
import json
import sys
from pathlib import Path

from compose_modes import solve_spectrum
from compose_modes import css_spectrum

repo,out=Path(sys.argv[1]).resolve(),Path(sys.argv[2])
matrix=json.loads((repo/"specs/full_gr/spherical_release_matrix.json").read_text())
d=next(x for x in matrix["diagnostics"] if x["id"]=="css_two_jump")
prior=json.loads((repo/"artifacts/full_gr/followup_20261202/g19_interface/result.json").read_text())
assert not Path(css_spectrum.__file__).resolve().is_relative_to(repo)
def run(kind,law,variant):
    b=d["request"]["background"].copy()
    a=dict(backend="python_reference",precision_digits=16,operator_budget=200000,
           frequency_budget=90,timeout_seconds=180,rtol=2e-8,mesh=80,center=.002)
    p=dict(sector=kind,ell=0 if kind=="radial" else 2,m=0,
           closure="equilibrated",conversion=[law,law],
           boundary="free_surface" if kind=="radial" else "retarded_outgoing")
    if kind=="radial":
        bounds=(.8,1.15) if law=="slow" else (.28,.47)
        s=dict(kind="interface_radial_bracket",lower=bounds[0],upper=bounds[1],unit="omegaR_over_c_squared")
        if variant=="joint": a.update(center=.001,rtol=4e-10,step=.015); b.update(rtol=1e-11,max_step_h=.0014)
    else:
        root=next(r["fine"]["k"] for r in prior["rows"] if r["law"]==law)
        q=dict(real=root[0],imag=root[1],unit="Momega")
        s=dict(kind="complex_disk",center=q.copy(),radius=.001,sheet="retarded_right_upper_ray",seeds=[q.copy()])
        a.update(mesh=96,method="compactified_collocation",rtol=2e-9)
        if variant=="joint":a.update(mesh=104,center=.001,rtol=2e-10,method="complex_contour");b.update(rtol=1e-11,max_step_h=.0014)
    result=solve_spectrum(b,p,s,a).as_dict()
    print(kind,law,variant,result["execution"],[m["observables"]["frequency_hz"] for m in result["modes"]],flush=True)
    return dict(kind=kind,law=law,variant=variant,request=[b,p,s,a],result=result)

rows=[run(kind,law,v) for kind in ("radial","polar") for law in ("slow","rapid") for v in ("base","joint")]
out.write_text(json.dumps(dict(package_source=css_spectrum.__file__,receipt="fresh installed solve_spectrum calls",
                              cases=rows),indent=2,allow_nan=False)+"\n")
assert all(r["result"]["execution"]["status"]=="COMPLETED" and len(r["result"]["modes"])==1 for r in rows)
