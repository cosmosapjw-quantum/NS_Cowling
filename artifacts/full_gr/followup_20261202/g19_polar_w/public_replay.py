"""Run the installed public solver on the G14 KR spacetime-polar reference disk."""
import argparse
import hashlib
import json
from pathlib import Path

import compose_modes
from compose_modes.api import solve_spectrum
from compose_modes.contracts import quantity
from compose_modes.operators import C_KM

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--g14",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--profile",choices=("baseline","alternate","cutoffs"),required=True)
    args=parser.parse_args()
    baseline=json.loads(args.g14.read_text())
    polar=next(row for rows in baseline.values() if isinstance(rows,list) for row in rows if isinstance(row,dict) and row.get("id")=="spacetime_polar")
    cmp=polar["comparison"]
    bg=next(row for row in baseline["radial"] if row["background_identity"]==cmp["input"]["background"])
    pub=bg["published"]
    assert (pub["K"],pub["n"],pub["rho_1e15_g_cm3"])==(100,1,3)
    norm=cmp["input"]
    k=complex(*norm["window"]["center"])
    # Perturb the initial guess to exercise polishing as well as counting.
    seed=k+.000025-.000012j
    acc=dict(backend="python_reference",precision_digits=16,operator_budget=200000,
             frequency_budget=128,timeout_seconds=480,rtol=2e-8,mesh=32,count_n=4,angle=1.5,
             method="compactified_collocation",collocation_points=64,step=.05,
             center=norm["center"],surface=norm["surface"],match=norm["match"])
    if args.profile=="alternate":
        acc.update(method="complex_contour",rtol=1e-8,collocation_points=96)
    if args.profile=="cutoffs":
        acc.update(center=.001,surface=.00005,match=.4,rtol=7e-9,collocation_points=96)
    inp=dict(background=dict(kind="kr_polytrope",K_km2=100.,index=1.,rho_c_1e15=3.),
             perturbation=dict(sector="polar",ell=2,m=0,closure="equilibrated",boundary="retarded_outgoing"),
             spectral_domain=dict(kind="complex_disk",center=quantity(k.real,k.imag,"Momega"),
                                  radius=norm["window"]["radius"],sheet=norm["window"]["sheet"],
                                  seeds=[quantity(seed.real,seed.imag,"Momega")]),accuracy=acc)
    result=solve_spectrum(**inp).as_dict()
    star=result["provenance"].get("background",{})
    ref=complex(*polar["reference"][-1]["k"])
    row=dict(profile=args.profile,reference_sha=hashlib.sha256(args.g14.read_bytes()).hexdigest(),
             reference=polar["reference"][-1],expected_identity=norm["background"],actual_identity=star.get("identity"),
             actual_vs_historical_mass_km=[star.get("mass_geom_km"),bg["production_M_km"]],
             actual_vs_historical_radius_km=[star.get("radius_km"),bg["production_R_km"]],
             input=inp,installed_module=compose_modes.__file__,result=result,component_errors=[])
    for mode in result.get("modes",[]):
        om=complex(mode["omega"]["real"], mode["omega"]["imag"])
        kz=om*star["mass_geom_km"]/C_KM
        row["component_errors"].append(dict(k=[kz.real,kz.imag],
            absolute_difference=[abs(kz.real-ref.real),abs(kz.imag-ref.imag)],
            relative_difference=[abs(kz.real/ref.real-1),abs(kz.imag/ref.imag-1)]))
    args.out.write_text(json.dumps(row,indent=2,allow_nan=False)+"\n")
    print(args.profile,result["execution"],[(r["status"],r["count"],r["recovered"]) for r in result.get("regions",[])],row["component_errors"])
