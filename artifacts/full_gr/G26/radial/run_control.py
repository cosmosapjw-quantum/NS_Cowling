"""Source-equation numerical verification on a closed, explicitly specified npe EOS.

Run from the repository root with PYTHONPATH=python_frontend and single-thread BLAS.
"""
import json
from pathlib import Path
import numpy as np
from compose_modes.background import solve_background
from compose_modes.rotating_modes import RestMassPolytrope
from compose_modes.superfluid_radial import CounterflowProfile,counterflow_fem,shoot_counterflow


def thermal_profile(background,theta,samples):
    x=np.linspace(0,.88,samples)
    states=[background.state_at_radius(float(t*background.radius_km)) for t in x]
    n=np.array([v.n for v in states])
    mu=np.array([v.mu for v in states])
    phi=np.array([v.Phi for v in states])
    lam=np.array([v.Lambda for v in states])
    xe=.1
    y=xe/((1-xe)*(1-theta*theta))
    A=3*mu/n
    h=np.exp(phi)*xe**2*n/(mu*y)
    return CounterflowProfile(x,h,-A,phi,lam)


def main():
    d=Path(__file__).parent
    star=solve_background(RestMassPolytrope(160.7001460058232),
                          central_h=.23802194607133678,rtol=1e-11,max_step_h=.002)
    rec={"background_id":star.identity,"C":star.compactness,"R_km":star.radius_km,
         "M_solar":star.mass_msun,"units":"k=omega R/c. cycles/s=k*c/(2pi R); R is stellar radius.",
         "samples":[],"work":{"FEM_quadrature_points":0,"shooting_rhs_evaluations":0},
         "scope":"analytic decoupled constant-composition npe susceptibility on GR TOV; distinct from HHJ Model A"}
    # Seven FE configurations; entire set of three modes returned per matrix.
    for theta,samples,cells in [(0.,129,32),(0.,129,64),(0.,129,128),
                                 (0.,65,128),(0.,257,128),(.4,129,128),(.8,129,128)]:
        p=thermal_profile(star,theta,samples)
        out=counterflow_fem(p,2,cells=cells,modes=3)
        rec["work"]["FEM_quadrature_points"]+=6*cells
        row=dict(theta=theta,input_samples=samples,cells=cells,k=out["k"].tolist(),
                 f_hz=(out["k"]*299792.458/(2*np.pi*star.radius_km)).tolist(),
                 max_speed_squared=float(np.max(-p.h*p.B*np.exp(-p.Phi))),
                 interior_nodes=[int(np.count_nonzero(v[1:]*v[:-1]<0)) for v in out["U"].T])
        if cells==128 and samples==129:
            row["x"]=out["x"].tolist()
            row["U"]=out["U"].T.tolist()
        rec["samples"].append(row)
    p=thermal_profile(star,0.,129)
    k0=rec["samples"][2]["k"]
    # Validate both ends of the retained spectrum by an independent
    # flux integrator, with brackets supplied from the fine FEM estimates.
    rec["shooting"]=[]
    for i in (0,2):
        k=k0[i]
        bracket=[.985*k,1.015*k]
        used=sum(rec["work"].values())
        shot=shoot_counterflow(p,2,bracket,rtol=8e-8,max_step_fraction=.06,max_evaluations=30000-used)
        rec["work"]["shooting_rhs_evaluations"]+=shot["rhs_evaluations"]
        rec["shooting"].append(dict(branch=i,bracket=bracket,**shot,relative_to_FEM=abs(k/shot["k"]-1)))
    (d/"control.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    print("R_km",star.radius_km,"M",star.mass_msun)
    for r in rec["samples"]: print(r["theta"],r["input_samples"],r["cells"],r["k"])
    print(rec["shooting"],rec["work"])


if __name__=="__main__":
    main()
