"""Measured G26 avoided crossing on a coupled, spherically symmetric KR star."""
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from compose_modes.background import solve_background
from compose_modes.continuation import assign_step
from compose_modes.mode_identity import ModeSample
from compose_modes.radial import KRPolytrope
from compose_modes.superfluid_tracking import energy_partition, radial_current_pencil

HERE = Path(__file__).parent
PATH = (1.5, 2.1, 2.4, 2.65, 3.0, 4.0)


def main():
    eos = KRPolytrope(100.,1.)
    star = solve_background(eos, central_h=eos.central_h_from_density(3.))
    p = radial_current_pencil(star,96,composition_slope=.055)
    previous = None
    labels = {}
    rows = []
    profiles = {}
    sample_history = []
    weights = np.linspace(0, 1, p.n_per_current)
    for idx, beta in enumerate(PATH):
        r = p.solve(beta)
        samples = [ModeSample(f"step{idx}-line{j}","radial",0,complex(r["hz"][j]),0.,
                            "LOCAL_ROOT_VALIDATED",r["weighted"][:,j],1,
                            dict(comparison_space="KR3 radial-current kinetic product"))
                   for j in range(2)]
        if previous is None:
            labels={samples[0].root_id:"initial-counter-dominant",
                    samples[1].root_id:"initial-co-dominant"}
            edges=[]
        else:
            matches=assign_step(previous,samples)
            if len(matches.assignments)!=2 or matches.ambiguities:
                raise ValueError("uncertain kinetic-overlap ancestry")
            labels={edge["current"]:labels[edge["previous"]] for edge in matches.assignments}
            edges=[{k:v for k,v in a.items() if not k.startswith("competing_scores")} for a in matches.assignments]
        row=dict(susceptibility=beta, frequencies_hz=r["hz"].tolist(), global_fraction_co=r["co_fraction"].tolist(),
                 eigen_residuals=r["residuals"].tolist(), speed2_max=r["speed2_max"],
                 ancestor_ids=labels, edges=edges, energy_partition=[energy_partition(p,beta,r,j) for j in range(2)])
        for j in range(2):
            v=r["coefficients"][:,j]
            z=weights**3*v[:p.n_per_current]
            eta=weights**3*(1-weights)*v[p.n_per_current:]
            phase=np.sign(z[np.argmax(abs(z))])
            profiles[f"step{idx}_mode{j}_zeta_eta"] = np.vstack((phase*z,phase*eta))
        sample_history.append(samples)
        previous=samples
        rows.append(row)
    pf=radial_current_pencil(star,48,composition_slope=.055)
    coarse=[]
    for idx in (0,2,3,5):
        r=pf.solve(PATH[idx])
        coarse.append(dict(beta=PATH[idx],frequency_shift_hz=(np.array(rows[idx]["frequencies_hz"][:2])-r["hz"][:2]).tolist(),
                           co_fraction_shift=(np.array(rows[idx]["global_fraction_co"][:2])-r["co_fraction"][:2]).tolist()))
    # Physical decoupling at constant equilibrium composition, with finite
    # entrainment: two distinct relative/ordinary fields can cross exactly.
    free=radial_current_pencil(star,96,composition_slope=0.)
    n=free.n_per_current
    la=eigh(free.fluid[:n,:n],free.inertia[:n,:n],subset_by_index=[0,0],eigvals_only=True)[0]
    ls=eigh(free.chemical[n:,n:],free.inertia[n:,n:],subset_by_index=[0,0],eigvals_only=True)[0]
    beta_cross=float(la/ls)
    degenerate=free.solve(beta_cross)
    gaps=[r["frequencies_hz"][1]-r["frequencies_hz"][0] for r in rows]
    lower_gaps=[a["frequencies_hz"][1]-b["frequencies_hz"][0] for a,b in zip(rows,rows[1:])]
    third_separation=[a["frequencies_hz"][2]-b["frequencies_hz"][1] for a,b in zip(rows,rows[1:])]
    skipped=assign_step(sample_history[2],sample_history[4])
    coarse_step=dict(from_beta=PATH[2],to_beta=PATH[4],matched=len(skipped.assignments),
                     ambiguities=[a["kind"] for a in skipped.ambiguities])
    passed=(rows[0]["global_fraction_co"][0]<.1 and rows[-1]["global_fraction_co"][0]>.9
            and rows[0]["global_fraction_co"][1]>.9 and rows[-1]["global_fraction_co"][1]<.1
            and min(gaps)>0 and min(gaps)<min(gaps[0],gaps[-1]) and
            min(lower_gaps)>0 and min(third_separation)>0
            and all(r["speed2_max"]<1 for r in rows)
            and all(abs(sum(t.values())-1)<1e-6 for r in rows for t in r["energy_partition"])
            and max(abs(i) for c in coarse for i in c["frequency_shift_hz"])<2
            and abs(degenerate["hz"][1]-degenerate["hz"][0])<1e-3)
    out=dict(schema="G26.reduced.radial.current.tracking.v1",star=dict(radius_km=star.radius_km,mass_km=star.mass_geom_km,
             identity=star.identity,central_h=star.central_h,background_evaluations=star.nfev),
             model=dict(proton_surface=.1,proton_slope=.055,relative_inertia=1.3,ell=0,
                        parameter="dimensionless chemical curvature multiplier; temperature relation unspecified"),
             rows=rows,sampled_gap_hz=gaps,interval_gap_lower_hz=lower_gaps,
             third_root_separation_lower_hz=third_separation,skip_midpoint_assignment=coarse_step,grid_refinement=coarse,
             decoupled_control=dict(proton_slope=0.,beta_cross=beta_cross,frequencies_hz=degenerate["hz"].tolist(),
                                    off_diagonal_max=float(np.max(abs(free.chemical[:n,n:])))),
             accounting=dict(physical_pencils=3,gauss_state_queries=8*(96+48+96),TOV_nfev=star.nfev,
                             full_generalized_eigensolves=11,decoupled_block_eigensolves=2,
                             measured_parameter_configurations=11,
                             exploratory_preflight=dict(physical_pencils=2,gauss_state_queries=512,
                                                       full_generalized_eigensolves=19)),
             verified=bool(passed))
    (HERE/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    np.savez_compressed(HERE/"profiles.npz",x=weights,**profiles)
    print(json.dumps({k:v for k,v in out.items() if k in ("verified","sampled_gap_hz","grid_refinement","decoupled_control","accounting")}))
    if not passed: raise ValueError("fixed radial-current validation")

if __name__=="__main__":
    main()
