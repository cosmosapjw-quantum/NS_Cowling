"""Reconstruct independent BU-sequence reference rows and test spherical-offset transfer."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss, legval, legder
from scipy.linalg import eigh, solve_triangular

from compose_modes.background import solve_background
from compose_modes.rotating_modes import RestMassPolytrope
from compose_modes.background_adapters import EquilibriumAdapter, sha
from compose_modes.axisymmetric_fluid import axisymmetric_cowling_block
from compose_modes.operators import C_KM

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(HERE.parent.parent / "G21_cubic/equilibria"))
from build_fields import load_inputs, run

# Font et al., arXiv:gr-qc/0110047v1, Table IV (q,F,H1,mass-shedding fraction).
FONT = [(1.,1450,3958,0.),(.95,1411,3852,.407),(.85,1350,3867,.692),
        (.825,1329,3894,.789),(.775,1287,3953,.830),(.75,1265,4031,.867),
        (.725,1245,3974,.899),(.7,1247,3887,.929),(.675,1209,3874,.953),
        (.65,1195,3717,.974)]
# Gaertig & Kokkotas arXiv:0809.0629v1 Tables II-III (Hz). The
# printed rotation rates are angular frequencies in thousands of rad/s.
GK = {1.:[0.,2679,1890], .95:[2.182,2638,1890],
      .85:[3.712,2570,1895], .8:[4.229,2539,1875],
      .75:[4.647,2500,1844], .7:[4.976,2484,1794],
      .65:[5.213,2456,1703], .6:[5.344,2426,1613]}
# Zink et al., arXiv:1003.0779v1 Sec III.A–B. Each row is (F,^2f).
ZINK = {1.: {"cowling":[2694,1884],"cowling_rough_uncertainty":[40,40],
              "gr":[1465,1601],"gr_rough_uncertainty":[40,30]},
        .65: {"cowling":[2491,1708],"cowling_rough_uncertainty":[50,20],
              "gr":[1204,1694],"gr_rough_uncertainty":[40,35]}}


def radial_anchor(star, degree, quadrature):
    # Chandrasekhar radial displacement zeta=r^2 exp(-Phi) xi.
    # x=r/R, regular zeta~x^3 and vanishing radial traction at x=1.
    t,w=leggauss(quadrature)
    x=(t+1)/2
    w=w/2
    states=[star.state_at_radius(float(v*star.radius_km)) for v in x]
    h=np.array([s.epsilon+s.pressure for s in states])
    p=np.array([s.pressure for s in states])
    g=np.array([s.dPhi_dr for s in states])
    ph=np.array([s.Phi for s in states])
    la=np.array([s.Lambda for s in states])
    cs=np.array([s.chi_eq for s in states])
    r=x*star.radius_km
    P=h*cs*np.exp(la+3*ph)/x**2
    Q=h*np.exp(la+3*ph)*star.radius_km**2*(g*g+4*g/r-8*np.pi*p*np.exp(2*la))/x**2
    W=h*np.exp(3*la+ph)/x**2
    coeffs=np.eye(degree+1)
    val=legval(2*x*x-1,coeffs).T
    deriv=legval(2*x*x-1,legder(coeffs,axis=0)).T*4*x[:,None]
    B=x[:,None]**3*val
    dB=3*x[:,None]**2*val+x[:,None]**3*deriv
    K=dB.T@((P*w)[:,None]*dB)-B.T@((Q*w)[:,None]*B)
    M=B.T@((W*w)[:,None]*B)
    roots,v=eigh(K,M,subset_by_index=[0,1],driver="gvx")
    f=np.sqrt(roots)*C_KM/(2*np.pi*star.radius_km)
    xs=np.linspace(0.0001,1,1025)
    z=xs[:,None]**3*(legval(2*xs*xs-1,coeffs).T@v)
    z_nodes=[int(np.count_nonzero(a[:-1]*a[1:]<0)) for a in z.T]
    return dict(degree=degree,quadrature=quadrature,frequency_Hz=f.tolist(),zeta_node_count=z_nodes,
                relative_matrix_residual=(np.linalg.norm(K@v-(M@v)*roots,axis=0)/
                                          np.linalg.norm(K@v,axis=0)).tolist())


def candidates(bg, degree, quadrature, step):
    b=axisymmetric_cowling_block(bg, degree, quadrature=quadrature, gradient_step=step)
    eig,vec=b.modes()
    ov=b.template_fractions(vec)
    i=np.argmax(ov,axis=0)
    if len(set(i)) != 2:
        raise ValueError("ambiguous affine labeling")
    vs=vec[:,i]
    result=dict(degree=degree,quadrature=quadrature,gradient_step=step,
                frequency_Hz=b.frequency_hz(eig[i]).tolist(),
                template_overlap_sq=ov[i,[0,1]].tolist(),
                runner_up_template_overlap_sq=np.sort(ov,axis=0)[-2].tolist())
    return result,b,eig[i],vs


def main(archive, work, output):
    work.mkdir(parents=True, exist_ok=True)
    exes,_=load_inputs(archive,work)
    spec_path=ROOT/"specs/full_gr/axisymmetric_equilibrium_matrix.json"
    spec=json.loads(spec_path.read_text())["model"]
    L=spec["length_unit_km"]
    star=solve_background(RestMassPolytrope(100*L**2),central_h=spec["h_c"],rtol=3e-12,max_step_h=.002)
    radial=[radial_anchor(star,d,q) for d,q in [(5,96),(9,140),(13,200)]]
    f0=radial[-1]["frequency_Hz"][0]
    model=dict(h=spec["h_c"], compactness=star.compactness,radius_km=star.radius_km)
    ratios=sorted({q for q,_,_,_ in FONT}|{.8,.6},reverse=True)
    cases=[(model,ns,q) for q in ratios for ns in (201,401)]
    with ThreadPoolExecutor(max_workers=2) as pool:
        packets=list(pool.map(lambda c:run(c,work,exes,L,sha(spec_path)),cases))
    rows=[]
    for packet,job in zip(packets,cases):
        _,ns,q=job
        path=work/(packet["model"]+".json")
        bg=EquilibriumAdapter.load(path, interpolation="parity_even")
        jobs=[(6,48,1e-5)] if ns==201 else [(6,48,1e-5),(10,64,1e-5),(12,64,1e-5)]
        result=dict(q=q,grid=ns,packet_sha256=packet["packet"],manifest_sha256=packet["manifest"],
                    raw_sha256=packet["raw"],
                    spin_Hz=bg.Oc*C_KM/(2*np.pi*L),mass_solar=bg.manifest["globals"]["M"],
                    Re_km=bg.manifest["globals"]["Re"]*L,
                    Omega_over_model_OmegaK=bg.Oc/bg.manifest["globals"]["OmegaK"],
                    runs=[])
        coarse=None
        for d,n,h in jobs:
            rec,block,ev,v=candidates(bg,d,n,h)
            if d==10:
                coarse=(solve_triangular(block.basis_factor,v),ev)
            if d==12:
                coords,nev=coarse
                trial=block.basis_factor[:,:len(coords)]@coords
                rec["degree10_on_degree12_relative_residual"]=(np.linalg.norm(block.stiffness@trial-trial*nev,axis=0)/(nev*np.linalg.norm(trial,axis=0))).tolist()
            result["runs"].append(rec)
        print(q,ns,result["runs"][-1]["frequency_Hz"],flush=True)
        rows.append(result)
    fine={r["q"]:r for r in rows if r["grid"]==401}
    coarse={r["q"]:r for r in rows if r["grid"]==201}
    bu_f0=fine[1.]["runs"][-1]["frequency_Hz"]
    prior=json.loads((ROOT/"artifacts/full_gr/G23_development/ivp/spherical_polar.json").read_text())
    f2_0=prior["modes"]["f"]["refinements"][-1]["f_real_Hz"]
    scores=[]
    for q,gr,H1,spin_frac in FONT:
        rec=fine[q]
        f,ff=rec["runs"][-1]["frequency_Hz"]
        empirical=f0+f-bu_f0[0]
        scores.append(dict(q=q,font_F_Hz=gr,font_H1_Hz=H1,font_Omega_over_sequence_OmegaK=spin_frac,
                           computed_Omega_over_Font_sequence_OmegaK=rec["spin_Hz"]*2*np.pi/5363.,
                           raw_cowling_F_Hz=f,anchored_F_Hz=empirical,
                           anchored_delta_Hz=empirical-gr,anchored_relative_to_font=(empirical-gr)/gr,
                           published_fixed_offset_F_Hz=f-1246.,
                           published_fixed_offset_delta_Hz=f-1246.-gr,
                           raw_cowling_f2_Hz=ff,
                           mesh_delta_Hz=np.subtract(rec["runs"][0]["frequency_Hz"],coarse[q]["runs"][0]["frequency_Hz"]).tolist()))
    zink=[]
    for q,z in ZINK.items():
        f=np.array(fine[q]["runs"][-1]["frequency_Hz"])
        pred=np.array([f0,f2_0])+f-bu_f0
        zink.append(dict(q=q,source=z,computed_cowling_Hz=f.tolist(),anchored_Hz=pred.tolist(),
                         raw_cowling_delta_Hz=(f-z["cowling"]).tolist(),
                         anchored_delta_to_GR_Hz=(pred-z["gr"]).tolist(),
                         anchored_relative_to_reported_GR_rough_uncertainty=((pred-z["gr"])/z["gr_rough_uncertainty"]).tolist()))
    report=dict(scope="uniform fixed-central-rest-density BU, m=0 real frequency comparisons",
                sources={"Font":"gr-qc/0110047v1 Table IV, Eq 21, sha256=5c77dd2a89deaa46b60f0ce8afa872a465be876727fef1bcc05102cb7f2ccaf8",
                        "Zink":"1003.0779v1 Sec III.A-B, sha256=542a3730a747539aab61ebabddcb955ba85fe8e2b31d694f393115a05d3c7f44"},
                GK08=dict(source="0809.0629v1 Tables II–III, sha256=3efaf3d361e0a52493afc83a7e4096aced8a28ebcadf095d460d3d0c98e9eea9",
                  rows=[dict(q=q,source_Omega_krad_per_s=vals[0],
                         computed_Omega_krad_per_s=fine[q]["spin_Hz"]*2*np.pi/1e3,
                         source_Hz=vals[1:],
                         computed_Hz=fine[q]["runs"][-1]["frequency_Hz"],
                         delta_Hz=(np.array(fine[q]["runs"][-1]["frequency_Hz"])-vals[1:]).tolist())
                      for q,vals in GK.items()],
                  Zink_citation_BU7_F_Hz=2546, GK08_primary_BU7_F_Hz=2456),
                radial_anchor=dict(R_km=star.radius_km,M_solar=star.mass_geom_km/L,runs=radial),
                quadrupolar_anchor_Hz=f2_0,rows=rows,font_table_IV_transfer=scores,zink_comparison=zink)
    output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("archive","work","output"):
        parser.add_argument(arg,type=Path)
    a=parser.parse_args()
    main(a.archive,a.work,a.output)
