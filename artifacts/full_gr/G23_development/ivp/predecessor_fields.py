"""Independent off-grid fluid-profile equations and two-radius radiation test."""
import argparse
from functools import lru_cache
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import newton
from compose_modes.background import BackgroundEOS, solve_background
from compose_modes.exterior import ExteriorProblem
from compose_modes.material import MaterialModel
from compose_modes.operators import C_KM
from compose_modes.polar import PolarOperator
from compose_modes.radial import KRPolytrope
from reference.fullgr.oracles import Counter, ld_matrix, polar_matrix

ROOT = Path("artifacts/full_gr")


def complex_array(a):
    a = np.asarray(a)
    return a[...,0] + 1j*a[...,1]


def profile_residual():
    archive = json.loads((ROOT/"G13/finite_audit.json").read_text())
    record = archive["physical"]["enthalpy"]["roots"]["0.15"][3]
    star = solve_background(BackgroundEOS.from_material(MaterialModel.analytic(
        quartic_mev=0., susceptibility_mev=300.),completion="declared_analytic_to_zero"),
        central_h=.15,max_step_h=.01)
    source = archive["physical"]["enthalpy"]["backgrounds"]["0.15"]
    assert source["identity"] == record["sample"]["provenance"]["background"]
    np.testing.assert_allclose([star.radius_km,star.mass_geom_km],
                        [source["radius_km"],source["mass_geom_km"]],rtol=5e-12)
    polar = PolarOperator(star,"equilibrated",2)
    k = complex(*record["k"])
    w = k * star.radius_km/star.mass_geom_km
    result = []
    for name in ("coarse_profile","fine_profile"):
        profile=record[name]
        x=np.array(profile["x"])
        q = [star.state_at_radius(float(z*star.radius_km)) for z in x]
        for label,values in (("H",[(b.epsilon+b.pressure)*star.radius_km**2 for b in q]),
                             ("Phi",[b.Phi for b in q]),("Lambda",[b.Lambda for b in q]),
                             ("chi",[b.chi_eq for b in q])):
            np.testing.assert_allclose(values, profile[label], rtol=5e-11, atol=2e-13)
        raw=complex_array(profile["raw"])
        # G13 uses V as fourth coordinate. Evaluate the independent G14
        # pressure-chart equations on its archived normalized pressure X/Hc.
        Y=np.column_stack((raw[:,:3],complex_array(profile["Xs"])))
        curve=CubicSpline(x,Y)
        mid=(x[1:]+x[:-1])/2
        mid=mid[(mid>.05)&(mid<.95)]
        predicted=np.array([ld_matrix(star.state_at_radius(float(z*star.radius_km)),
            star.radius_km,polar.Hc,w,2,"equilibrated")@curve(z) for z in mid])
        observed=curve(mid,1)
        defect=np.linalg.norm(observed-predicted,axis=0)/np.linalg.norm(observed,axis=0)
        result.append(dict(samples=len(x),offgrid_points=len(mid),
                           relative_derivative_defect_H1_K_W_Xs=defect.tolist()))
    return dict(root=record["sample"]["root_id"],k=[k.real,k.imag],background=star.identity,
        archived_background=source["identity"],coordinate="x=r/R in (0.05,0.95), cubic derivatives at interval midpoints",fields=result)


def radiation_ratio():
    archive=json.loads((ROOT/"G15/campaign_lock.json").read_text())
    digest=json.loads((ROOT/"G15/finite_audit.json").read_text())["waveforms_sha256"]
    path=ROOT/"G15/waveforms.npz"
    assert hashlib.sha256(path.read_bytes()).hexdigest()==digest
    waves=np.load(path)
    eos=KRPolytrope(100.,1.)
    star=solve_background(eos,central_h=eos.central_h_from_density(3.))
    ext=ExteriorProblem.from_background(star,2,"polar")
    ks=np.array([complex(*archive["fixed_targets"][name]) for name in ("polar_A","polar_B")])
    locked_star = json.loads((ROOT/"G15/finite_audit.json").read_text())["background"]
    np.testing.assert_allclose([star.radius_km,star.mass_geom_km],
                       [locked_star["radius_km"],locked_star["mass_geom_km"]],rtol=5e-12)
    star.state_at_radius = lru_cache(maxsize=8192)(star.state_at_radius)
    op = PolarOperator(star,"equilibrated",2)
    roots = []
    for cells,surface in ((32,1e-4),(64,2.5e-5),(96,6.25e-6)):
        count = Counter()
        def exterior(k):
            z = ext.collocation(k*C_KM/star.mass_geom_km,star.radius_km,
                                theta=1.2,points=80,scale=10.)["state"].copy()
            z[1] *= star.radius_km/star.mass_geom_km
            return z
        def det(k):
            return np.linalg.det(polar_matrix(op,k,cells,count,exterior,surface=surface))
        values = [newton(det,k,x1=k+1e-5,tol=1e-12) for k in ks]
        roots.append(dict(cells=cells,surface_h_fraction=surface,
                    k_A_B=[[z.real,z.imag] for z in values],
                    relative_delta_real_A_B=[abs(z.real/k.real-1) for z,k in zip(values,ks)]))
    out=[]
    for cells in (64,128,256):
        for source in ("fluid","spacetime"):
            key=f"polar_{cells}_{source}_"
            t=waves[key+"t"]; y=waves[key+"wave"]; radii=waves[key+"radii"]
            r=np.interp(radii,waves[key+"s"],waves[key+"r"])
            # Use the full vacuum Zerilli outgoing function, including its
            # relative tortoise phase. Normalization at infinity cancels.
            expected=[]
            for k in ks:
                zz=[]
                for radius in r:
                    e=ext.collocation(k*C_KM/star.mass_geom_km,radius*star.mass_geom_km,
                                      points=64,theta=1.,scale=10.)
                    zz.append(e["state"][0]*np.exp(e["log_phase"]))
                expected.append(zz[1]/zz[0])
            for start in (100,120):
                mask=(t>=start)&(t<=215.)
                T=t[mask]-start
                basis=np.exp(-1j*T[:,None]*ks)
                columns=np.column_stack((np.ones(len(T)),basis.real,-basis.imag))
                coeff=np.linalg.lstsq(columns,y[mask],rcond=None)[0]
                a=coeff[1:3] + 1j*coeff[3:5]
                ratio=a[:,1]/a[:,0]
                fit=np.linalg.norm(columns@coeff-y[mask],axis=0)/np.linalg.norm(y[mask],axis=0)
                out.append(dict(cells=cells,initial=source,Tstart=start,Tend=215,
                    areal_r_over_M=r.tolist(),relative_fit_residual=fit.tolist(),
                    ratio_A_B=[[v.real,v.imag] for v in ratio],
                    outgoing_A_B=[[v.real,v.imag] for v in expected],
                    relative_transfer_defect_A_B=(abs(ratio/expected-1)).tolist(),
                    relative_amplitude_B_over_A=(abs(a[1]/a[0])).tolist()))
    return dict(background=star.identity, wave_sha256=digest, k_A_B=[[k.real,k.imag] for k in ks],
                archived_background=locked_star["identity"],frequency_domain=roots,
                approach="fixed-frequency LS across two complex oscillations and constant; common coordinate time",rows=out)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.write_text(json.dumps(dict(G13=profile_residual(),G15=radiation_ratio()),indent=2,allow_nan=False)+"\n")
