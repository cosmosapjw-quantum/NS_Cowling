"""Replay the pinned cold npe modes through two composition coordinates."""
import argparse
from pathlib import Path

import numpy as np

from compose_cowling._run_io import digest, read_json, write_json
from compose_eos.rkte_lagrangian_star import ME, MN
from compose_modes import inverse_poles, prepare_sfho, recover_scalar
from compose_modes.beta_rates import _MP, _grid, _mass_curve, sfho_modified_urca
from compose_modes.muon_rates import _slope
from compose_modes.cowling_cli import _runtime

ROOT = Path(__file__).resolve().parents[2]
REFERENCE = ROOT/"docs/production/finite_reactions_20261226.json"
PIN = "58534c141086d23d22e7d77f8bf2789b5e81b74b4fd0d6306ea5c4610fd318f3"
CASES = {"buoyancy":([32.,120.],2.,2048), "acoustic":([1000.,10500.],100.,8192),
         "octupole":([43.,170.],2.,2048), "urca":([32.,120.],2.,2048)}


def cold_material(bg, profile):
    """Audit the physical electron law before the normalized stage lift.

    Preserve the old mass interpolation, gate and Tolman temperature.
    The added spectator stiffness is arbitrary: its slope and flux vanish.
    """
    n,h = _grid(bg,2049)
    e,q,qd,_,d,_,_,a,_ = bg.eos.base.props(n)
    ce = (q+qd)/(e+q)
    _,cf = bg.eos.response(n)
    y = bg.eos.base.Y(np.log(n))
    mn = _mass_curve(bg.eos,None)(np.log(n))
    masses = np.column_stack((mn,mn-(MN-_MP)))
    t = .5*np.exp(h-bg.surface_h)/np.sqrt(1-2*bg.mass_geom_km/bg.radius_km)
    u = np.clip((n-.16)/.04,0.,1.)
    ell = u**2*(3-2*u)*np.array([
        _slope(r,temp,v,v,m,ME) for r,temp,v,m in zip(n,t,y,masses,strict=True)])
    # A change of coordinates from diag(a,a) gives nonzero cross curvature
    # without changing the accessible equilibrium or its physical stiffness.
    H = a[:,None,None]*np.array([[1.,1.],[1.,2.]])
    L = np.zeros_like(H)
    L[:,0,0] = ell
    D,b = inverse_poles(ce,e+q,H,np.column_stack((d,np.zeros_like(d))),L)
    knots,nu = np.asarray(profile[1:]).T
    if not np.array_equal(knots,h) or not np.all(b[:,0]==0.) or not np.any(nu>0):
        raise ArithmeticError("cold grid or spectator rank changed")
    ref = (cf-ce)/(ce*cf)
    rate = float(np.max(abs((ell*a)[nu>0]/nu[nu>0]-1)))
    gap = float(np.max(abs(D.sum(axis=1)-ref)))
    pole = float(np.max(abs(b[:,1]-nu*ce/cf)))
    # Include the switch itself, where both poles vanish and the ordering
    # inside the degenerate eigenspace has no physical meaning.
    error = 0.
    lapse = .5/t
    for f in (.003, 36.-.001j, 104.-.001j, 2000.):
        z = -2j*np.pi*f/lapse
        old = 1/ce-ref*z/(z+nu*ce/cf)
        new = 1/ce-(D*z[:,None]/(z[:,None]+b)).sum(axis=1)
        error = max(error,float(np.max(abs(old-new))))
    if not (rate<1e-13 and gap<1e-13 and pole<1e-13 and error<1e-13):
        raise ArithmeticError((rate,gap,pole,error))
    return dict(knots=len(n),positive_rates=int(np.sum(nu>0)),rate_relative=rate,
                gap_absolute=gap,pole_absolute_s_inv=pole,inverse_absolute=error)


def run():
    if digest(REFERENCE)!=PIN:
        raise ValueError("old single-channel reference changed")
    reference = read_json(REFERENCE)
    runtime = _runtime()
    bg,gap,source = prepare_sfho(.55,native_samples=32769,response_points=2049)
    profile,_ = sfho_modified_urca(bg,kbt_infinity_mev=.5,points=2049)
    out = dict(schema="ns_cowling.scalar_limit.v1",reference_sha256=PIN,seed=None,
               reference_commit="0c02e6a1dd2ac291f18a725d549ef9e4c076fe66",
               script_sha256=digest(__file__),sources_sha256=runtime["sources_sha256"],
               python=runtime["python"],model=source,
               cold_material=cold_material(bg,profile),comparisons=[],passed=False)
    for name,(window,step,n) in CASES.items():
        case = reference["cases"][name]
        base = case["levels"][-1]
        rate = profile if name=="urca" else 100.
        r = recover_scalar(bg,window,inverse_gap=gap,rate_s_inv=rate,step_hz=step,
                           ell=case["ell"],base_intervals=n)
        if (r["status"]!="LOCAL_REACTION_PATH_CHECKED" or
                r["response"]["rate_sha256"]!=base["rate_sha256"] or
                r["seed_window"]["survey"]["response_sha256"]!=base["response_sha256"]):
            raise ArithmeticError((name,r["reason"] or "incompatible response"))
        for old,new in zip(base["modes"],r["modes"],strict=True):
            if not all(old[k]==new[k] for k in ("frozen_label","signed_seed_order","frozen_hz")):
                raise ArithmeticError("frozen ancestor changed")
            v = complex(new["real_hz"],new["imag_hz"])
            z = complex(old["real_hz"],old["imag_hz"])
            item = dict(case=name,ell=case["ell"],label=old["frozen_label"],
                        matrix_hz=[v.real,v.imag],single_hz=[z.real,z.imag],
                        difference_hz=abs(v-z),imag_difference_hz=abs(v.imag-z.imag))
            print(item,flush=True)
            out["comparisons"].append(item)
    out["passed"] = len(out["comparisons"])==9 and all(
        x["difference_hz"]<1e-9 and x["imag_difference_hz"]<1e-10 for x in out["comparisons"])
    if runtime!=_runtime() or digest(REFERENCE)!=PIN or digest(__file__)!=out["script_sha256"]:
        raise RuntimeError("sources changed during replay")
    return out


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    if args.output.is_symlink() or args.output.exists():
        parser.error("choose a new output path")
    report = run()
    write_json(args.output,report)
    raise SystemExit(int(not report["passed"]))
