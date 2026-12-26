"""Reproduce the fixed-star two-current experiment, including channel removal."""
import argparse
import math
from pathlib import Path
import subprocess
import sys

import numpy as np

from compose_cowling._run_io import digest, read_json, write_json
from compose_eos.artifact import digest as hash_value
from compose_modes import continue_matrix, inverse_poles
from compose_modes.cowling_cli import _runtime
from compose_modes.muon_star import prepare_npemu
from compose_modes.muon_rates import npemu_mobility
from validation.reference.matrix_pressure import pressure_root


# Reference point and one variation per axis. Keep the actual branch window fixed.
MESHES = ((513,129,8193),(257,129,8193),(1025,129,8193),(513,65,8193),(513,129,32769))


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def load(directory,mesh,runtime,generate):
    q,c,n = mesh
    path = directory/f"m-{q}-{c}-{n}.json"
    if generate:
        subprocess.run([sys.executable,"-m","compose_modes.cli","sfho-npemu",
                        "--density-fm3",".55","--window-hz","32","85","--step-hz","2",
                        "--ell","2","--response-points",str(q),"--core-points",str(c),
                        "--native-samples",str(n),"--output",str(path)],check=True)
    r = read_json(path)
    model = r["source_model"]
    star = model["star"]
    survey = r["seed_window"]["survey"]
    profile = r["response"]["profile"]
    require(r["status"]=="LOCAL_REACTION_PATH_CHECKED" and r["runtime"]==runtime and
            r["seed"] is None and r["steps"]==2 and r["completeness"]=="NOT_CERTIFIED" and
            survey["base_intervals"]==2048 and survey["initial_step_hz"]==2. and
            survey["ell"]==2 and survey["m"]==0 and survey["window_hz"]==[32.,85.]
            and (star["response_points"],star["core_points"],star["tov"]["native_samples"])==mesh
            and star["density_fm3"]==.55 and star["surface_h"]==3e-8 and star["entropy_kB"]==.08
            and hash_value(profile)==model["profile_sha256"]==r["response"]["profile_sha256"]
            and [[h,a+b] for h,a,b,_,_ in profile]==survey["inverse_gap"],"replay mismatch")
    labels = ["g2","g1"]
    require([m["frozen_label"] for m in r["modes"]]==labels,"unexpected frozen branch set")
    defects = []
    for pathrow,steps in zip(r["paths"],(2,4),strict=True):
        require([v["fraction"] for v in pathrow["samples"]]==
                [(i+1)/steps for i in range(steps)],"incomplete path")
        for v in pathrow["samples"]:
            require([m["frozen_label"] for m in v["branches"]]==labels,"path drift")
            for mode in v["branches"]:
                require(mode["imag_hz"]<0 and mode["matching"]<1e-9 and mode["overlap"]>.97 and
                        0<=mode["work_relative_error"]<.001,"failed work or profile check")
                defects.append(mode["work_relative_error"])
        for branch in pathrow["samples"][-1]["branches"]:
            checks = branch["contour"]["checks"]
            require([m["samples"] for m in checks]==[12,24] and all(
                abs(m["turns"]-1)<1e-6 and m["max_step_rad"]<math.pi/2 for m in checks),
                "local count")
    for m,last in zip(r["modes"],r["paths"][-1]["samples"][-1]["branches"],strict=True):
        require(all(m[k]==last[k] for k in ("real_hz","imag_hz")) and m["refinement_overlap"]>.999,
                "mode and final path differ")
    return dict(mesh=mesh,sha256=digest(path),matrix_sha256=model["matrix_sha256"],
                profile_sha256=model["profile_sha256"],modes=r["modes"],
                max_work_defect=max(defects)),model,profile


def verify_matrices(bg,rows,profile,meta):
    h,mu,H,d = (np.array([r[k] for r in rows]) for k in ("h","mu_b","H","yprime"))
    L,source = npemu_mobility(rows)
    ce = bg.eos.sound_speed2_grid(h)
    gap,b = inverse_poles(ce,mu,H,d,L)
    require(meta["kinetics"]==source and
            np.array_equal(np.column_stack((h,gap,b)),np.asarray(profile)[1:]),"material replay")
    # Compare to a simultaneous solve for the two original fractions. This
    # does not diagonalize the generator or use the reduced mass matrix.
    generator = L@H
    errors = []
    lapse = np.exp(.5*math.log1p(-2*bg.mass_geom_km/bg.radius_km)+bg.surface_h-h)
    freqs = (.01,1.,2.-.25j,38.-.15j,61.-.07j,2000.)
    for f in freqs:
        s = -1j*math.tau*f/lapse
        y = np.linalg.solve(s[:,None,None]*np.eye(2)+generator,generator@d[...,None])[...,0]
        chi = ce+np.einsum("ni,nij,nj->n",d,H,d-y)/mu
        inverse = 1/ce-(gap*s[:,None]/(b+s[:,None])).sum(axis=1)
        errors.append(float(max(abs(chi*inverse-1))))
    require(max(errors)<5e-13,"direct chemical response")
    ablations = {}
    for j,label in enumerate(("electron_only","muon_only")):
        single = np.zeros_like(L)
        single[:,j,j] = L[:,j,j]
        weights,rates = inverse_poles(ce,mu,H,d,single)
        require(np.all(rates[:,0]==0) and np.any(weights[:,0]>0),"missing conserved fraction")
        table = [profile[0]]+np.column_stack((h,weights,rates)).tolist()
        test = continue_matrix(bg,[32.,85.],profile=table)
        require(test["status"]=="LOCAL_REACTION_PATH_CHECKED" and
                [m["frozen_label"] for m in test["modes"]]==["g2","g1"],"channel removal")
        ablations[label] = dict(modes=test["modes"],central_residual_gap=weights[-1,0].item(),
                                profile_sha256=hash_value(table))
    return dict(sample_count=len(h)*len(freqs),direct_inverse_errors=errors,
                min_eigenvalue_H_mev=float(np.linalg.eigvalsh(H).min()),
                min_pole_separation_s_inv=float(np.min(b[:,1]-b[:,0])),
                central_chemical_rates_s_inv=sorted(np.linalg.eigvals(generator[-1]).tolist()),
                ablations=ablations)


def study(directory,generate):
    inputs = [Path(__file__),Path(__file__).with_name("matrix_pressure.py")]
    sources = {f.name:digest(f) for f in inputs}
    runtime = _runtime()
    receipts = [load(directory,q,runtime,generate) for q in MESHES]
    levels = [t[0] for t in receipts]
    _,model,profile = receipts[0]
    bg,rows,meta = prepare_npemu(.55,response_points=513)
    require(meta==model["star"],"inconsistent stellar input")
    diagnostics = verify_matrices(bg,rows,profile,model)
    print(diagnostics,flush=True)
    comparisons = []
    for modes in zip(*(r["modes"] for r in levels),strict=True):
        mode = modes[0]
        z = complex(mode["real_hz"],mode["imag_hz"])
        p = pressure_root(bg,z,profile)
        seq = np.array([complex(m["real_hz"],m["imag_hz"]) for m in modes])
        drift = float(np.ptp(seq.real)+max(m["refinement_shift_hz"] for m in modes))
        imag = float((np.ptp(seq.imag)+max(m["imag_shift_hz"] for m in modes))/abs(z.imag))
        check = dict(label=mode["frozen_label"],pressure_hz=[p.real,p.imag],
                     pressure_difference_hz=abs(z-p),real_indicator_hz=drift,
                     relative_imag_indicator=imag,checked=bool(
                         drift<=.001 and imag<=.002 and abs(z-p)<1e-5
                         and abs(z.imag-p.imag)<1e-5*abs(z.imag)))
        print(check,flush=True)
        comparisons.append(check)
    require(runtime==_runtime() and all(sources[f.name]==digest(f) for f in inputs),
            "source change during validation")
    return dict(schema="ns_cowling.npemu_study.v1",reference_sha256=sources,seed=None,
                sources_sha256=runtime["sources_sha256"],python=runtime["python"],ell=2,m=0,
                levels=levels,model=model,diagnostics=diagnostics,comparisons=comparisons,
                passed=all(x["checked"] for x in comparisons),completeness="NOT_CERTIFIED")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory",type=Path,required=True)
    parser.add_argument("--generate",action="store_true")
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    if args.output.is_symlink() or args.output.exists():
        parser.error("choose a fresh path")
    result = study(args.directory,args.generate)
    write_json(args.output,result)
    raise SystemExit(int(not result["passed"]))
