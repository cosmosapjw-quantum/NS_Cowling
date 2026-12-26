"""Measure finite-rate mesh drift and compare the pressure discretization.

Run each --case in an empty subdirectory. Then consolidate with --output.
See FINITE_REACTIONS.md for the physical scope and the pre-set tolerances.
"""
import argparse
from pathlib import Path
import subprocess
import sys

from compose_cowling._run_io import digest, digest_obj, read_json, write_json
from compose_modes import prepare_sfho
from compose_modes.beta_rates import sfho_modified_urca
from compose_modes.cowling_cli import _runtime
from validation.reference.finite_pressure import pressure_root

_CASES = {
    "buoyancy": ([32.,120.],2.,2048,["g2","g1"]),
    "acoustic": ([1000.,10500.],100.,8192,["f","p1","p2"]),
    "octupole": ([43.,170.],2.,2048,["g2","g1"]),
    "urca": ([32.,120.],2.,2048,["g2","g1"]),
}
_MESHES = ((8193,513),(16385,1025),(32769,2049))


def check(ok, message):
    if not ok:
        raise ValueError(message)


def produce(directory, name):
    out = directory/name
    out.mkdir(parents=True,exist_ok=False)
    window,step,n,_ = _CASES[name]
    rate = ["--murca-kbt-infinity-mev",".5"] if name=="urca" else ["--rate-s-inv","100"]
    for samples,q in _MESHES:
        subprocess.run([sys.executable,"-m","compose_modes.cli","sfho-reactive",
                        "--density-fm3",".55","--step-hz",str(step),"--window-hz",*map(str,window),
                        "--ell","3" if name=="octupole" else "2","--native-samples",str(samples),"--response-points",str(q),
                        "--base-intervals",str(n),*rate,"--output",str(out/f"{q}.json")],check=True)


def load(file, runtime, name, samples, points):
    window,step,n,labels = _CASES[name]
    r = read_json(file)
    check(r["runtime"]==runtime and r["seed"] is None,"runtime or seed mismatch")
    check(r["status"]=="LOCAL_REACTION_PATH_CHECKED" and r["reason"] is None
          and r["steps"]==2 and r["completeness"]=="NOT_CERTIFIED","unresolved receipt")
    bg,gap,meta = prepare_sfho(.55,native_samples=samples,response_points=points)
    survey = r["seed_window"]["survey"]
    check(r["source_model"]==meta and survey["inverse_gap"]==gap and
          survey["window_hz"]==window and survey["initial_step_hz"]==step and
          survey["base_intervals"]==n and survey["ell"]==(3 if name=="octupole" else 2) and survey["m"]==0,
          "stellar model or scan mismatch")
    rate,source = (sfho_modified_urca(bg,kbt_infinity_mev=.5,points=points)
                   if name=="urca" else (100.,dict(kind="constant_trial")))
    check(r["rate_s_inv"]==rate and r["rate_model"]==source and
          r["rate_sha256"]==digest_obj(rate),"rate mismatch")
    check([b["frozen_label"] for b in r["modes"]]==labels,"unexpected branch set")
    checks = []
    for path,steps in zip(r["paths"],[2,4],strict=True):
        check([row["fraction"] for row in path["samples"]]==
              [(j+1)/steps for j in range(steps)],"incomplete path")
        for sample in path["samples"]:
            check([b["frozen_label"] for b in sample["branches"]]==labels,"path labels")
            for b in sample["branches"]:
                check(b["matching"]<1e-9 and b["overlap"]>.97 and b["imag_hz"]<0 and
                      0<=b["work_relative_error"]<.001,"failed work or overlap")
                if sample["fraction"]==1.:
                    contour = b["contour"]["checks"]
                    check([c["samples"] for c in contour]==[12,24] and all(
                        abs(c["turns"]-1)<1e-6 and c["max_step_rad"]<1.571 for c in contour),
                        "ambiguous contour")
                checks.append(b)
    for b,mode in zip(r["paths"][-1]["samples"][-1]["branches"],r["modes"],strict=True):
        check(all(mode[k]==b[k] for k in ("real_hz","imag_hz")) and
              mode["refinement_overlap"]>.999,"final mismatch")
    return dict(receipt_sha256=digest(file),response_sha256=meta["response_sha256"],
                rate_sha256=r["rate_sha256"],native_samples=samples,response_points=points,
                max_work_error=max(b["work_relative_error"] for b in checks),
                min_overlap=min(b["overlap"] for b in checks),
                max_residual=max(b["matching"] for b in checks),modes=r["modes"]),bg,rate,source


def compare(directory, name, runtime):
    levels = []
    for samples,points in _MESHES:
        row,bg,rate,source = load(directory/name/f"{points}.json",runtime,name,samples,points)
        levels.append(row)
    rows = []
    for group in zip(*(level["modes"] for level in levels),strict=True):
        last = group[-1]
        label = last["frozen_label"]
        hz = complex(last["real_hz"],last["imag_hz"])
        a = [m["real_hz"] for m in group]
        b = [m["imag_hz"] for m in group]
        drift = max(a)-min(a)+max(m["refinement_shift_hz"] for m in group)
        damping = (max(b)-min(b)+max(m["imag_shift_hz"] for m in group))/abs(hz.imag)
        tol = max(.001,1.e-5*hz.real)
        result = dict(frozen_label=label,real_indicator_hz=drift,real_target_hz=tol,
                      imaginary_relative_indicator=damping,imaginary_relative_target=.002,
                      mesh_checked=drift<=tol and damping<=.002)
        z = pressure_root(bg,hz,rate,ell=3 if name=="octupole" else 2)
        err = abs(z.imag-hz.imag)/abs(hz.imag)
        result.update(pressure_hz=[z.real,z.imag],pressure_abs_hz=abs(z-hz),
                      pressure_relative_imag=err,pressure_checked=abs(z-hz)<=tol and err<=.002)
        print(name,result,flush=True)
        rows.append(result)
    return dict(ell=3 if name=="octupole" else 2,levels=levels,comparisons=rows,rate_source=source,
                passed=all(r["mesh_checked"] and r["pressure_checked"] for r in rows))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--directory",type=Path,required=True)
    cmd = p.add_mutually_exclusive_group(required=True)
    cmd.add_argument("--case",choices=sorted(_CASES))
    cmd.add_argument("--output",type=Path)
    args = p.parse_args()
    if args.case:
        produce(args.directory,args.case)
        return 0
    check(not args.output.is_symlink() and not args.output.exists(),"choose fresh output")
    runtime = _runtime()
    sources = {p.name:digest(p) for p in (Path(__file__),Path(__file__).with_name("finite_pressure.py"))}
    cases = {name:compare(args.directory,name,runtime) for name in _CASES}
    check(runtime==_runtime() and all(digest(Path(__file__).with_name(n))==sha
          for n,sha in sources.items()),"runtime changed")
    ok = all(case["passed"] for case in cases.values())
    write_json(args.output,dict(schema="ns_cowling.reactive_study.v1",density_fm3=.55,
        rate_s_inv_trial=100.,murca_kbt_infinity_mev=.5,seed=None,checks_passed=ok,
        reference_sha256=sources,source_sha256=runtime["sources_sha256"],
        python=runtime["python"],cases=cases))
    return 0 if ok else 1


if __name__=="__main__":
    raise SystemExit(main())
