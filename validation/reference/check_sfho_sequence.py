"""Reproduce and condense two SFHo density paths and four refinement runs.

Run with --generate in a new directory, or pass six existing local receipts
from this same source revision. Results are measured diagnostics. They cannot
establish a complete spectrum or an astrophysical error bound.
"""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys

from compose_cowling._run_io import digest as file_sha, strict_json, write_json
from compose_eos.artifact import digest
from compose_modes import prepare_sfho
from compose_modes.cowling_cli import _runtime
from compose_modes.sfho_spectrum import _compare
from validation.reference.sfho_pressure import pressure_mismatch


def check(ok,reason):
    if not ok:
        raise ValueError(reason)


def requests():
    ns = [float(format(.35+i*.20/48,".10f")) for i in range(49)]
    for ell in (2,3):
        yield f"range-{ell}",ns,ell,[10*ell+10,185],1,2048
    for name,bounds,step,n in (("g",[30,400],1,2048),("ac",[1000,8500],110,8192)):
        for nc in (35,55):
            yield f"sf-{name}{nc}",[nc/100],2,bounds,step,n


def load(directory,generate,runtime,case):
    tag,ns,ell,bounds,step,n = case
    file = directory/(tag+".json")
    if generate:
        argv = [sys.executable,"-m","compose_modes.cli","sfho","--density-fm3",*map(str,ns),
                "--window-hz",*map(str,bounds),"--step-hz",str(step),"--ell",str(ell),
                "--base-intervals",str(n),"--output",str(file)]
        if len(ns)==1:
            argv.append("--refine")
        subprocess.run(argv,check=True)
    raw = file.read_bytes()
    r = strict_json(raw)
    check(r["runtime"]==runtime,"runtime identity changed")
    check(r["request"]==dict(densities_fm3=ns,ell=ell,m=0,window_hz=bounds,surface_h=3e-8,
        step_hz=step,base_intervals=n,seed=None,refine=len(ns)==1),"request mismatch")
    check(not r["reason"] and r["completeness"]=="NOT_CERTIFIED","unresolved receipt")
    samples = r["samples"] if len(ns)>1 else r["levels"]
    models = r["source_models"] if len(ns)>1 else [s["source_models"][0] for s in samples]
    check(len(samples)==(len(ns) if len(ns)>1 else 3),"wrong sample count")
    for j,(sample,model) in enumerate(zip(samples,models,strict=True)):
        density = ns[j] if len(ns)>1 else ns[0]
        scan = sample["survey"]
        check(sample["status"]=="SIGNED_WINDOW_CHECKED" and scan["ell"]==ell and
              scan["window_hz"]==bounds and model["density_fm3"]==density and
              model["response_sha256"]==scan["response_sha256"]==digest(scan["inverse_gap"]),
              "unverified response")
        orders = [q["signed_order"] for q in sample["modes"]]
        check(len(sample["levels"])==2 and all(lev["orders"]==orders and
              0<=lev["gram_defect"]<.002 for lev in sample["levels"]),"phase/Gram mismatch")
        check(all(q["p_nodes"]-q["g_nodes"]==q["signed_order"] and
              q["refinement_overlap"]>=.999 for q in sample["modes"]),"profile drift")
    return r,file_sha(file)


def paths(r):
    check(r["status"]=="LOCAL_PATH_CHECKED" and len(r["edges"])==72,"failed path")
    check([(e["start"],e["end"]) for e in r["edges"]]==
          [(i,i+d) for d in (1,2) for i in range(0,49-d,d)],"missing edges")
    for edge in r["edges"]:
        check(not edge["issues"] and len(edge["pairs"])==2 and all(
              p["previous"]==p["current"] and p["overlap"]>=.9 and p["margin"]>=.06
              for p in edge["pairs"]),"ambiguous pairing")
    check([q["label"] for q in r["branches"]]==["g2","g1"],"unexpected branch set")
    for j,b in enumerate(r["branches"]):
        check(all(q["modes"][j]["label"]==b["label"] and q["modes"][j]["frequency_hz"]==hz
                  for q,hz in zip(r["samples"],b["frequency_hz"],strict=True)),"path mismatch")
    return dict(branches=r["branches"],edges=len(r["edges"]),
                max_gram_defect=max(l["gram_defect"] for s in r["samples"] for l in s["levels"]),
                min_resolution_overlap=min(q["refinement_overlap"] for s in r["samples"]
                                           for q in s["modes"]))


def refinement(r,model_cache):
    comparison,reason = _compare(r["levels"],1e-5,.001)
    check(not reason and comparison==r["sensitivity"] and
          r["status"]=="SAMPLED_DRIFT_CHECKED","drift mismatch")
    nc = r["request"]["densities_fm3"][0]
    if nc not in model_cache:
        model_cache[nc] = prepare_sfho(nc,native_samples=32769,response_points=2049)
    bg,gap,meta = model_cache[nc]
    check(meta==r["levels"][-1]["source_models"][0] and
          digest(gap)==meta["response_sha256"],"source mismatch")
    for q in comparison:
        f = q["frequency_hz"][-1]
        values = [pressure_mismatch(bg,f+df) for df in (-.01,.01)]
        check(all(map(math.isfinite,values)) and values[0]*values[1]<0,"pressure bracket")
        q["pressure_determinant_at_minus_plus_0.01_hz"] = values
    return dict(model=meta,comparisons=comparison)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--directory",required=True,type=Path)
    p.add_argument("--output",required=True,type=Path)
    p.add_argument("--generate",action="store_true")
    args = p.parse_args()
    if args.output.exists() or args.output.is_symlink():
        p.error("provide a new output path")
    if args.generate:
        args.directory.mkdir(mode=0o700,parents=True,exist_ok=False)
    runtime = _runtime()
    checks = {}
    cache = {}
    for case in requests():
        r,h = load(args.directory,args.generate,runtime,case)
        summary = paths(r) if len(case[1])>1 else refinement(r,cache)
        checks[case[0]] = dict(request=r["request"],status=r["status"],
                               receipt_sha256=h,**summary)
    check(runtime==_runtime(),"effective runtime changed")
    write_json(args.output,dict(schema="ns_cowling.sfho_comparison.v1",cases=checks,
        runtime_sha256=runtime["sources_sha256"],python=runtime["python"],
        reference_sha256=file_sha(Path(__file__).with_name("sfho_pressure.py")),
        generator_sha256=file_sha(Path(__file__)),global_completeness=False))


if __name__=="__main__":
    main()
