"""One-star and local density-sequence calculations on a pinned SFHo response."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from compose_cowling._run_io import digest, write_json
from .buoyancy import identify_stratified, track_stratified
from .cowling_cli import _runtime
from .frozen_eos import prepare_sfho


def sfho_spectrum(densities_fm3,window_hz,*,ell=2,m=0,step_hz=2.,surface_h=3e-8,
                  response_points=513,native_samples=4097,base_intervals=2048):
    """Use one positive density or an odd monotone sequence up to 65 points."""
    densities = list(densities_fm3)
    if (not 1<=len(densities)<=65 or len(densities)%2!=1 or
            not all(type(x) in (int,float) and math.isfinite(x) and x>0 for x in densities)):
        raise ValueError("expected an odd number of positive densities (1..65)")
    if not (all(v>u for u,v in zip(densities,densities[1:])) or
            all(v<u for u,v in zip(densities,densities[1:]))):
        raise ValueError("densities must be strictly monotone")
    options = dict(ell=ell,m=m,step_hz=step_hz,base_intervals=base_intervals)
    models = []
    path = []
    for density in densities:
        bg,gap,meta = prepare_sfho(density,surface_h=surface_h,response_points=response_points,
                                   native_samples=native_samples)
        if bg.central_density_fm3!=density or meta["density_fm3"]!=density:
            raise ValueError("requested and actual central density differ")
        path.append((density,bg,gap))
        models.append(meta)
    if len(path)==1:
        report = identify_stratified(bg,window_hz,inverse_gap=gap,**options)
    else:
        report = track_stratified(path,window_hz,**options)
    report["source_models"] = models
    return report


def _compare(levels,rtol,atol_hz):
    """Same finite model, independent changes of TOV and response resolution."""
    if any(r["status"]!="SIGNED_WINDOW_CHECKED" for r in levels):
        return [],"unresolved frequency window"
    labels = [[(v["signed_order"],v["p_nodes"],v["g_nodes"]) for v in r["modes"]]
              for r in levels]
    if not labels[0] or not labels[0]==labels[1]==labels[2]:
        return [],"empty or inconsistent signed orders"
    rows = []
    for modes in zip(*(r["modes"] for r in levels),strict=True):
        f = [q["frequency_hz"] for q in modes]
        last = modes[-1]
        shift = max(abs(v["shift_hz"]) for v in modes)
        spread = max(f)-min(f)
        tolerance = max(atol_hz,rtol*f[-1])
        rows.append(dict(label=last["label"],frequency_hz=f,spread_hz=spread,
                         max_shooting_shift_hz=shift,target_hz=tolerance,
                         within_target=bool(0<=spread+shift<=tolerance)))
    return rows,None if all(q["within_target"] for q in rows) else "sampled drift exceeds target"


def refine_sfho(density_fm3,window_hz,*,ell=2,m=0,step_hz=2.,surface_h=3e-8,
                base_intervals=2048,rtol=1e-5,atol_hz=.001):
    """Three equilibrium/response meshes and two propagation meshes per one star.

    Return the sampled spread and shooting shift. No assumed order of
    convergence. Refuse promotion if a single mode exceeds the stated target.
    """
    if not all(type(x) in (int,float) and math.isfinite(x) and x>0 for x in (rtol,atol_hz)):
        raise ValueError("positive finite sensitivity targets required")
    levels = [sfho_spectrum([density_fm3],window_hz,ell=ell,m=m,step_hz=step_hz,
                            surface_h=surface_h,base_intervals=base_intervals,
                            native_samples=n,response_points=q)
              for n,q in ((8193,513),(16385,1025),(32769,2049))]
    comparisons,reason = _compare(levels,rtol,atol_hz)
    return dict(schema="ns_cowling.sfho_refinement.v1",levels=levels,reason=reason,
                sensitivity=comparisons,rtol=rtol,atol_hz=atol_hz,
                status="SAMPLED_DRIFT_CHECKED" if reason is None else "UNRESOLVED",
                completeness="NOT_CERTIFIED")


def add_arguments(parser: argparse.ArgumentParser):
    parser.add_argument("--density-fm3",type=float,nargs="+",required=True)
    parser.add_argument("--window-hz",type=float,nargs=2,required=True)
    parser.add_argument("--ell",type=int,default=2)
    parser.add_argument("--m",type=int,default=0)
    parser.add_argument("--step-hz",type=float,default=2.)
    parser.add_argument("--surface-h",type=float,default=3e-8)
    parser.add_argument("--base-intervals",type=int,choices=(2048,4096,8192,16384),default=2048)
    parser.add_argument("--refine",action="store_true",help="One star, three background meshes")
    parser.add_argument("--output",type=Path,required=True,help="New receipt path")


def run(args):
    if args.output.is_symlink() or args.output.exists():
        raise ValueError("choose a new receipt path")
    runtime = _runtime()
    options = dict(ell=args.ell,m=args.m,step_hz=args.step_hz,surface_h=args.surface_h,
                   base_intervals=args.base_intervals)
    if args.refine:
        if len(args.density_fm3)!=1:
            raise ValueError("--refine requires one density")
        result = refine_sfho(args.density_fm3[0],args.window_hz,**options)
    else:
        result = sfho_spectrum(args.density_fm3,args.window_hz,**options)
    if runtime!=_runtime():
        raise RuntimeError("runtime changed during calculation")
    result.update(runtime=runtime,request=dict(densities_fm3=args.density_fm3,
                  window_hz=args.window_hz,refine=args.refine,seed=None,**options))
    write_json(args.output,result)
    print(json.dumps(dict(status=result["status"],reason=result["reason"],
                          output=str(args.output),sha256=digest(args.output)),allow_nan=False))
    return 1 if result["status"]=="UNRESOLVED" else 0
