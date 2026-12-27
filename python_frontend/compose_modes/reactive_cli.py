"""Run a local SFHo continuation with explicit rate provenance."""
import json
import os
import tempfile
from pathlib import Path

from compose_cowling._run_io import digest, strict_json, write_json
from .cowling_cli import _runtime
from .frozen_eos import prepare_sfho
from .reactive import continue_reactive


def add_arguments(parser, *, multicomponent=False):
    parser.add_argument("--density-fm3",type=float,required=True)
    parser.add_argument("--window-hz",type=float,nargs=2,required=True)
    parser.add_argument("--step-hz",type=float,default=2.)
    parser.add_argument("--ell",type=int,default=2)
    parser.add_argument("--m",type=int,default=0)
    parser.add_argument("--base-intervals",type=int,default=2048)
    parser.add_argument("--steps",type=int,default=2)
    parser.add_argument("--native-samples",type=int,default=8193)
    parser.add_argument("--response-points",type=int,default=513 if multicomponent else 1025)
    parser.add_argument("--surface-h",type=float,default=3e-8)
    parser.add_argument("--output",type=Path,required=True)
    if multicomponent:
        parser.add_argument("--core-points",type=int,choices=(65,129),default=129)
        return
    rate = parser.add_mutually_exclusive_group(required=True)
    rate.add_argument("--rate-s-inv",type=float,help="Constant trial proper rate")
    rate.add_argument("--rate-table",type=Path,help="JSON rows [h, proper rate in 1/s]")
    rate.add_argument("--murca-kbt-infinity-mev",type=float,help="Unpaired npe model")


def run(a):
    if a.output.exists() or a.output.is_symlink():
        raise ValueError("choose a new receipt path")
    runtime = _runtime()
    if a.cmd=="sfho-joined":
        from .joined import joined_spectrum
        result = joined_spectrum(a.density_fm3, a.window_hz, core_points=a.core_points,
                                 native_samples=a.native_samples, response_points=a.response_points,
                                 surface_h=a.surface_h, ell=a.ell, m=a.m, base_intervals=a.base_intervals,
                                 step_hz=a.step_hz, steps=a.steps, join_end=a.join_end, rate_end=a.rate_end)
    elif a.cmd=="sfho-npemu":
        from .npemu import npemu_spectrum
        result = npemu_spectrum(a.density_fm3,a.window_hz,core_points=a.core_points,
                                native_samples=a.native_samples,response_points=a.response_points,
                                surface_h=a.surface_h,ell=a.ell,m=a.m,base_intervals=a.base_intervals,
                                step_hz=a.step_hz,steps=a.steps)
    else:
        result = _scalar(a)
    if runtime!=_runtime():
        raise RuntimeError("source or runtime changed during continuation")
    result["runtime"] = runtime
    return _publish(a.output,result)


def _scalar(a):
    bg,gap,model = prepare_sfho(a.density_fm3,surface_h=a.surface_h,
                                native_samples=a.native_samples,response_points=a.response_points)
    if a.rate_table is not None:
        import hashlib
        raw = a.rate_table.read_bytes()
        rate = strict_json(raw)
        if not isinstance(rate,list):
            raise ValueError("expected JSON array")
        meta = dict(kind="supplied",input_sha256=hashlib.sha256(raw).hexdigest())
    elif a.rate_s_inv is not None:
        rate = a.rate_s_inv
        meta = dict(kind="constant_trial")
    else:
        from .beta_rates import sfho_modified_urca
        rate,meta = sfho_modified_urca(bg,kbt_infinity_mev=a.murca_kbt_infinity_mev,
                                      points=a.response_points)
    result = continue_reactive(bg,a.window_hz,inverse_gap=gap,rate_s_inv=rate,ell=a.ell,m=a.m,
                               base_intervals=a.base_intervals,step_hz=a.step_hz,steps=a.steps)
    result.update(source_model=model,rate_model=meta,seed=None)
    return result


def _publish(output,result):
    # Publish without overwriting a concurrent run or an existing receipt.
    output.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as stage:
        fresh = Path(stage)/"receipt.json"
        write_json(fresh,result)
        os.link(fresh,output)
        fd = os.open(output.parent,os.O_RDONLY|os.O_DIRECTORY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)
    print(json.dumps(dict(status=result["status"],reason=result["reason"],
                          output=str(output),sha256=digest(output)),allow_nan=False))
    return 1 if result["status"]=="UNRESOLVED" else 0
