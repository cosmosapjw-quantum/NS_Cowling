#!/usr/bin/env python3
"""Replay historical bracket probes without per-frequency background copies."""
import argparse,json,math,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"python_frontend"))
from compose_cowling.solver import cell_artifact
from compose_eos.artifact import atomic_json,admit_large

def main(family):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run-root",type=Path,required=True)
    p.add_argument("--receipt",type=Path,required=True)
    p.add_argument("--limit",type=int,help="Bound the number of EOS models for a small replay")
    p.add_argument("--estimated-peak-bytes",type=int,help="Required for a full cohort")
    a=p.parse_args()
    r=a.run_root.resolve()
    run=json.loads((r/"spectra_rerun_v2/spectrum_runs_v2.json").read_text())
    br=json.loads((r/"mass_brackets/mass_brackets_v1.json").read_text())
    bm={x["name"]:x for x in br["entries"]}
    if family=="f":
        names=[e["name"] for e in run["entries"] if e["status"]!="ok" and e["name"].startswith("GPPVA_FSU2__BBB_BHF2")]
        fs=(2000.,2250.,2500.)
    else:
        names=[e["name"] for e in run["entries"] if e["status"]=="ok" and e["name"].split("__")[1]=="GM_GM1"]
        fs=(6000.,6250.)
    if a.limit is None:
        if a.estimated_peak_bytes is None: p.error("Full cohort requires --estimated-peak-bytes")
        admit_large(a.estimated_peak_bytes)
    else:
        if a.limit<1: p.error("--limit must be positive")
        names=names[:a.limit]
        # A large requested subset is still a large batch.
        if len(names)>1:
            if a.estimated_peak_bytes is None:p.error("Multiple models require a peak estimate")
            admit_large(a.estimated_peak_bytes)
    rows=[]
    for name in names:
        table=r/"projected_tables"/f"{name}.csv"
        from compose_cowling.solver import _surface_pressure
        lo,hi=bm[name]["bracket_pa"]
        common=dict(method="dopri",shooting="matched",match_index=72,split_index=69,
             alpha=0.0,pc_pa=math.sqrt(lo*hi),p_cut_pa=_surface_pressure(table),r0_m=10.0,
             target_mass_kg=2.644606257493485e30,pc_lo_pa=lo,pc_hi_pa=hi,
             rtol=1e-9,mode_rtol=1e-9,step_cap=0.05,mass_rtol=1e-10,root_atol_hz=1e-8,
             residual_tol=1e-6,nmode=2,emit_mode_profiles=False)
        for f in fs:
            try:
                a0=cell_artifact(table,"shot",{**common,"frequency_hz":f})
                v=json.loads((a0.path/"result.json").read_text())
                rows.append({"name":name,"frequency_hz":f,"status":v["status"],"residual":v["f_residual"],
                             "result":a0.ref("result.json"),"background":a0.manifest["spec"]["background_profile"]})
            except Exception as exc:
                rows.append({"name":name,"frequency_hz":f,"status":"FAIL","error":str(exc)})
            atomic_json(a.receipt,{"complete":False,"entries":rows})
    atomic_json(a.receipt,{"complete":True,"entries":rows})
    print(json.dumps({"count":len(rows),"failures":sum(v["status"]!="ok" for v in rows)}))
    return 2 if any(v["status"]!="ok" for v in rows) else 0
