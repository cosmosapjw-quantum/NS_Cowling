"""N12 representative profile and bounded native EOS reuse/batch probes.

Run outside the 14 timing samples. This is diagnostic only, does not mutate
the production solver or introduce a competing numerical algorithm.
"""
import cProfile, pstats, sys, time, json, math, hashlib, statistics
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"python_frontend"))
import numpy as np
from compose_cowling import _run_worker as w
from compose_eos.native_source_state import NativeSourceEOS
from compose_cowling._run_io import read_json,write_json

def profile_one(case,folder):
    a=folder/"cold_run"/case/"run/cases"/case/"g000001"
    c=read_json(a/"case.json");b=read_json(a/"build_selection.json")
    ref=read_json(a/"worker_result.json")
    pr=cProfile.Profile();t=time.perf_counter();pr.enable()
    got=w.execute(c,a/"representation.json",b)
    pr.disable();elapsed=time.perf_counter()-t
    assert got==ref,"instrumentation altered actual scientific payload"
    st=pstats.Stats(pr)
    rows=[]
    for (path,line,name),v in st.stats.items():
        cc,n,own,cum,callers=v
        if "compose_cowling" in path or "compose_eos" in path:
            rows.append(dict(file=path,line=line,function=name,primitive_calls=cc,calls=n,own_s=own,cumulative_s=cum))
    rows.sort(key=lambda v:-v["cumulative_s"])
    pick=lambda names:[x for x in rows if x["function"] in names]
    return dict(case=case,wall_s=elapsed,exact_science=True,total_profile_s=st.total_tt,
        stage_functions=pick({"prepare_eos","solve_tov_contract","solve_background_native","solve_sharp_background_native",
            "__init__","search_sharp_window","search_smooth_window","solve_mode","physical_profile","prepare_profile",
            "phase_signature","kinetic_pair","select_identity","_native_library","evaluate_many","state_at_enthalpy",
            "root_polish_diagnostics","_native_source_exact_root","_shoot","_matched_shot"}),
        top_cumulative=rows[:30],top_exclusive=sorted(rows,key=lambda v:-v["own_s"])[:30],
        caveat="profile times are instrumented and inclusive call totals can overlap; excluded from official timings")

def probe(folder):
    a=folder/"cold_run/B09/run/cases/B09/g000001"
    c=read_json(a/"case.json");r=read_json(a/"worker_result.json")
    e,_,analytic=w.prepare_eos(c,a/"representation.json");assert not analytic and isinstance(e,NativeSourceEOS)
    # Every profile row is an actual query from the frozen scientific output.
    # Never merge the two one-sided traces at the Maxwell event.
    keys=[]
    for z in r["evidence"]["candidates"]:
        for q in z["resolutions"].values():
            if q["status"]!="evaluated":continue
            for row in q["profile"]:
                h=float(row["h"]);side="high" if row["phase_index"]==0 else "low"
                keys.append((h,side))
    unique=list(dict.fromkeys(keys));fields=("n","p","epsilon","mu","cs2_over_c2")
    def scalar():
        return np.array([[s[k] for k in fields] for h,side in keys for s in [e.state_at_enthalpy(h,side)]])
    def reuse():
        vals={(h,side):e.state_at_enthalpy(h,side) for h,side in unique}
        return np.array([[vals[x][k] for k in fields] for x in keys])
    def batch():
        vals={}
        for side in ("high","low"):
            hs=[h for h,z in unique if z==side]
            a,_=e.evaluate_many(hs,side)
            vals.update({(h,side):v for h,v in zip(hs,a.T)})
        return np.array([vals[x] for x in keys])
    methods={"scalar":scalar,"same_state_reuse":reuse,"phase_local_batch":batch}
    ref=scalar();times={k:[] for k in methods};checks={}
    for k,fn in methods.items():
        got=fn();checks[k]=dict(exact=bool(np.array_equal(ref,got)),max_relative=float(np.max(np.abs(ref-got)/np.maximum(np.abs(ref),np.finfo(float).tiny))))
    for i in range(7):
        for k in (list(methods) if i%2==0 else list(methods)[::-1]):
            t=time.perf_counter();got=methods[k]();times[k].append(time.perf_counter()-t)
            assert np.array_equal(ref,got)
    return dict(total_queries=len(keys),unique_phase_queries=len(unique),duplicate_queries=len(keys)-len(unique),
        checks=checks,timing_samples=times,median_seconds={k:statistics.median(v) for k,v in times.items()},
        scope="exact same native source-state queries only, no geometry or root/identity cost; not end-to-end speedup; no production adoption")
if __name__=="__main__":
    folder=Path(sys.argv[1]).resolve();out=Path(sys.argv[2])
    a={"profiles":{}}
    for c in ("B05","B09"):
        a["profiles"][c]=profile_one(c,folder)
        print(c,a["profiles"][c]["wall_s"],[(x["function"],round(x["cumulative_s"],4)) for x in a["profiles"][c]["top_cumulative"][:12]],flush=True)
    a["source_query_probe"]=probe(folder)
    print("SOURCE_QUERY",a["source_query_probe"],flush=True)
    write_json(out,a)
