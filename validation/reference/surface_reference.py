"""Independent reference-only finite surface model dependence."""
import sys,json,time
from pathlib import Path
from independent_source_cowling import Source,background,spectrum_source
a=Path(sys.argv[1]);d=json.loads((a/"source_reference.json").read_text())
out={}
for key in ("B09","B10"):
    r=d["cases"][key];e=Source(r["model"])
    levels=[]
    for hs in (1e-8,3e-9):
        try:
            b=background(e,r["n_c_fm3"],hs,tol=3e-12,max_step=.015)
            z=spectrum_source(e,b,r["conversion"],4096,gauss=8)
            for q in z["modes"]:q.pop("profiles")
            levels.append(dict(status="evaluated",result=z))
        except (ValueError,RuntimeError,ArithmeticError) as ex:levels.append(dict(status="unresolved",surface_h=hs,reason=str(ex)))
    out[key]=dict(baseline=r["levels"][-1],levels=levels,scope="different physical cutoff, including radius and time normalization; not fixed-model numerical uncertainty")
    print(key,[(x.get("result",{}).get("surface_h"),x["status"],[(q["frequency_hz"],q["W_total"],q["V_total"]) for q in x.get("result",{}).get("modes",[])[:4]]) for x in levels],flush=True)
(a/"surface_reference.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
