"""Read back generated outputs: scientific checks and explicit scope."""
import json
from pathlib import Path
import numpy as np

here=Path(__file__).resolve().parent
env=json.loads((here/"envelope_results.json").read_text())
flux=json.loads((here/"traction_results.json").read_text())
paired=json.loads((here/"paired_results.json").read_text())
assert set(env["models"])==set(flux)=={"A1","A2","B1","B2","APR1","APR2"}
assert set(paired["models"])=={"A1","A2","B1","B2"}
fe_err=fe_grid=method_diff=0.
for key,m in env["models"].items():
    seq=m["torsion"]
    assert [x["divisions"] for x in seq]==[4,8,16,32,64]
    assert all(x["nodes"]==[0,1,2] for x in seq)
    hi=np.array(seq[-1]["Hz"])
    ref=env["tables"][key]["f_cowling"]
    fe_err=max(fe_err,max(abs(hi/ref-1)))
    fe_grid=max(fe_grid,max(abs(hi/seq[-2]["Hz"]-1)))
    method_diff=max(method_diff,max(abs(np.array(flux[key][-1]["Hz"])/hi-1)))
    assert 0.999< m["inverse"]["base_pressure_by_radius"]/env["printed_base_pressure"] <1.
assert fe_err<1e-4 and fe_grid<3e-6 and method_diff<1e-6
assert any(v["residual_printing_corner_range"]["Rc_m"][1]<0 for v in env["models"].values())
print("6 envelopes, 18 finite-element roots, 18 independent flux roots at finest resolution.")
print("max relative FE-to-SA, FE grid refinement, flux-to-FE",fe_err,fe_grid,method_diff)
