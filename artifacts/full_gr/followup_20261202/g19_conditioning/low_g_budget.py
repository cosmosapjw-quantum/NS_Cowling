"""Complete the four missing G16 low-g variations on the actual frozen EOS.
Run at repository root with PYTHONPATH=python_frontend:. and OPENBLAS_NUM_THREADS=1.
"""
from pathlib import Path
import importlib.util
import json
from dataclasses import asdict
from hashlib import sha256

import numpy as np

here=Path(__file__).resolve().parent
root=here.parents[3]
original=root/"artifacts/full_gr/G16/finite_audit.py"
spec=importlib.util.spec_from_file_location("g16_local",original)
g=importlib.util.module_from_spec(spec)
spec.loader.exec_module(g)
name="analytic_low_g"
old=json.loads((original.parent/"finite_audit.json").read_text())
eos=g.BackgroundEOS.from_material(g.MaterialModel.analytic(quartic_mev=0.),completion="declared_analytic_to_zero")
base=g.build(eos,.15,max_step_h=.01)
controls=g.cfg["variant_controls"]
fine=g.build(eos,.15,rtol=controls["background_rtol"],atol=controls["background_atol"],
             max_step_h=controls["background_max_step_h"])
hist=old["backgrounds"]["analytic"]
now=g.enc(base.summary())
# Compare all physical provider fields separately from the byte-sensitive
# identity that contains sha(background.py). This follow-up runs after a
# localized endpoint rejection fix. Numerically compare integrated geometry
# and protect the old independent-reference provenance.
semantic=lambda q: {k:v for k,v in q.items() if k!="identity"}
assert semantic(hist["model"])==semantic(now["model"])
assert hist["central_h"]==now["central_h"] and hist["surface_h"]==now["surface_h"]
assert hist["controls"]==now["controls"]
geometry=max(abs(hist[k]/now[k]-1) for k in ("mass_geom_km","radius_km"))
assert geometry<1e-12
def gl6(b,d,row,name,tr,ti):
    record=next(r for r in g.g14["spectral"] if r["id"]=="stratified_g")["comparison"]
    x=record["input"]
    assert x["background"]==hist["identity"] and record["status"]=="PASS_SCOPED"
    assert b.identity==base.identity and (x["closure"],x["sector"],x["ell"],x["time_sign"],x["window"]["sheet"])==(
        d.closure,d.sector,d.ell,d.time_sign,d.sheet)
    anchor=next(r for r in g.g14["spectral"] if r["id"]=="stratified_g")
    ref=g.z(anchor["reference"][-1]["k"])*row["scale"]
    err=record["reference_refinement"]
    assert len(err)==1
    out=g.compare_reference(d,d,row["omega"],ref,real_error=err[0]*row["scale"],imag_error=None,
        real_target=tr,imag_target=ti,method="G14_GL6_LD_oracle",
        correlation="shared physical background and equations; independent numerical discretization/outgoing")
    return dict(out,old_background=hist["identity"],new_background=now["identity"],geometry_relative=geometry)
g.g14_reference=gl6
g.cfg[name]["variants"]=["background","center","surface","interior","exterior_grid","exterior_ray","joint"]
result=g.budgets(name,base,fine)
old_target=old["spectral"][name]["decision"]
# Re-evaluate at the historical numerical targets, in case the tiny numerical
# drift of the base root ever changes the relative target on replay.
d=g.evaluate_budget(result["budget"],target_real=old_target["target_real"],target_imag=old_target["target_imag"],
                    safety=g.accuracy["sign_factor"])
assert result["base"]["status"]=="LOCAL_ROOT_VALIDATED"
assert all(v["status"]=="LOCAL_ROOT_VALIDATED" for v in result["variants"].values())
result["decision"]=d
out=g.enc(dict(case=name,base_commit="009827852fb78ef78b6fab1f71771df22aafb702",
    g16_source_sha256=g.sha(original),g16_data_sha256=g.sha(original.parent/"finite_audit.json"),
    g14_data_sha256=g.sha(original.parent.parent/"G14/finite_audit.json"),
    native=g.native,measurement_counts=g.counts(),base_background=now,fine_background=g.enc(fine.summary()),
    geometry_check=geometry,reused_reference=hist["identity"],actual=result))
(here/"low_g_budget.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print(d.frequency_status,d.total_real,d.target_real,d.damping_status,d.total_imag,d.target_imag,flush=True)
