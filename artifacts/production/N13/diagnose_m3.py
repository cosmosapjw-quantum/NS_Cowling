"""Bounded diagnosis of lost historical M3 .9 p1; not replacement replay."""
import sys,json,io,zipfile,math,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"scripts"));sys.path.insert(0,str(ROOT/"python_frontend"))
from run_c17_extended_density import SOURCE,SHA,MODELS
from compose_eos.whole_crust import WholeCrustBarotrope
from compose_eos.stellar_sharp import SharpContractEnthalpyEOS
from compose_eos.stellar_sharp_native import NativeSharpCowlingDVODE,solve_sharp_background_native
from compose_eos.stellar_cowling import CowlingSettings
from compose_eos.root_conditioning import assess_candidate
from compose_cowling._run_io import write_json
raw=SOURCE.read_bytes();assert hashlib.sha256(raw).hexdigest()==SHA
with zipfile.ZipFile(io.BytesIO(raw)) as z:
    with zipfile.ZipFile(io.BytesIO(z.read("05_SPG5_PK1_10_WHOLE_STARS.zip"))) as zz:
        rep=zz.read("FRESH_5x2_WHOLE_STARS/SPG_M3/css/REPRESENTATION.json")
nc=MODELS["M3"]["nc"]*.9
rows=[]
for name,backend,rtol,atol,samples,geom in (
    ("historical_controls_native","fortran_state",1e-9,1e-12,2049,4097),
    ("explicit_reference_EOS","python_reference",1e-9,1e-12,2049,4097),
    ("refined_mode_tolerance","fortran_state",2.5e-10,2.5e-13,2049,4097)):
    e=SharpContractEnthalpyEOS(WholeCrustBarotrope.from_contract(json.loads(rep)))
    b=solve_sharp_background_native(e,nc,surface_h=3e-8,rtol=3e-10,atol=3e-11,max_step_h=.004,native_samples=samples,source_backend=backend)
    s=NativeSharpCowlingDVODE(b,CowlingSettings(surface_h=3e-8,rtol=rtol,atol=atol,max_step_h=.002,root_xtol_hz=1e-5),samples=geom,coefficient_backend="native_source_cs2",source_restart_relative_jump=.01)
    q=assess_candidate(s,(3150.,3200.),"slow",(500.,6000.))
    row=dict(control=name,backend=backend,mode_rtol=rtol,mode_atol=atol,diagnostic=q,mass=b.mass_msun,R=b.radius_km)
    if q["status"]=="LOCAL_ROOT_DIAGNOSTIC_ADMITTED":
        m=s.solve_mode((3150.,3200.),conversion="slow",profile_points=360,root_backend="fortran_source_exact")
        row["profile_trial"]=dict(frequency=m["frequency_hz"],nodes=[m["W_nodes_per_phase"],m["V_nodes_per_phase"]],join=m["relative_join_mismatch"],profile=m["profile"])
    rows.append(row)
    print(name,q["status"],q.get("reason"),q.get("compatibility_polish"),flush=True)
write_json(ROOT/"artifacts/production/N13/m3_09_diagnostic.json",dict(n_c_fm3=nc,source_sha256=hashlib.sha256(rep).hexdigest(),rows=rows,scope="three bounded local trials; no replacement historical replay or branch reclassification"))
