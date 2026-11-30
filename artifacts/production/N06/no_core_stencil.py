"""N06 narrower frequency stencil on two below-transition stars."""
import json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"python_frontend/tests/production"))
from test_native_source_state import load
from compose_eos.stellar_cowling_tov_native import solve_tov_contract
from compose_eos.stellar_cowling import CowlingSettings
from compose_eos.stellar_cowling_native import NativeCowlingDVODE
from compose_eos.root_conditioning import derivative_diagnostics
A=Path(sys.argv[1]);c=json.loads((A/"root_coverage.json").read_text())
out={}
for id,m in [("B07","M2"),("B08","M3")]:
    e,d=load(m);bg=solve_tov_contract(e,.9*e.transitions[0]["n_low"],surface_h=3e-8,native_samples=2049)
    s=NativeCowlingDVODE(bg,CowlingSettings(surface_h=3e-8,rtol=1e-9,atol=1e-12,max_step_h=.002),samples=4097)
    q=c["cases"][id]["candidates"][0];f=q["trial_frequency_hz"]
    ds=derivative_diagnostics(s.root_sample_diagnostics,f,c["cases"][id]["window_hz"],steps=(.002,.01,.05))
    out[id]={"trial_frequency_hz":f,"original_status":q["status"],"original_slopes":q["derivative"]["slopes_per_hz"],
        "original_join":q["independent"],"refined_derivative":ds,"source_sha256":d,
        "scope":"additional local stencil; original coverage record retained, not global mode identity"}
    print(id,out[id]["original_slopes"],ds["slopes_per_hz"],ds["valid"])
(A/"no_core_stencil_diagnostic.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
