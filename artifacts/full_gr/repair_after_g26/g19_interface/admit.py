"""Evaluate only the two CSS rows, preserving the immutable G19 manifest."""
import json, math, sys
from dataclasses import asdict
from pathlib import Path

D=Path(__file__).resolve().parent
R=D.parents[3]
sys.path.insert(0,str(R/"scripts/full_gr"))
from release_claims import ReleaseClaim, check_sources, sha

def get(p):
    return json.loads(p.read_text())

def axis(ok,reason,*items):
    return dict(status="VERIFIED" if ok else "FAILED",reason=reason,
                evidence=[dict(path=str(p.relative_to(R)),sha256=sha(p),locator=loc) for p,loc in items])

rows=get(D/"installed.json")["cases"]
final=D/sys.argv[1] if len(sys.argv)>1 else D/"installed.json"
last=get(final)["cases"]
controls=get(D/"controls.json")
claims=[]
for kind in ("radial","polar"):
    studies=[controls[kind+"_"+law] for law in ("slow","rapid")]
    group=[r for r in last if r["kind"]==kind]
    first=[r for r in rows if r["kind"]==kind]
    good=len(group)==4 and all(r["result"]["execution"]["status"]=="COMPLETED" and len(r["result"]["modes"])==1 for r in group)
    good &= all(a["request"]==b["request"] and a["result"]["modes"]==b["result"]["modes"] for a,b in zip(group,first))
    installed=axis(good,"Installed public solve_spectrum, both laws and two controls",(final,kind+" cases"))
    cc=(D/"controls.json",kind+"_slow and "+kind+"_rapid")
    modes=[r["result"]["modes"][0] for r in group]
    if kind=="radial":
        controls_ok=all(c["accepted"] and c["halfwidth_hz"]<c["target_hz"] for c in studies)
        ref=all(abs(c["ritz"][-1]["frequencies_Hz"][0]-c["public_hz"])<c["target_hz"] and c["ritz_profile_relative_change"]<.001 for c in studies)
        operator=all(m["root_status"]=="SIGNED_RADIAL_ROOT_VALIDATED" and m["signed_omega2"]["real"]>0 for m in modes)
        boundary=all(m["evidence"]["transfer_residual"]<1e-5 and max(j["moving_pressure_relative"] for j in m["evidence"]["interfaces"])<1e-8 for m in modes)
        scope="Two G19 stable signed radial brackets, both transitions slow or both rapid, fixed CSS star."
    else:
        controls_ok=all(c["decision"]["damping_status"]=="DAMPING_RESOLVED_EMPIRICAL" and c["decision"]["frequency_status"]=="RESOLVED_EMPIRICALLY" for c in studies)
        ref=all(c["interface_profile_overlap"]>.99999 and max(x["diagnostics"]["outgoing_line"] for x in c["independent"])<1e-9 for c in studies)
        operator=all(r["result"]["regions"][0]["status"]=="COUNT_MATCHED_NUMERICALLY" and r["result"]["regions"][0]["count"]==1 for r in group)
        boundary=all(m["evidence"]["validation"]["interface_surface_residual"]<1e-8 and m["evidence"]["validation"]["alternate_outgoing"]<2e-6 for m in modes)
        scope="Counted quadrupolar poles in the two fixed radius-0.001 disks near 2 kHz, both transitions slow or both rapid. Family unassigned."
    axes=dict(installed=installed,operator=axis(operator,"Public solutions with scoped signed or counted root disposition",(final,kind)),
              boundary=axis(boundary,"Measured ideal interface and free-surface or outgoing conditions",(final,kind)),
              independent_reference=axis(ref,"Separate discretization and physical profile comparisons",cc),
              accuracy=axis(controls_ok,"Fixed-domain empirical controls, thresholds and refinement errors",cc))
    ok=all(v["status"]=="VERIFIED" for v in axes.values())
    claim=ReleaseClaim("interface_"+kind,"two-jump "+kind+" modes",True,scope,axes,
          dict(kind="frequency",integrated_bound=False,unknown_required=not controls_ok,details=str(cc[0].relative_to(R))),
          "ADMITTED_SCOPED" if ok else "WITHHELD")
    for v in axes.values():check_sources(R,v["evidence"])
    claims.append(asdict(claim))
(D/"claim_rows.json").write_text(json.dumps(claims,indent=2)+"\n")
print([(c["id"],c["status"]) for c in claims])
