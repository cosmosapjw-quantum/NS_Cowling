"""Merge immutable G19 dispositions with attributed finite, installed evidence."""
import sys
from dataclasses import asdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "scripts/full_gr"))
from release_claims import AXES, ReleaseClaim, check_sources, decide, read, sha, write

FOLLOW = "artifacts/full_gr/followup_20261202/"
HISTORY = "artifacts/full_gr/G19/release_manifest.json"
REPLAY = FOLLOW + "g19_admission/prior_installed.json"
MATRIX = "specs/full_gr/spherical_release_matrix.json"
fixed = {c["id"]:c for c in read(ROOT / MATRIX)["claims"]}
history = read(ROOT / HISTORY)
prior = read(ROOT / REPLAY)
rows = {r["case_id"]:r for r in prior["results"]}
runtime, = {r["source_sha256"] for r in rows.values()}
native, = {r["kernel_sha256"] for r in rows.values()}

def ev(path, locator):
    return dict(path=path, sha256=sha(ROOT / path), locator=locator)

def axis(ok, reason, *evidence):
    return dict(status="VERIFIED" if ok else "FAILED", reason=reason, evidence=list(evidence))

def put(key, axes, envelope, scope=None):
    if envelope["kind"]=="frequency":
        envelope.update(integrated_bound=False, unknown_required=axes["accuracy"]["status"]!="VERIFIED")
    accepted = all(v["status"] in ("VERIFIED","NOT_APPLICABLE") for v in axes.values())
    spec = dict(fixed[key])
    if scope:
        spec["scope"] = scope
    claims[key] = asdict(ReleaseClaim(**spec, mandatory_evidence=axes, accuracy_envelope=envelope,
                                      status="ADMITTED_SCOPED" if accepted else "WITHHELD"))

claims = {}
for claim in history["claims"]:
    cid = claim["id"]
    axes = {k:dict(v, evidence=[ev(HISTORY,"claims/"+cid+"/mandatory_evidence/"+k)],
                   reason="Historical G19 assessment: "+v["reason"]) for k,v in claim["mandatory_evidence"].items()}
    put(cid, axes, dict(claim["accuracy_envelope"]))

hist_data = read(ROOT / "artifacts/full_gr/G19/finite_audit.json")
old = {r["case_id"]:r["result"] for r in hist_data["public"]["results"]}
old["zero"] = hist_data["restart"]["initial"]["results"][0]["result"]
case_ids = dict(radial_F="radial_stable", radial_growth="radial_unstable", radial_neutral="radial_neutral",
                polar_local="polar_pole", axial_local="axial_pole", finite_incomplete="axial_incomplete",
                zero_constraint="zero")
for cid, key in case_ids.items():
    v, h = rows[key], old[key]
    same_bg = all(v["background"][k]==h["provenance"]["background"][k]
                  for k in ("central_h", "surface_h", "radius_km", "mass_geom_km", "surface"))
    # Code-derived model identities can change; fixed requests and physical axes must match.
    historical_config = read(ROOT/MATRIX)
    old_case = (historical_config["restart"]["initial"] if key=="zero" else
                next(c for c in historical_config["public"]["cases"] if c["case_id"]==key))
    new_case = next(c for c in prior["config"]["cases"] if c["case_id"]==key)
    ok = same_bg and old_case == new_case and v["execution"]["status"]=="COMPLETED"
    ok &= len(v["modes"]) == len(h["modes"])
    for mode, orig in zip(v["modes"], h["modes"]):
        ok &= all(mode[k]==orig[k] for k in ("sector","ell","m","omega","signed_omega2","root_status","identity_status",
                                            "family","overtone","multiplicity","rate_status","observables"))
        if key.startswith("radial"):
            ok &= all(mode["evidence"][k]==orig["evidence"][k] for k in ("node_count","stability","omega2_uncertainty"))
        else:
            val = mode["evidence"]["validation"]
            ok &= max(val[k]["outgoing_mismatch"] for k in ("primary","alternate"))<2e-6
            ok &= max(val[k]["svd_relative"] for k in ("primary","alternate"))<1e-7
    ok &= v["regions"] == [{k:x for k,x in reg.items() if k!="evidence"} for reg in h["regions"]]
    if key=="zero":
        zz, zo = v["zero_subspaces"][0], h["zero_subspaces"][0]
        ok &= zz["constraints"]["sampled_rank"] == zo["constraints"]["sampled_rank"] == 0
        ok &= zz["constraints"]["sampled_discriminant"] == zo["constraints"]["sampled_discriminant"]
        ok &= zz["physical_degeneracy"]==zo["physical_degeneracy"]=="UNRESOLVED_NULLSPACE" and not zz["finite_frequency_root"]
    axes = claims[cid]["mandatory_evidence"]
    axes["installed"] = axis(ok, "Fresh installed replay of frozen request and physical dispositions", ev(REPLAY,key))
    put(cid, axes, claims[cid]["accuracy_envelope"])

p = FOLLOW+"g19_radial/"
rw = read(ROOT/(p+"installed.json"))["result"]
u = read(ROOT/(p+"controls.json")); m = rw["modes"][-1]; n = m["evidence"]["residuals"]
proof = ev(p+"installed.json","H8 mode and all F through H8")
ctrl = ev(p+"controls.json","variations and frequency envelope")
put("radial_high", dict(
    operator=axis([x["overtone"] for x in rw["modes"]]==list(range(9)) and n["matrix_basis"]=="P2" and n["matrix_nodes"]==8,
                  "Signed phase branch and conforming P2 node count", proof),
    boundary=axis(rw["provenance"]["background"]["surface"]["vacuum_matched"] and m["rate_status"]=="ABSENT_BY_MODEL",
                  "Regular center, free natural surface on smooth KR3", proof, ev(p+"README.md","boundary")),
    independent_reference=axis(abs(u["reference_hz"]-u["public_hz"])<u["target_hz"] and u["p2"]["fine_nodes"]==list(range(9)),
                               "G12 phase/direct node check and independent P2 discretization", ctrl, ev("artifacts/full_gr/G16/finite_audit.json","radial/high_n")),
    accuracy=axis(u["target_met"] and u["halfwidth_hz"]<=u["target_hz"] and abs(m["observables"]["frequency_hz"]-u["public_hz"])<1e-7,
                  "Five times measured finite-control sum within locked target", ctrl, proof),
    installed=axis(rw["execution"]["status"]=="COMPLETED" and rw["provenance"]["source"]["code_sha256"]==runtime and
                   rw["provenance"]["build"]["sha256"]==native, "Final installed build native H8 call",proof)),
    dict(kind="frequency", halfwidth_hz=u["halfwidth_hz"], target_hz=u["target_hz"], reference_hz=u["reference_hz"]))

p = FOLLOW+"g19_dipole/"
di = read(ROOT/(p+"results.json")); dm = rows["g19_com"]["modes"][0]; freq = dm["omega"]["real"]
de = dm["evidence"]; dr = di["reference"]; bounds = di["five_indicator_interval_rad_s"]
dp = ev(REPLAY, "g19_com"); dc = ev(p+"results.json","GL6 comparison, term sweep, five-indicator interval")
put("dipole_COM",dict(
    operator=axis(dm["root_status"]=="LOCAL_ROOT_VALIDATED" and de["match_residual"]<1e-7, "Public local real dipole solve",dp),
    boundary=axis(de["gauge_rank"]==1 and de["news_flux"]==0 and dm["rate_status"]=="ABSENT_BY_MODEL","COM gauge quotient and zero news",dp),
    independent_reference=axis(abs(freq-dr["real"])+dr["real_ref_error"]<dr["real_target"],"Fixed-model GL6 reference comparison",
                               dc,ev("artifacts/full_gr/G14/finite_audit.json","dipole/reference_f_khz")),
    accuracy=axis(di["real_decision"]=="RESOLVED_EMPIRICALLY" and bounds[0]<=freq<=bounds[1] and
                  max(abs(freq-b) for b in bounds)<dr["real_target"],"Source-matched empirical interval transfers to same final installed result",dc,dp),
    installed=axis(rows["g19_com"]["execution"]["status"]=="COMPLETED" and dm["omega"]==di["public_mode"]["omega"],
                   "Final installed worker and independent installation agree",dp,ev(p+"wheel_receipt.json","separate dipole installation"))),
    dict(kind="frequency", interval_rad_s=bounds, target_rad_s=dr["real_target"], scope="real local COM pole on the declared analytic star"))

p = FOLLOW+"g19_axial/"
ax = read(ROOT/(p+"installed.json")); ar = {x["id"]:x for x in ax["cases"]}
fresh = ev(p+"installed.json","axial_empty and axial_empty_refined")
pair = [ar[k] for k in ("axial_empty","axial_empty_refined")]
installed = all(r["source_sha256"]==runtime and r["binary_sha256"]==native and r["execution"]["status"]=="COMPLETED" for r in ar.values())
zeros = all(r["passed"] and r["count"]==r["recovered"]==0 and len(r["paths"])==2 and
            all(path["zeros"]==0 and path["status"]=="COUNT_STABLE_NUMERICALLY" for path in r["paths"]) for r in pair)
put("finite_empty",dict(operator=axis(zeros,"Two finite refinements of stable winding",fresh),
    boundary=axis(zeros,"Two retarded exterior paths for each off-cut disk count",fresh),
    independent_reference=axis(zeros and all(ar[k]["passed"] and ar[k]["count"]==1 for k in ("axial_pole","axial_pole_refined")),
                               "Historic zero-count and paired positive controls",fresh,ev("artifacts/full_gr/G17/campaign_result.json","axial_empty")),
    accuracy=dict(status="NOT_APPLICABLE",reason="Finite count disposition",evidence=[fresh]),
    installed=axis(installed,"Final installed native public run",fresh)), dict(kind="disposition_only",count=0))

comp = [c for k in ("axial_response","axial_response_refined") for c in ar[k]["comparisons"]]
maxerr = max(c["abs_error"] for c in comp); shift = max(c["fine_ref_shift"] for c in comp)
resp = ev(p+"installed.json","axial_response and axial_response_refined")
put("forced_response",dict(operator=axis(len(comp)==4,"Two specified points and two finite solver configurations",resp),
    boundary=axis(max(c["jump_defect"] for c in comp)<1e-7,"Derivative-jump and surface continuity",resp),
    independent_reference=axis(maxerr<1e-7,"Independent TOV plus interior/exterior impedance",resp,ev(p+"impedance.py","independent Riccati system"),ev(p+"reference.json","admittance refinements")),
    accuracy=axis(max(maxerr,shift)<1e-7,"Empirical maximum across exactly two points, two controls",resp,ev(p+"replay.py","local diagnostic tolerance")),
    installed=axis(installed,"Final installed native public run",resp)),
    dict(kind="response",max_absolute_error=maxerr,max_reference_refinement=shift,scope="fixed two points only"))

p = FOLLOW+"g19_polar_w/"
runs=[read(ROOT/(p+c+".json")) for c in ("baseline","alternate","cutoffs")]
pe=read(ROOT/(p+"local_envelope.json"))["decision"]
refs=[ev(p+c+".json","public result, finite disk") for c in ("baseline","alternate","cutoffs")]
budget=ev(p+"local_envelope.json","variants, G16 decision and targets")
allcount=all(r["result"]["regions"][0]["count"]==r["result"]["regions"][0]["recovered"]==1 and
             r["result"]["regions"][0]["status"]=="COUNT_MATCHED_NUMERICALLY" and r["result"]["modes"][0]["family"] is None for r in runs)
put("polar_w",dict(operator=axis(allcount,"One unclassified polar pole in the G14 spacetime_polar disk",*refs),
    boundary=axis(all(r["result"]["provenance"]["background"]["surface"]["vacuum_matched"] and
                      max(r["result"]["modes"][0]["evidence"]["validation"][t]["outgoing_mismatch"] for t in ("primary","alternate"))<2e-6 for r in runs),"Vacuum and two outgoing exterior matches",*refs),
    independent_reference=axis(all(max(r["component_errors"][0]["relative_difference"])<.001 for r in runs),
                               "G14 GL6 spacetime_polar numerical anchor",refs[0],ev("artifacts/full_gr/G14/finite_audit.json","spectral/spacetime_polar")),
    accuracy=axis(pe["frequency_status"]=="RESOLVED_EMPIRICALLY" and pe["damping_status"]=="DAMPING_RESOLVED_EMPIRICAL"
                  and not pe["unknown_real"] and not pe["unknown_imag"],"Fixed-candidate empirical complex-frequency envelope",budget),
    installed=axis(all(r["result"]["provenance"]["source"]["code_sha256"]==runtime and r["result"]["execution"]["status"]=="COMPLETED" for r in runs),"Three final installed public calls; Python backend",*refs)),
    dict(kind="frequency",real_interval=pe["real_interval"],imag_interval=pe["imag_interval"],identity="AMBIGUOUS_IDENTITY",scope="G14 numerical anchor; no physical w-family classification"),
    scope="G14 prior local numerical reference, fresh candidate and integrated empirical envelope. Physical family and overtone remain unassigned.")

ordered=[claims[k] for k in fixed]
for c in ordered:
    for a in c["mandatory_evidence"].values(): check_sources(ROOT,a["evidence"])
counts=lambda mandatory: {s:sum(c["status"]==s and c["mandatory"]==mandatory for c in ordered) for s in ("ADMITTED_SCOPED","WITHHELD")}
supp=dict(schema="ns_cowling.full_gr.G19.followup_admission.v1",historical_manifest=ev(HISTORY,"historical rows and scopes"),
          historical_mandatory=history["mandatory_counts"], runtime_code_sha256=runtime,
          wheel_native_sha256=native, claims=ordered, mandatory=counts(True),optional=counts(False),
          disposition=decide(ordered),redistribution=history["redistribution"],
          polar_identity="polar_w is admitted solely for the fixed G14 numerical anchor; requiring a physical w-family identification withholds this row.",
          remaining_scope="For untouched withheld rows, axis statuses are historical; see separate follow-up research for progress.")
write(ROOT/FOLLOW/"g19_admission/supplement.json",supp)
print(supp["mandatory"],supp["optional"],supp["disposition"])
for c in ordered:
    print(c["id"],c["status"],[k for k in AXES if c["mandatory_evidence"][k]["status"]=="FAILED"])
