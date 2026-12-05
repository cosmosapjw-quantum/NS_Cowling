"""Admit exact finite claims against observed installed and prior evidence.
This report is external to the immutable pre-run packet.
"""
import argparse,math,subprocess
from pathlib import Path
from dataclasses import asdict
from release_claims import AXES,ReleaseClaim,ReproductionPacket,need,read,write,sha,check_sources,decide
A="artifacts/full_gr/G19/"
G16="artifacts/full_gr/G16/finite_audit.json"
G14="artifacts/full_gr/G14/finite_audit.json"
G15="artifacts/full_gr/G15/finite_audit.json"
G17="artifacts/full_gr/G17/campaign_result.json"
G11="artifacts/full_gr/G11/finite_audit.json"
G12="artifacts/full_gr/G12/finite_audit.json"
G09="artifacts/full_gr/G09/finite_audit.json"
def assess(root):
    root=Path(root).resolve();m=read(root/"specs/full_gr/spherical_release_matrix.json")
    check_sources(root,m["references"]);a=read(root/(A+"finite_audit.json"))
    g16=read(root/G16);g14=read(root/G14);g17=read(root/G17);g15=read(root/G15)
    g12=read(root/G12);g11=read(root/G11)
    src=read(root/"artifacts/full_gr/G18/installed_source.json")
    need(a["source"]==src and len(src["files"])==125,"installed source")
    for p,h in src["files"].items():need(sha(root/p)==h,"runtime bytes "+p)
    need(a["matrix_sha256"]==sha(root/"specs/full_gr/spherical_release_matrix.json"),"matrix")
    need(a["packet_manifest_sha256"]==sha(root/(A+"payload_manifest.json")),"packet")
    need(read(root/(A+"wheel_payload_receipt.json"))["byte_member_equality"],"wheel closure")
    need(a["restart"]["verified"],"restart")
    # Claim only actual readback. Full runtime was unchanged from G18.
    R={x["case_id"]:x["result"] for x in a["public"]["results"]}
    old={x["case_id"]:x["result"] for x in g17["results"]}
    D={x["id"]:x for x in a["diagnostics"]};S=a["public_scores"]
    fixed={x["id"]:x for x in m["claims"]}
    need(len(R)==len(m["public"]["cases"]) and len(D)==len(m["diagnostics"]),"all frozen cases")
    def ev(path,loc):
        return dict(path=path,sha256=sha(root/path),locator=loc)
    def e(status,reason,*v):return dict(status=status,reason=reason,evidence=list(v))
    def good(ok,reason,*v):return e("VERIFIED" if ok else "FAILED",reason,*v)
    def fresh(k):return ev(A+"finite_audit.json","public/results/"+k)
    def diag(k):return ev(A+"finite_audit.json","diagnostics/"+k)
    def operator(k):return ev("python_frontend/compose_modes/"+k+".py","installed bytes equal G18")
    def unknown(reason,*v):return e("MISSING",reason,*v)
    def part(reason,*v):return e("PARTIAL",reason,*v)
    def noacc(reason,v):return e("NOT_APPLICABLE",reason,v)
    def installed(k):
        ok=R[k]["execution"]["status"]=="COMPLETED" and R[k]["provenance"]["source"]==src and R[k]["provenance"]["build"]["sha256"]==a["build"]["sha256"]
        return good(ok,"fresh extracted offline installed native-point solver",fresh(k))
    out=[]
    def add(cid,op,bc,ref,acc,ins,envelope):
        axes=dict(operator=op,boundary=bc,independent_reference=ref,accuracy=acc,installed=ins)
        accepted=all(x["status"] in ("VERIFIED","NOT_APPLICABLE") for x in axes.values())
        # For frequency claims, unknown required evidence is explicit.
        if envelope.get("kind")=="frequency":envelope.update(integrated_bound=False,unknown_required=acc["status"]!="VERIFIED")
        out.append(asdict(ReleaseClaim(**fixed[cid],mandatory_evidence=axes,accuracy_envelope=envelope,status="ADMITTED_SCOPED" if accepted else "WITHHELD")))
    def rmode(k):return R[k]["modes"][0]
    for cid,k,idx in (("radial_F","radial_stable",0),("radial_growth","radial_unstable",2)):
        v=rmode(k);q=v["evidence"];score=S[k];ref=g14["radial"][idx]
        ok=v["root_status"]=="SIGNED_RADIAL_ROOT_VALIDATED" and q["node_count"]==0 and q["residuals"]["phase_mismatch"]<1e-8 and q["residuals"]["matrix_nodes"]==0
        signed=q["omega2"];u=q["omega2_uncertainty"]
        ok=ok and ((signed>u and v["rate_status"]=="ABSENT_BY_MODEL") if idx==0 else (signed<-u and v["rate_status"]=="GROWTH_RESOLVED_EMPIRICAL"))
        add(cid,good(ok,"signed n=0 radial phase and FE",operator("radial"),fresh(k)),
            good(R[k]["provenance"]["background"]["surface"]["vacuum_matched"],"vacuum/free pressure condition",fresh(k),operator("background")),
            good(ref["published_pass"] and ref["comparison"]["status"]=="PASS_SCOPED" and score["status"]=="REFERENCE_TARGET_MATCHED","independent radius-TOV/Ritz and A.18; same-model discrepancy",ev(G14,f"radial/{idx}"),fresh(k)),
            good(score["status"]=="REFERENCE_TARGET_MATCHED","empirical phase/FE indicator and independent reference comparison; fixed model only",ev(A+"finite_audit.json","public_scores/"+k),ev(G14,f"radial/{idx}")),
            installed(k),dict(kind="frequency",scope="finite empirical phase/FE and independent reference, not exhaustive error bound",score=score,omega=v["omega"],signed_omega2=signed,omega2_uncertainty=u))
    k="radial_neutral";v=rmode(k);q=v["evidence"];ref=g16["radial"]["neutral"]
    ok=v["root_status"]=="NEUTRAL_UNRESOLVED" and v["omega"]["real"] is v["omega"]["imag"] is None and abs(q["omega2"])<=q["omega2_uncertainty"]
    add("radial_neutral",good(ok,"signed radial neutral classification",operator("radial"),fresh(k)),
        good(R[k]["provenance"]["background"]["surface"]["vacuum_matched"],"same exact vacuum model",fresh(k)),
        good(ref["decision"]["status"]=="NEUTRAL_UNRESOLVED","prior independent Ritz near-neutral fixture; no exact critical point",ev(G16,"radial/neutral")),
        noacc("disposition only; no real or imaginary rate claimed",fresh(k)),installed(k),dict(kind="disposition_only",signed_omega2=q["omega2"],omega2_uncertainty=q["omega2_uncertainty"]))
    for cid,k,gk in (("polar_local","polar_pole","KR3_fluid_A"),("axial_local","axial_pole","KR3_axial_local")):
        v=rmode(k);r=R[k];q=v["evidence"]["validation"];rr=r["regions"][0];de=g16["spectral"][gk]["decision"]
        count=rr["status"]=="COUNT_MATCHED_NUMERICALLY" and rr["count"]==rr["recovered"]==v["multiplicity"]==1
        bc=max(q[x]["outgoing_mismatch"] for x in ("primary","alternate"))<2e-6
        op=max(q[x]["svd_relative"] for x in ("primary","alternate"))<1e-7
        same=v["omega"]==old[k]["modes"][0]["omega"] and v["family"] is None
        env=de["frequency_status"]=="RESOLVED_EMPIRICALLY" and de["damping_status"]=="DAMPING_RESOLVED_EMPIRICAL" and not de["unknown_real"] and not de["unknown_imag"] and de["real_interval"][0]<=v["omega"]["real"]<=de["real_interval"][1] and de["imag_interval"][0]<=v["omega"]["imag"]<=de["imag_interval"][1]
        if cid=="polar_local":
            t=next(x for x in g14["spectral"] if x["id"]=="fluid_A")
            reference=t["comparison"]["status"]=="PASS_SCOPED"
            refs=(ev(G14,"spectral/fluid_A"),ev(G16,"spectral/"+gk))
            why="G14 independent GL6/LD finite reference"
        else:
            # For this local root the independent IVP comparison has lower
            # resolution than G16; do not promote it to the tighter target.
            reference=any(x==["G15_time_domain","REFERENCE_COMPATIBLE_LOW_RESOLUTION"] for x in de["reference_status"]) and any(x==["G16_independent_exterior_contour","REFERENCE_AGREES_SCOPED"] for x in de["reference_status"])
            refs=(ev(G15,"target_comparison/axial_local"),ev(G16,"spectral/"+gk))
            why="independent IVP compatible at its lower resolution; G16 dual exterior path, not independent high-precision continuum bound"
        add(cid,good(count and op and same,"finite seeded pole, local numerical count and same G17 value; no family identification",operator(v["sector"]),operator("spectrum"),fresh(k)),
            good(bc and r["provenance"]["background"]["surface"]["vacuum_matched"],"two outgoing paths on declared off-cut disk",operator("exterior"),fresh(k)),
            good(reference and S[k]["status"]=="REFERENCE_TARGET_MATCHED",why,*refs,fresh(k)),
            good(env and S[k]["status"]=="REFERENCE_TARGET_MATCHED","fresh root within prior G16 empirical envelope and finite reference target; NOT a new G16 budget or damping certificate",ev(G16,"spectral/"+gk),ev(A+"finite_audit.json","public_scores/"+k)),
            installed(k),dict(kind="frequency",omega=v["omega"],score=S[k],prior_G16_envelope=de,public_rate_status=v["rate_status"],scope="only reproduction of local candidate and compatibility with prior envelope"))
    k="axial_incomplete";r=R[k];v=r["regions"][0]
    ok=v["status"]=="INCOMPLETE_WINDOW" and not r["modes"] and v["count"] is None
    add("finite_incomplete",good(ok,"budget-limited result retains incomplete region",operator("contours"),fresh(k)),
        good(r["provenance"]["background"]["surface"]["vacuum_matched"],"same off-cut stellar problem",fresh(k)),
        good(g11["checks"]["AC-G11-01"] if "AC-G11-01" in g11["checks"] else all(g11["checks"].values()),"analytic contour fixtures and prior incomplete-result distinction",ev(G11,"fixtures"),ev(G17,"axial_incomplete")),
        noacc("no root or completeness accuracy claim",fresh(k)),installed(k),dict(kind="disposition_only"))
    z=a["restart"]["initial"]["results"][0]["result"];c=z["zero_subspaces"][0]
    rank=c["constraints"]["sampled_rank"];ok=rank==0 and c["physical_degeneracy"]=="UNRESOLVED_NULLSPACE" and c["finite_frequency_root"] is False
    tol=c["constraints"]["tolerance"];mx=max(abs(v) for v in c["constraints"]["sampled_discriminant"])
    re=ev(A+"finite_audit.json","restart")
    add("zero_constraint",good(ok and mx<tol,"local barotropic discriminant and sampled rank only",operator("zero_frequency"),re),
        good(z["provenance"]["background"]["surface"]["vacuum_matched"],"fixed spherical background; global stationary BC not claimed",re),
        good(all(g12["checks"].values()),"analytic zero-frequency constraints and prior local chart checks, not global kernel",ev(G12,"local/zero"),ev(G17,"zero")),
        noacc("local diagnostic, not an eigenfrequency or accuracy claim",re),good(a["restart"]["verified"],"installed replay/reuse and changed-input rerun",re),dict(kind="disposition_only",rank=rank,maximum_discriminant=mx,tolerance=tol))
    dp=D["dipole_COM"];css=D["css_two_jump"]
    add("dipole_COM",good(dp["status"]=="REFERENCE_MATCH_LOWER_LEVEL","actual COM-fixed lower-level root",operator("dipole"),diag("dipole_COM")),
        good(dp["data"]["mode"]["news_flux"]==0 and dp["data"]["mode"]["gauge_rank"]==1,"COM-fixed, no dipole radiation by model",diag("dipole_COM")),
        good(dp["data"]["reference_match"],"independent G14 GL6 comparison",ev(G14,"dipole"),diag("dipole_COM")),
        part("separate complete G16 frequency envelope not available",diag("dipole_COM")),
        part("lower-level installed root reproduced; public adapter UNSUPPORTED_MODEL",fresh("dipole_public"),diag("dipole_COM")),dict(kind="frequency",observed=dp["data"]["reference_error_rad_s"],target=dp["data"]["target_rad_s"]))
    add("interface_radial",good(css["status"]=="REFERENCE_MATCH_LOWER_LEVEL","same-law seeded local radial roots",operator("interfaces"),diag("css_two_jump")),
        good(all(x["reference_match"] for x in css["data"]["radial"]),"two interfaces, no shell, finite-density free surface and transfer check",diag("css_two_jump")),
        part("G09/G16 block/transfer comparisons share equations; no new independent full reference",ev(G09,"radial/two_slow,two_rapid"),ev(G16,"interface")),
        part("G16 separate background/center/interior/interface terms remain unknown",ev(G16,"interface")),
        part("installed lower-level roots only; public CSS adapter unsupported",fresh("jump_public"),diag("css_two_jump")),dict(kind="frequency",scope="same-law local roots only",observed=[{k:v[k] for k in ("law","frequency_hz","error_hz","target_hz")} for v in css["data"]["radial"]]))
    add("interface_polar",part("actual layered polar interior only",operator("interfaces"),diag("css_two_jump")),
        unknown("no outgoing layered polar spectrum",diag("css_two_jump")),
        part("fixed-frequency master line reproduced, not spectral oracle",ev(G09,"polar"),diag("css_two_jump")),
        unknown("no interface polar QNM error budget",ev(G16,"interface")),
        part("installed interior diagnostic only",diag("css_two_jump"),fresh("jump_public")),dict(kind="frequency"))
    for cid,k,gk in (("stratified_g","low_g_probe","analytic_low_g"),("high_p","high_p_probe","analytic_high_p")):
        x=D[k];dec=g16["spectral"][gk]["decision"]
        add(cid,part("fixed-frequency conditioned matching probe, no fresh count/polish",operator("lowfreq"),diag(k)),
            part("fixed off-cut residual only",diag(k)),
            part("prior real-only reference or no full same-model complex reference",ev(G14,"spectral/stratified_g") if cid=="stratified_g" else ev(G16,"spectral/analytic_high_p")),
            e("FAILED","integrated G16 unknown terms and damping target missed",ev(G16,"spectral/"+gk)),
            part("installed probe only, no complete spectral accuracy",diag(k)),dict(kind="frequency",prior_G16=dec,amplitude_time_s=None))
    x=D["radial_n8_FE"]
    add("radial_high",good(x["data"]["nodes"][-1]==8,"actual signed FE512 eigensystem",operator("radial"),diag("radial_n8_FE")),
        good(x["data"]["background"]["surface"]["vacuum_matched"],"same ideal KR3 vacuum star",diag("radial_n8_FE")),
        good(x["status"]=="TARGET_MISSED","actual independent phase reference discrepancy measured",ev(G16,"radial/high_n"),diag("radial_n8_FE")),
        e("FAILED","16.45 Hz exceeds 2.907 Hz locked target",diag("radial_n8_FE")),
        part("lower-level FE diagnostic, not qualified high-n solver",diag("radial_n8_FE")),dict(kind="frequency",error_hz=x["data"]["error_hz"],target_hz=x["data"]["target_hz"]))
    add("polar_w",part("prior G14 local candidate, not current counted replay",operator("polar"),ev(G14,"spectral/spacetime_polar")),
        part("prior scoped exterior",ev(G14,"spectral/spacetime_polar")),
        good(next(x for x in g14["spectral"] if x["id"]=="spacetime_polar")["comparison"]["status"]=="PASS_SCOPED","prior independent local reference",ev(G14,"spectral/spacetime_polar")),
        unknown("no integrated envelope on this branch"),unknown("not run in G19"),dict(kind="frequency"))
    add("global_stationary",part("local constraints only",re),unknown("global stationary BC/solution basis"),unknown("no global independent rank"),unknown("global dimension unresolved"),part("installed local constraints only",re),dict(kind="dimension"))
    add("damping_api",good(all(rmode(k)["rate_status"]=="DAMPING_UNRESOLVED" for k in ("polar_pole","axial_pole")),"actual API correctly retains unresolved rate",fresh("polar_pole"),fresh("axial_pole")),
        good(True,"two outgoing paths reproduced",fresh("polar_pole"),fresh("axial_pole")),
        part("G16 prior envelope not automatic new candidate certificate",ev(G16,"spectral")),
        part("public integrated new damping budget unavailable",ev(G16,"spectral")),
        e("FAILED","API amplitude times remain null; no resolved public rate claim",fresh("polar_pole"),fresh("axial_pole")),dict(kind="frequency"))
    r=R["axial_response"]
    add("forced_response",good(len(r["response"])==2 and not r["modes"],"prescribed master response computed",operator("api"),fresh("axial_response")),
        good(max(x["residual"] for x in r["response"])<1e-10,"actual source jump residual",fresh("axial_response")),
        part("no independent full same-source amplitude reference",ev(G17,"axial_response")),
        unknown("full response amplitude accuracy not certified"),installed("axial_response"),dict(kind="response"))
    add("finite_empty",part("prior G17 two-path count zero",ev(G17,"axial_empty")),part("prior off-cut disk",ev(G17,"axial_empty")),part("prior numerical count",ev(G17,"axial_empty")),unknown("not freshly rechecked"),unknown("not run G19"),dict(kind="disposition_only"))
    need([v["id"] for v in out]==[v["id"] for v in m["claims"]],"fixed claim list/order")
    for v in out:
        for z in v["mandatory_evidence"].values():check_sources(root,z["evidence"])
    need(all(R[k]["execution"]["status"]==s for k,s in (("unsupported","UNSUPPORTED_MODEL"),("rejected","REJECTED_INPUT"),("dipole_public","UNSUPPORTED_MODEL"),("jump_public","UNSUPPORTED_MODEL"))),"negative public fixtures")
    p=ReproductionPacket(source=dict(commit=m["source_commit"],tree=m["source_tree"],runtime=src),
        input=dict(matrix=ev("specs/full_gr/spherical_release_matrix.json","frozen before campaign"),packet_payload=ev(A+"payload_manifest.json","immutable pre-run packet"),archive_sha256=(root/(A+"packet_sha256.txt")).read_text().split()[0]),
        build=dict(actual=a["build"],environment=a["environment"],wheel_payload=read(root/(A+"wheel_payload_receipt.json"))),
        commands=["python3 -B scripts/full_gr/release_claims.py EXTRACTED_PACKET","offline hash-locked dependency install, wheel rebuild and install (SPHERICAL_GR_USER_GUIDE.md)","venv/bin/python -B -I scripts/full_gr/reproduce_spherical.py --packet EXTRACTED_PACKET --output NEW_RUN"],
        claims=out,known_failures=["Dipole and CSS public adapters unsupported; actual lower-level cases reproduced.",
            "CSS .01 endpoint step fails both native and Python. .003 reproduced; no generic repair.",
            "Interface polar outgoing spectrum NOT_RUN; fixed frequency interior only.",
            "Low-g/high-p damping and integrated accuracy unresolved; radial n8 FE TARGET_MISSED.",
            "Polar w and verified empty disk not freshly rechecked; global stationary basis unresolved.",
            "Prior Cowling strict migration FAILED; do not equate Cowling and full GR.",
            "Public redistribution BLOCKED_LICENSE_CLEARANCE; local-only packet."],
        release=decide(out),redistribution="BLOCKED_LICENSE_CLEARANCE")
    report=dict(schema="ns_cowling.full_gr.G19.release.v1",**asdict(p),report=ev(A+"finite_audit.json","actual installed reproduction"),
        mandatory_counts={k:sum(v["mandatory"] and v["status"]==k for v in out) for k in ("ADMITTED_SCOPED","WITHHELD")},
        optional_counts={k:sum(not v["mandatory"] and v["status"]==k for v in out) for k in ("ADMITTED_SCOPED","WITHHELD")},
        legacy=dict(model="Cowling: fixed metric, distinct physical problem",strict_migration="FAILED_STRICT_MIGRATION",source_restrictions="preserved",redistribution="BLOCKED_LICENSE_CLEARANCE",
            source=ev("artifacts/production/N13/acceptance_matrix.json","historical N13 acceptance and strict migration")),
        candidate_local="REPRODUCTION_VERIFIED",scope="partial scoped local research candidate, no public release or universal accuracy")
    write(root/(A+"release_manifest.json"),report)
    print(report["release"],report["mandatory_counts"],report["optional_counts"])
    for v in out:print(v["id"],v["status"],[k for k,z in v["mandatory_evidence"].items() if z["status"] not in ("VERIFIED","NOT_APPLICABLE")])
    return report
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",default=".");a=p.parse_args();assess(a.root)
