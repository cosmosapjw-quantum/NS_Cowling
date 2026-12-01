"""Read-only repair of G18's scoring-field error. Never rerun a solver.
Original report, launcher receipts, timings and failed-analysis records
remain immutable; only the corrected analysis report is new.
"""
import argparse,copy,hashlib,importlib.util,json,math,statistics,time
from pathlib import Path
from compose_modes.campaign import validate_matrix,equivalent,summarize
from compose_modes.run import inspect_run
from compose_modes.provenance import runtime_identity
from compose_cowling._run_io import digest,digest_obj,read_json,write_json

sp=importlib.util.spec_from_file_location("g18_runner",Path(__file__).with_name("run_campaign.py"))
runner=importlib.util.module_from_spec(sp);sp.loader.exec_module(runner)
def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def reconcile(matrix,root,original,out,sha):
    t0=time.monotonic()
    need(digest(matrix)==sha,"matrix hash")
    m=validate_matrix(read_json(matrix));r=read_json(original);src=runtime_identity()
    need(r["provenance"]["matrix_sha256"]==sha and r["provenance"]["source"]==src,"installed bytes and cohort")
    root=Path(root).resolve();need(read_json(root/"report.json")==r,"raw report identity")
    lookup={c["id"]:c for c in m["cases"]};rows=copy.deepcopy(r["science"]["rows"]);repaired=[]
    replay_by_group={}
    for x in rows:
        start=time.monotonic()
        c=lookup[x["case_id"]];p=root/x["id"]
        need(read_json(p/"case.json")==c and read_json(p/"attempt_receipt.json")==x,"immutable job receipt mismatch")
        j=read_json(p/"job_result.json")
        need(j["case_sha256"]==digest_obj(c) and j["source_sha256"]==src["code_sha256"],"job identity")
        if x.get("reason")!="'vacuum_matched'":continue
        need(c["route"]=="public" and x["disposition"]=="WORKER_FAILED" and "reference_score" in x["trace"],"unexpected repair scope")
        # Actual G17 result verified by its own immutable commit readback.
        a=inspect_run(p/"run");need(a["counts"]["executed"]==1 and a["counts"]["reused"]==0,"not actual fresh solve")
        z=a["results"][0];initial=z["result"];need(initial["execution"]["status"]=="COMPLETED","raw solver did not complete")
        attempt=p/"run"/z["attempt"];proc=read_json(attempt/"process.json")
        need(proc["exit_code"]==0 and not proc["timed_out"],"actual worker failure")
        need(initial["provenance"]["request_sha256"]==digest_obj(c["request"]) and initial["provenance"]["source"]==src,"public result identity")
        need(initial["provenance"]["build"]["sha256"]==x["build_sha256"],"build mismatch")
        status,score=runner.classify_public(c,initial)
        count=initial["execution"]["evaluations"];need(type(count) is int and count<=c["reserved"],"actual counter")
        x.update(disposition=status,evaluation_count=count,score=score,result=initial,
                 subattempts=[dict(action="fresh",attempt=z["attempt"],counts=a["counts"],result=initial)],
                 analysis_repair=dict(original_disposition="WORKER_FAILED",actual_failure_kind="ANALYSIS_FIELD_PATH",
                     original_reason=x["reason"],original_job_sha256=digest(p/"job_result.json"),
                     original_receipt_sha256=digest(p/"attempt_receipt.json"),
                     verified_commit_sha256=digest(attempt/"commit.json"),replayed_solver=False))
        x.pop("reason",None);x.pop("trace",None)
        spent=time.monotonic()-start;x["analysis_repair"]["verification_seconds"]=spent
        group=x["id"].split("-",1)[0];replay_by_group[group]=replay_by_group.get(group,0.)+spent
        repaired.append(x["id"])
        print("RECONCILED",x["id"],status,count,score["errors"] if score else None,flush=True)
    need(len(repaired)==9,"unexpected repair population")
    summary=summarize(rows)
    # G18's two counters include the conservative full reservation for
    # failures whose exact work is unknown. Account the reported positive
    # overshoot rather than pretend the per-case cap was exact.
    extra=sum(max(0,x.get("reported_lower_bound",0)-x["reserved"]) for x in rows if x["evaluation_count"] is None)
    summary["reported_failed_counter_overshoot"]=extra
    summary["charged_with_reported_overshoot"]=summary["charged_upper_evaluations"]+extra
    need(summary["charged_with_reported_overshoot"]<=m["caps"]["evaluations"],"campaign cap")
    by={x["id"]:x for x in rows};eq=[]
    for name in ("radial_F","axial_local"):
        a=by["serial0-"+name]
        for sch in ("parallel0","parallel1","serial1"):
            b=by[sch+"-"+name]
            q=equivalent(runner.projection(a,lookup[name]),runner.projection(b,lookup[name]))
            eq.append(dict(case=name,anchor=a["id"],other=b["id"],**q))
    sched=r["cost"]["schedules"]
    for g in sched:
        g["postprocess_repair_seconds"]=replay_by_group.get(g["id"],0.)
        g["accounted_wall_seconds"]=g["wall_seconds"]+g["postprocess_repair_seconds"]
    st=[g["wall_seconds"] for g in sched if g["id"].startswith("serial")]
    pt=[g["wall_seconds"] for g in sched if g["id"].startswith("parallel")]
    st2=[g["accounted_wall_seconds"] for g in sched if g["id"].startswith("serial")]
    pt2=[g["accounted_wall_seconds"] for g in sched if g["id"].startswith("parallel")]
    accepted=all(x["disposition"]=="REFERENCE_TARGET_MATCHED" for x in rows if x["case_id"] in ("radial_F","axial_local")) and all(x["equal"] for x in eq)
    times=dict(serial_s=st,parallel_s=pt,serial_median_s=statistics.median(st),parallel_median_s=statistics.median(pt),
        raw_wall_ratio=statistics.median(st)/statistics.median(pt),
        paired_ratios=[a/b for a,b in zip(st,pt)],serial_reconciled_s=st2,parallel_reconciled_s=pt2,
        accounted_wall_ratio=statistics.median(st2)/statistics.median(pt2) if accepted else None,
        all_workload_target_matched=accepted,observed_speedup=None,
        scope="raw measured workload and separately timed validation repair; not an end-to-end speedup from a clean scorer run; empirical reference comparison, not full new G16 accuracy budget")
    coverage=[]
    for ob in m["obligations"]:
        rr=[x for x in rows if x["case_id"] in ob["case_ids"]]
        kinds=sorted(set(x["disposition"] for x in rr))
        if not rr:status="NOT_RUN"
        elif any(x["disposition"]=="REFERENCE_TARGET_MATCHED" for x in rr):status="REFERENCE_MATCH_SCOPED"
        elif any(x["disposition"]=="DIAGNOSTIC_ONLY" for x in rr):status="DIAGNOSTIC_ONLY"
        elif set(kinds)<={"UNSUPPORTED_MODEL","REJECTED_INPUT","WORKER_FAILED"}:status="PUBLIC_REJECTION_OR_FAILURE_ONLY"
        else:status="ATTEMPTED_UNRESOLVED_OR_TARGET_MISSED"
        coverage.append(dict(**ob,disposition=status,attempts=[x["id"] for x in rr],job_dispositions=kinds,
            scope="fresh representative subset only; no full family/benchmark obligation certified"))
    failures=[dict(id=x["id"],disposition=x["disposition"],reason=x.get("reason"),
                   expected=x["disposition"] in lookup[x["case_id"]]["expected_disposition"])
              for x in rows if x["disposition"] not in ("REFERENCE_TARGET_MATCHED","DIAGNOSTIC_ONLY")]
    checks=dict(AC_G18_01=len(coverage)==32 and len(rows)==24 and all(k in by for k in ("coverage-dipole_COM","coverage-css_junctions","coverage-low_g_probe","coverage-high_p_probe")),
                AC_G18_02=len(eq)==6 and all(x["equal"] for x in eq) and accepted,
                AC_G18_03=all(x["cpu_seconds"] is not None and x["peak_single_process_rss_kib"] is not None for x in rows) and summary["charged_with_reported_overshoot"]<=200000,
                AC_G18_04=by["coverage-zero_resume"]["disposition"]=="DIAGNOSTIC_ONLY" and len(by["coverage-zero_resume"]["subattempts"])==3 and len(repaired)==9)
    summary["distinct_reference_matched_cases"]=len({x["case_id"] for x in rows if x["disposition"]=="REFERENCE_TARGET_MATCHED"})
    # Report both attempted job count and the nested public run invocations.
    summary["public_fresh_subattempts"]=sum(a["action"]!="reuse" for x in rows for a in x.get("subattempts",[]))
    summary["public_cache_reuse_subattempts"]=sum(a["action"]=="reuse" for x in rows for a in x.get("subattempts",[]))
    repair_time=time.monotonic()-t0
    result=dict(science=dict(checks=checks,rows=rows,equivalence=eq,summary=summary),
        coverage=dict(obligations=coverage,total=32,fresh=sum(x["disposition"]!="NOT_RUN" for x in coverage),not_run=sum(x["disposition"]=="NOT_RUN" for x in coverage),
            complete_family_obligations=0,counts={s:sum(x["disposition"]==s for x in coverage) for s in sorted({x["disposition"] for x in coverage})}),
        cost=dict(r["cost"],schedules=sched,timing=times,analysis_repair_wall_seconds=repair_time,
            charged_evaluations=summary["charged_with_reported_overshoot"],
            all_job_wall_seconds=sum(x["wall_seconds"] for x in rows),
            all_job_wall_per_reference_match_s=(sum(x["wall_seconds"] for x in rows)+repair_time)/summary["reference_matched"] if summary["reference_matched"] else None,
            scope="raw campaign timings retained, separate readback/analysis repair; no clean end-to-end speedup, unknown failures reserved, sampled PSS is not exact memory bound"),
        failures=failures,provenance=dict(r["provenance"],original_report_sha256=digest(original),reconciled_solver_executions=0,
            analysis_repair=dict(repaired_jobs=repaired,source_hash_unchanged=True,original_failure_count=9,original_launcher_exit=1)))
    write_json(out,result)
    print("FINAL",checks,summary,times,"analysis_wall",repair_time,flush=True)
    need(all(checks.values()),"G18 reconciliation gates")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--matrix",required=True);p.add_argument("--root",required=True);p.add_argument("--original",required=True);p.add_argument("--output",required=True);p.add_argument("--sha256",required=True);a=p.parse_args()
    reconcile(Path(a.matrix),Path(a.root),Path(a.original),Path(a.output),a.sha256)
