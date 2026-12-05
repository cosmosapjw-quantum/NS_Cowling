"""Validate the complete measured campaign, not only its successful cases."""
import hashlib,json,sys,math,statistics,tarfile,os
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3];sys.path.insert(0,str(ROOT/"python_frontend"));sys.path.insert(0,str(ROOT/"scripts"))
# The benchmark imports the package ahead of the scripts directory.
from benchmark_production_solver import read,sha,hash_obj,exact,stats,account,write,IDS
from compose_eos.production_contract import convert,validate_result
from compose_cowling.run_contract import validate_case
A=ROOT/"artifacts/production/N12";S=A/"scratch/final"
M=read(ROOT/"specs/production/benchmark_matrix.json")
N={x["id"]:x for x in read(ROOT/"artifacts/production/N09/accuracy_matrix.json")["cases"]}
cold=read(S/"cold_combined.json");t=read(S/"timing_samples.json");summary=read(S/"timing_summary.json");resumed=read(S/"resume_summary.json")
config=read(S/"fixed_config.json");cases={c["case_id"]:c for c in config["cases"]}
env=read(S/"environment.json")
assert list(cases)==list(IDS)==M["cohorts"]["performance"]
assert env["runner_sha256"]==sha(ROOT/"scripts/benchmark_production_solver.py")
assert env["config_sha256"]==sha(ROOT/"examples/production/benchmark_campaign.json")
assert len(t["samples"])==14 and summary["eligible"]
assert (A/"campaign.exit").read_text().strip()=="0"
assert all(r["counts"]==dict(accepted=6,unresolved=2,rejected=0,failed=0,executed=8,reused=0) for r in [cold,*t["samples"]])
assert resumed["counts"]==dict(accepted=6,unresolved=2,rejected=0,failed=0,executed=0,reused=8) and exact(cold,resumed)
assert t["pilot_exact"]
files={};marker_count=0
def verify_run(label,root,campaign):
    global marker_count
    assert campaign["timing_eligible"]
    assert len(campaign["rows"])==len({x["case_id"] for x in campaign["rows"]})
    if label.startswith("rep") or label=="cold_run":assert exact(cold,campaign)
    for row in campaign["rows"]:
        cid=row["case_id"];c=cases[cid];validate_case(c)
        base=root/cid/"run"
        q=read(base/"latest.json")["case_results"][0]
        p=base/q["attempt"]
        marker=read(p/"commit.json");assert len(marker["files"])==13
        for name,h in marker["files"].items():assert sha(p/name)==h,(label,cid,name)
        marker_count+=1
        assert read(p/"case.json")==c and row["request_hash"]==hash_obj(c)
        assert sha(p/"worker_result.json")==row["worker_sha256"]
        worker=read(p/"worker_result.json");e=worker["evidence"]
        sci=dict(worker);sci["evidence"]={k:v for k,v in e.items() if k not in ("loaded_library","loaded_sha256","build_key")}
        assert hash_obj(sci)==row["science_hash"]
        r=read(p/"result.json");validate_result(r,c["request"])
        assert r["input_sha256"]==sha(p/"input.bin") and r["source_sha256"]==sha(p/"representation.json")
        assert r["solver_commit"]==env["source"]["solver_commit"]
        assert marker["identity"]["code_sha256"]==env["source"]["code_sha256"]
        assert r["build_sha256"]==t["cold_build"]["sha256"]==e["loaded_sha256"]
        assert r["cache_identity"]==t["cold_build"]["key"]==e["build_key"]
        assert r["background"]==row["background"] and r["modes"]==row["modes"]
        # Retain actual N11 full receipt and candidate evidence.
    for p in sorted(root.rglob("*")):
        if p.is_file() and not p.is_symlink():files[label+"/"+p.relative_to(root).as_posix()]=p
verify_run("cold_run",S/"cold_run",cold)
for r in t["samples"]:
    label=f"rep{r['repeat']:02d}_{r['workers']}p"
    verify_run(label,S/label,r)
for w in (1,2):verify_run(f"pilot_{w}p",S/f"pilot_{w}p",read(S/f"pilot_{w}p/campaign.json"))
assert marker_count==124,marker_count
for p in (S/"environment.json",S/"fixed_config.json",S/"source_identity.json",S/"cold_build/build.json",S/"cold_build/stdout",S/"cold_build/stderr",S/"cold_build/time",S/"pilot_comparison.json",S/"timing_summary.json",S/"resume_summary.json"):
    files[str(p.relative_to(S))]=p
# Preserve the stopped/ineligible middle-control attempt too, including actual
# failure/diagnostic and compiler identity. No original source is altered.
initial=A/"scratch/campaign"
for p in sorted(initial.rglob("*")):
    if p.is_file() and "cache" not in p.relative_to(initial).parts and not p.is_symlink():
        files["initial_middle/"+p.relative_to(initial).as_posix()]=p
# Two representative cProfile runs and native query probe are independent
# diagnostics, not a part of the repeated timing series.
profile=read(A/"candidate_profiles.json")
assert all(v["exact_science"] for v in profile["profiles"].values())
assert all(v["exact"] for v in profile["source_query_probe"]["checks"].values())
# Reference comparisons: retain N09's prior finite estimate as a separate
# observed component, and charge the actual N11 root diagnostic as well.
# B06 and B11 have no 16-control native estimate; never manufacture a zero.
rows=[]
for row in cold["rows"]:
    cid=row["case_id"];c=cases[cid];o=N[cid]["observables"];obs={}
    for k in ("mass","radius","f","p1"):
        isfreq=k in ("f","p1")
        q=o[k]
        if isfreq:
            z=row["modes"][k];value=z["frequency"]["value"];local=z["frequency"]["uncertainty"]["root_polishing"]["value"]
            if value is None:
                assert cid in ("B11","B13") and k=="p1"
                assert z["science_status"]!="accepted"
                obs[k]=dict(status="unresolved",value=None,reason=z["reason"],prior_N09=q["status"]);continue
            assert z["science_status"]=="accepted" and z["identity_status"]=="identified"
            assert local is not None and 0<=local<=max(.1,1e-4*value)
        else:
            z=row["background"][k];value=z["value"];assert row["background"]["status"]=="accepted"
            if k=="mass":value=convert(value,"gravitational_mass","M_sun_nominal","geom_km")
            local=None
        ref=q.get("reference") or q.get("independent_reference")
        assert ref["status"]=="matched"
        rv=ref["value"];ru=ref["uncertainty"];gap=abs(value-rv)
        target=max(.3,3e-4*abs(rv)) if isfreq else 1e-6*abs(rv)
        native_target=max(.1,1e-4*abs(value)) if isfreq else 1e-6*abs(value)
        prior=q.get("numeric_budget",{});pu=prior.get("uncertainty");delta=None
        native_sum=None;observed_sum=gap+ru+(local if local is not None else 0.)
        if q["status"]=="target_met":
            assert pu is not None
            delta=abs(value-prior["value"])
            native_sum=delta+pu+(local if local is not None else 0.)
            observed_sum+=pu
            status="prior_N09_budget_and_current_reference_agreement" if observed_sum<=target and native_sum<=native_target else "target_not_met"
        else:
            # B06/B11 are outside the N09 6-case refinement cohort; the
            # measured direct reference comparison is not a full certificate.
            status="direct_reference_agreement_only" if observed_sum<=target else "target_not_met"
        assert status!="target_not_met",(cid,k,observed_sum,target,native_sum,native_target)
        obs[k]=dict(status=status,value=value,unit="Hz" if isfreq else "geom_km" if k=="mass" else "km",
                    prior_N09=q["status"],reference_value=rv,reference_uncertainty=ru,absolute_difference=gap,
                    local_root_estimate=local,prior_native_sampled_estimate=pu,departure_from_N09_refined=delta,
                    sampled_native_transfer_estimate=native_sum,native_target=native_target,
                    comparison_sum=observed_sum,comparison_target=target,comparison_fraction=observed_sum/target,
                    scope="finite observed comparison, not rigorous bound; N09 estimate not newly measured at N12 controls")
    rows.append(dict(case_id=cid,source_sha256=row["source_sha256"],surface=c["request"]["surface"],central=c["request"]["central"],
                     conversion=c["request"]["conversion"],controls=c["request"]["controls"],science_status=row["status"],
                     science_sha256=row["science_hash"],coverage=row["coverage"],observables=obs))
assert sum(q["status"]=="prior_N09_budget_and_current_reference_agreement" for r in rows for q in r["observables"].values())==23
assert sum(q["status"]=="direct_reference_agreement_only" for r in rows for q in r["observables"].values())==7
assert sum(q["status"]=="unresolved" for r in rows for q in r["observables"].values())==2
# Exact paired repetitions, no fastest-sample selection.
pairs=[]
for i in range(1,8):
    x,y=[next(r for r in t["samples"] if r["repeat"]==i and r["workers"]==w) for w in (1,2)]
    assert exact(x,y)
    pairs.append(dict(repeat=i,one_wall_s=x["wall_s"],two_wall_s=y["wall_s"],ratio=x["wall_s"]/y["wall_s"],
                      one_cpu_s=x["cpu_s"],two_cpu_s=y["cpu_s"],
                      one_tree_rss_bytes=x["resources"]["sampled_tree_peak_rss_bytes"],two_tree_rss_bytes=y["resources"]["sampled_tree_peak_rss_bytes"]))
s1=summary["by_workers"]["1"]["wall_s"];s2=summary["by_workers"]["2"]["wall_s"]
support=all(r["ratio"]>1 for r in pairs) and s1["q1"]>s2["q3"] and summary["speedup"]>=1.1
speed=dict(summary=summary,pairs=pairs,paired_median_ratio=statistics.median([p["ratio"] for p in pairs]),
           conditional_scaling_supported=support,criterion="all seven paired serial walls exceed parallel; nonoverlapping IQR; median ratio >=1.10; exact science",
           qualification="same algorithm and workload; no general host-independent speedup, no new algorithm adopted")
# All attempts retained in a deduplicated content-addressed tar. A shared
# archive blob is not another independent sample. Original logical paths
# map to exact bytes; the full archive stays in local backup.
index={};blobs={}
for name,p in sorted(files.items()):
    h=sha(p);index[name]=dict(sha256=h,bytes=p.stat().st_size);blobs.setdefault(h,p)
dest=A/"scratch/N12_complete_evidence.tar.gz"
with tarfile.open(dest,"w:gz") as f:
    for h,p in sorted(blobs.items()):f.add(p,arcname="sha256/"+h,recursive=False)
with tarfile.open(dest,"r:gz") as f:
    assert len(f.getmembers())==len(blobs)
    for m in f:
        assert hashlib.sha256(f.extractfile(m).read()).hexdigest()==m.name.split("/")[-1]
# Git stores one actual science payload per case, compact index/timing plus
# every raw candidate disposition in the timing rows. Full repeated receipts
# and raw bytes remain recoverable locally via the hash-index.
G=A/"science";G.mkdir(exist_ok=True)
for row in cold["rows"]:
    cid=row["case_id"];p=S/"cold_run"/cid/"run/cases"/cid/"g000001"
    out=G/(cid+".json.gz")
    import gzip
    raw=(p/"worker_result.json").read_bytes()
    out.write_bytes(gzip.compress(raw,mtime=0))
    assert gzip.decompress(out.read_bytes())==raw
write(A/"equal_error_comparison.json",dict(schema="ns_cowling.n12.equal_error.v1",cases=rows,
    all_14_exact_science=True,case_count=8,prior_N09_transferred_observables=23,direct_reference_only=7,unresolved=2,
    accuracy_scope="N09 finite observed budget transfer and independent reference agreement only; no fresh 16-control certification for B06/B11; no threshold changes",
    historical_40_star_replay="NOT_RUN_N13",speed=speed))
write(A/"timing_samples.json",dict(schema="ns_cowling.n12.timing.v1",cold_build=t["cold_build"],cold_run=cold,pilot=read(S/"pilot_comparison.json"),
    samples=t["samples"],summary=summary,paired=speed["pairs"],resumed=resumed))
write(A/"campaign_manifest.json",dict(schema="ns_cowling.n12.manifest.v1",status="PASS_SCOPED",source_identity=env["source"],
    environment=env,config=config,case_ids=list(IDS),actual_case_ids=[r["case_id"] for r in rows],count=cold["counts"],
    prebuilt_samples=14,measured_prebuilt_jobs=112,cold_jobs=8,pilot_jobs=4,complete_attempt_markers=marker_count,
    restart=resumed["counts"],scope="case-isolated N11 directories; 1/2-process orchestration; known unresolved labels retained",
    files=index,complete_evidence=dict(filename=dest.name,sha256=sha(dest),bytes=dest.stat().st_size,logical_files=len(index),unique_blobs=len(blobs)),
    cold_binary=t["cold_build"],initial_binary=read(initial/"cold_build/build.json"),
    decisions=dict(production_numerics="RETAIN_BASELINE",workers="2-process measured preferred" if support else "scaling not established",
       source_query_reuse="microprobe only, not adopted",phase_local_batch="microprobe only, not adopted"),
    profile_sha256=sha(A/"candidate_profiles.json"),accuracy_sha256=sha(A/"equal_error_comparison.json"),timing_sha256=sha(A/"timing_samples.json")))
print("N12_VALIDATED",marker_count,len(index),len(blobs),summary["speedup"],support)
print("SPEED",json.dumps(speed,indent=2))
print("ARCHIVE",dest,sha(dest),dest.stat().st_size)
