#!/usr/bin/env python3
"""N12: bounded, source-locked, identical-workload campaign through N11.

One independent N11 run directory per case. Only process scheduling varies.
No changes to numerical kernel, root search, profile levels or identity gates.
"""
from __future__ import annotations
import argparse, concurrent.futures, hashlib, json, math, os, platform, resource
import statistics, subprocess, sys, threading, time, traceback
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
# scripts/compose_cowling.py must not shadow the package.
sys.path.insert(0,str(ROOT/"python_frontend"))
IDS=("B03","B04","B05","B06","B09","B10","B11","B13")
THREAD_ENV=dict(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
def read(p): return json.loads(Path(p).read_text())
def sha(p):
    with Path(p).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()
def wire(x): return json.dumps(x,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
def hash_obj(x): return hashlib.sha256(wire(x)).hexdigest()
def write(p,x):
    p=Path(p); t=p.with_suffix(p.suffix+".tmp")
    with t.open("w") as f:
        json.dump(x,f,indent=2,allow_nan=False);f.write("\n");f.flush();os.fsync(f.fileno())
    t.replace(p)
def require(v,msg):
    if not v: raise ValueError(msg)
def account(ids,rows):
    ids=list(ids)
    require(len(ids)==len(set(ids)),"duplicate requested ID")
    got=[r["case_id"] for r in rows]
    require(len(got)==len(ids) and set(got)==set(ids),"missing/duplicate/unexpected case")
    counts={k:0 for k in ("accepted","unresolved","rejected","failed","executed","reused")}
    for r in rows:
        status=r["status"];action=r["action"]
        require(status in ("accepted","unresolved","rejected","failed"),"invalid science status")
        require(action in ("executed","reused"),"invalid action")
        require(r["exit_code"] in {"accepted":(0,),"unresolved":(4,),"rejected":(4,),"failed":(2,3)}[status],"status/exit conflict")
        counts[status]+=1;counts[action]+=1
    return counts

def env(cache):
    e=dict(os.environ,**THREAD_ENV,PYTHONPATH=str(ROOT/"python_frontend"),COMPOSE_EOS_NATIVE_CACHE=str(cache),
           COWLING_FFLAGS="-O2 -fPIC -shared -ffree-line-length-none",COWLING_LDFLAGS="",COWLING_LIBS="-lblas")
    for k in ("COMPOSE_EOS_FORTRAN_ROOT","COMPOSE_EOS_FORTRAN_EXE","COMPOSE_EOS_NATIVE_BUILD_DIR"):
        e.pop(k,None)
    return e
def host():
    import psutil
    return dict(time_ns=time.time_ns(),loadavg=list(os.getloadavg()),cpu_times=psutil.cpu_times()._asdict(),
                mem_available_bytes=psutil.virtual_memory().available,swap_used_bytes=psutil.swap_memory().used,
                cpu_affinity=sorted(os.sched_getaffinity(0)),cpu_freq=psutil.cpu_freq()._asdict() if psutil.cpu_freq() else None,
                pressure={k:Path("/proc/pressure/"+k).read_text() for k in ("cpu","memory","io") if Path("/proc/pressure/"+k).is_file()})
class Monitor:
    """Sum sampled process-tree RSS; shared pages may be counted repeatedly."""
    def __init__(self):
        import psutil
        self.proc=psutil.Process();self.stop=threading.Event()
        self.peak=0;self.samples=0;self.max_children=0
        self.thread=threading.Thread(target=self.loop,daemon=True)
    def loop(self):
        import psutil
        while not self.stop.is_set():
            try:
                ps=[self.proc,*self.proc.children(recursive=True)]
                v=0;alive=0
                for p in ps:
                    try:v+=p.memory_info().rss;alive+=1
                    except (psutil.NoSuchProcess,psutil.AccessDenied):pass
                self.peak=max(self.peak,v);self.max_children=max(self.max_children,alive-1);self.samples+=1
            except (psutil.NoSuchProcess,psutil.AccessDenied): pass
            self.stop.wait(.10)
    def __enter__(self):self.thread.start();return self
    def __exit__(self,*args):self.stop.set();self.thread.join()
    def report(self):return dict(sampled_tree_peak_rss_bytes=self.peak,rss_sample_count=self.samples,sample_interval_s=.1,max_descendant_processes=self.max_children,
                               caveat="sampled sum RSS including scheduler and descendants; shared pages double-counted; not exact aggregate peak")

def config_for(cases,base):
    import copy
    out=copy.deepcopy(cases)
    for c in out:
        p=(base/c["source"]["path"]).resolve()
        c["source"]["path"]=str(p)
    return out
def verify_config(cases):
    matrix=read(ROOT/"specs/production/benchmark_matrix.json")
    require([c["case_id"] for c in cases]==matrix["cohorts"]["performance"]==list(IDS),"fixed performance cohort")
    from compose_cowling.run_contract import validate_case,_source_bytes
    for c in cases:
        r=validate_case(c);p,raw,rep=_source_bytes(c,ROOT)
        require(hashlib.sha256(rep).hexdigest()==r["source_sha256"],"source digest mismatch")
        t=r["controls"]
        require((t["geometry_samples"],t["source_samples"],t["tov_rtol"],t["tov_atol"],t["mode_rtol"],t["mode_atol"],t["root_xtol_hz"],t["center_radius_km"])==((4097,2049) if c["case_id"]=="B10" else (2049,4097))+(3e-10,3e-11,1e-9,1e-12,1e-5,.001),"locked N09/N11 controls changed")
        require(t["compiler_profile"]=="gfortran/O2","compiler profile changed")
        require(t["tov_max_step_h"]==.004 and t["mode_max_step_h"]==.002,"step cap changed")
    return True

def failed_row(case,reason,exit_code=3,action="executed"):
    return dict(case_id=case["case_id"],status="failed",exit_code=exit_code,action=action,reason=reason,science_hash=None,request_hash=hash_obj(case))

def summarize_attempt(case,run,summary):
    from compose_eos.production_contract import validate_result
    require(len(summary["case_results"])==1,"missing or multiple case results")
    q=summary["case_results"][0]
    require(q["case_id"]==case["case_id"],"case identity mismatch")
    result=q["result"];code=q["exit_code"]
    require(summary["exit_code"]==code,"batch/case exit mismatch")
    if result is None:return failed_row(case,q["reason"],code,q["action"])
    validate_result(result,case["request"])
    path=run/q["attempt"]
    marker=read(path/"commit.json")
    require(len(marker["files"])==13,"incomplete marker")
    for n,h in marker["files"].items():require((path/n).is_file() and sha(path/n)==h,"invalid marker member "+n)
    w=read(path/"worker_result.json");rec=read(path/"receipt.json")
    require(read(path/"case.json")==case,"actual request differs")
    require(result==read(path/"result.json"),"summary/result mismatch")
    if code==0:status="accepted"
    elif code==4:status="rejected" if w["kind"]=="source_rejection" else "unresolved"
    else:status="failed"
    ev=w.get("evidence",{})
    sci={k:v for k,v in w.items()}
    # Exact scientific payload; only file location is not a physical quantity.
    if ev:
        sci["evidence"]={k:v for k,v in ev.items() if k not in ("loaded_library","loaded_sha256","build_key")}
    phases=dict(build_s=rec["build_process"]["wall_seconds"],worker_s=rec["worker_process"]["wall_seconds"])
    return dict(case_id=case["case_id"],status=status,exit_code=code,action=q["action"],reason=q["reason"],
                request_hash=hash_obj(case),science_hash=hash_obj(sci),worker_sha256=sha(path/"worker_result.json"),
                build_sha256=result["build_sha256"],cache_identity=result["cache_identity"],attempt=str(path.relative_to(run.parent)),
                source_sha256=result["source_sha256"],input_sha256=result["input_sha256"],config_sha256=result["config_sha256"],
                phase_wall_s=phases,background=result["background"],modes=result["modes"],
                coverage=dict(samples=len(ev.get("coverage",{}).get("samples",[])),candidates=len(ev.get("candidates",[])),
                    numerical_admitted=sum(c["numerical_status"]=="LOCAL_ROOT_DIAGNOSTIC_ADMITTED" for c in ev.get("candidates",[])),
                    dispositions=[dict(bracket=c["bracket_hz"],status=c["numerical_status"],signature=c["signature"],
                                       reason=c.get("profile_reason"),resolutions={k:v["status"] for k,v in c["resolutions"].items()}) for c in ev.get("candidates",[])]))

def run_case(case,folder,cache,receipt,resume=False):
    folder.mkdir(parents=True,exist_ok=resume)
    cfg=folder/"config.json";run=folder/"run"
    if not resume:write(cfg,dict(schema="ns_cowling.production.run.v1",cases=[case]))
    else: require(read(cfg)["cases"]==[case],"resume config changed")
    label="resume" if resume else "run"
    argv=[sys.executable,"-m","compose_cowling.cli",label]
    if resume: argv+=["--run-dir",str(run)]
    else:argv+=["--config",str(cfg),"--output-dir",str(run),"--source-receipt",str(receipt)]
    cmd=["/usr/bin/time","-q","-f","%e %U %S %M %x","-o",str(folder/(label+".time")),*argv]
    t=time.perf_counter()
    with (folder/(label+".stdout")).open("wb") as stdout,(folder/(label+".stderr")).open("wb") as stderr:
        try:r=subprocess.run(cmd,env=env(cache),cwd=ROOT,stdout=stdout,stderr=stderr,timeout=480)
        except (subprocess.TimeoutExpired,OSError) as exc:
            r=None;stderr.write(str(exc).encode())
    try:
        require(r is not None and r.returncode in (0,2,3,4),"worker process failure")
        s=read(run/"latest.json")
        require(s["exit_code"]==r.returncode,"CLI exit mismatch")
        q=summarize_attempt(case,run,s)
    except Exception as exc:q=failed_row(case,type(exc).__name__+": "+str(exc))
    q["elapsed_s"]=time.perf_counter()-t
    try:
        vals=(folder/(label+".time")).read_text().split()
        require(len(vals)==5,"missing timing")
        q["resource"]=dict(wall_s=float(vals[0]),user_s=float(vals[1]),system_s=float(vals[2]),maxrss_kib=int(vals[3]),process_exit=int(vals[4]))
    except (ValueError,OSError):q["resource"]=None
    write(folder/(label+"_account.json"),q)
    return q

def campaign(cases,out,workers,cache,receipt,*,resume=False):
    out=Path(out);out.mkdir(parents=True,exist_ok=resume)
    require(workers in (1,2),"workers must be 1 or 2")
    t=time.perf_counter();before=host();u=resource.getrusage(resource.RUSAGE_CHILDREN)
    results=[]
    with Monitor() as monitor:
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            fs={pool.submit(run_case,c,out/c["case_id"],cache,receipt,resume):c for c in cases}
            for f in concurrent.futures.as_completed(fs):
                try:q=f.result()
                except Exception as exc:q=failed_row(fs[f],type(exc).__name__+": "+str(exc))
                results.append(q)
    wall=time.perf_counter()-t;v=resource.getrusage(resource.RUSAGE_CHILDREN)
    rows=sorted(results,key=lambda x:[c["case_id"] for c in cases].index(x["case_id"]))
    counts=account([c["case_id"] for c in cases],rows)
    result=dict(schema="ns_cowling.n12.campaign.v1",workers=workers,wall_s=wall,cpu_s=v.ru_utime+v.ru_stime-u.ru_utime-u.ru_stime,
        child_maxrss_kib=v.ru_maxrss,resources=monitor.report(),host_before=before,host_after=host(),counts=counts,rows=rows,
        stage_costs=dict(build_check_s=sum(r.get("phase_wall_s",{}).get("build_s",0.) for r in rows),
                         worker_s=sum(r.get("phase_wall_s",{}).get("worker_s",0.) for r in rows),
                         case_elapsed_s=sum(r["elapsed_s"] for r in rows if "elapsed_s" in r),
                         outside_build_and_worker_s=sum(r["elapsed_s"]-sum(r.get("phase_wall_s",{}).values()) for r in rows if "elapsed_s" in r),
                         caveat="sum over cases, not parallel wall; outside = orchestration/IO/import/provenance/accounting, not pure IO"),
        timing_eligible=counts["failed"]==0 and all(r.get("resource") is not None for r in rows))
    write(out/("resume_campaign.json" if resume else "campaign.json"),result)
    return result

def exact(a,b):
    aa={r["case_id"]:r for r in a["rows"]};bb={r["case_id"]:r for r in b["rows"]}
    return set(aa)==set(bb) and all(aa[k].get("science_hash") is not None and all(aa[k].get(x)==bb[k].get(x) for x in
      ("science_hash","request_hash","status","exit_code","coverage","source_sha256","input_sha256","cache_identity","build_sha256")) for k in aa)

def prebuild(cache,folder):
    folder.mkdir(parents=True,exist_ok=False)
    cmd=[sys.executable,str(ROOT/"fortran_eos/build_support.py"),"ensure","cowling","--root",str(ROOT)]
    t=time.perf_counter();before=host()
    with (folder/"stdout").open("wb") as f,(folder/"stderr").open("wb") as g:
        with Monitor() as mon:
            p=subprocess.run(["/usr/bin/time","-q","-f","%e %U %S %M %x","-o",str(folder/"time"),*cmd],env=env(cache),cwd=ROOT,stdout=f,stderr=g,timeout=180)
    require(p.returncode==0,"cold build failed")
    path=Path((folder/"stdout").read_text().strip())
    m=read(path.parent/"build_manifest.json")
    out=dict(wall_s=time.perf_counter()-t,argv=cmd,resources=mon.report(),host_before=before,host_after=host(),path=str(path),sha256=sha(path),
             key=m["key"],manifest_sha256=sha(path.parent/"build_manifest.json"),timing=(folder/"time").read_text().strip(),exit_code=p.returncode)
    write(folder/"build.json",out);return out

def stats(values):
    require(len(values)==7 and all(math.isfinite(v) and v>0 for v in values),"seven positive samples required")
    q=statistics.quantiles(values,n=4,method="inclusive")
    return dict(median=statistics.median(values),minimum=min(values),maximum=max(values),q1=q[0],q3=q[2],iqr=q[2]-q[0],samples=values)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--config",type=Path,default=ROOT/"examples/production/benchmark_campaign.json")
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--workers",type=int,choices=(1,2),default=1)
    p.add_argument("--mode",choices=("full","once","resume"),default="full")
    a=p.parse_args();out=a.output.resolve();cache=out/"cache"
    cases=config_for(read(a.config)["cases"],a.config.resolve().parent);verify_config(cases)
    from compose_cowling import export_source_identity
    if a.mode=="resume":
        receipt=out/"source_identity.json"
        r=campaign(cases,out/"once",a.workers,cache,receipt,resume=True);print(r["counts"]);return
    out.mkdir(parents=True,exist_ok=False)
    receipt=out/"source_identity.json";src=export_source_identity();write(receipt,src)
    write(out/"fixed_config.json",dict(schema="ns_cowling.production.run.v1",cases=cases))
    meta=dict(source=src,config_sha256=sha(a.config),fixed_config_sha256=sha(out/"fixed_config.json"),runner_sha256=sha(Path(__file__)),
        matrix_sha256=sha(ROOT/"specs/production/benchmark_matrix.json"),accuracy_sha256=sha(ROOT/"artifacts/production/N09/accuracy_matrix.json"),
        host=host(),platform=platform.platform(),python=sys.version,compiler=subprocess.check_output(["gfortran","--version"],text=True).splitlines()[0],
        env=THREAD_ENV,order="cold serial; two-case pilots 1/2; alternating paired 7 x 1/2 prebuilt",budget=dict(cpu_s=14400,wall_s=14400,workers=2))
    write(out/"environment.json",meta)
    t=time.perf_counter();b=prebuild(cache,out/"cold_build")
    if a.mode=="once":
        r=campaign(cases,out/"once",a.workers,cache,receipt);print(r["counts"]);return
    cold=campaign(cases,out/"cold_run",1,cache,receipt)
    cold["cold_build_plus_run_s"]=b["wall_s"]+cold["wall_s"]
    write(out/"cold_combined.json",cold)
    print("COLD",cold["counts"],cold["wall_s"],flush=True)
    pilot=[c for c in cases if c["case_id"] in ("B05","B09")]
    x=campaign(pilot,out/"pilot_1p",1,cache,receipt);y=campaign(pilot,out/"pilot_2p",2,cache,receipt)
    write(out/"pilot_comparison.json",dict(exact=exact(x,y),one=x["wall_s"],two=y["wall_s"],scope="same numerical algorithm, worker scheduling only"))
    print("PILOT",exact(x,y),x["wall_s"],y["wall_s"],flush=True)
    require(cold["timing_eligible"] and exact(x,y),"pilot/cold failure; preserve evidence")
    samples=[]
    for i in range(7):
        for w in ((1,2) if i%2==0 else (2,1)):
            require(time.perf_counter()-t<13000,"bounded wall budget")
            r=campaign(cases,out/f"rep{i+1:02d}_{w}p",w,cache,receipt)
            r["repeat"]=i+1;r["exact_cold_science"]=exact(cold,r)
            r["timing_eligible"]=r["timing_eligible"] and r["exact_cold_science"]
            samples.append(r);write(out/"timing_samples.json",dict(samples=samples,cold_build=b,cold_run=cold,pilot_exact=exact(x,y)))
            print("REPEAT",i+1,w,r["wall_s"],r["cpu_s"],r["counts"],r["exact_cold_science"],flush=True)
    eligible=all(r["timing_eligible"] for r in samples)
    summary={}
    if eligible:
        for w in (1,2):
            ss=[r for r in samples if r["workers"]==w]
            summary[str(w)]={k:stats([r[k] for r in ss]) for k in ("wall_s","cpu_s")}
            summary[str(w)]["tree_peak_rss_bytes"]=stats([r["resources"]["sampled_tree_peak_rss_bytes"] for r in ss])
    write(out/"timing_summary.json",dict(eligible=eligible,samples=len(samples),by_workers=summary,
       speedup=summary["1"]["wall_s"]["median"]/summary["2"]["wall_s"]["median"] if eligible else None,
       scope="observed same-workload scaling; no change of numerical method"))
    # N11 restart through all cases, no rerun expected for the completed
    # accepted and explicitly unresolved cases.
    resumed=campaign(cases,out/"rep01_2p",2,cache,receipt,resume=True)
    write(out/"resume_summary.json",resumed)
    print("RESUME",resumed["counts"],flush=True)
    print("DONE",eligible,summary,flush=True)
if __name__=="__main__":main()
