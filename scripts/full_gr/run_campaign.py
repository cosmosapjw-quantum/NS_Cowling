#!/usr/bin/env python3
"""G18 bounded installed-solver campaign. All jobs have immutable receipts.
Run with the clean installed interpreter (-I), NOT PYTHONPATH=checkout.
"""
import argparse,copy,hashlib,json,math,os,resource,shutil,signal,statistics,subprocess,sys,time,traceback
from pathlib import Path
import numpy as np
from compose_modes.campaign import validate_matrix,score_frequency,equivalent,summarize,CampaignReport
from compose_modes.provenance import ensure_build,runtime_identity,environment_identity,verify_build
from compose_modes.api import prepare,matcher,plain
from compose_modes.run import run_request,resume_run,inspect_run
from compose_modes.contracts import REQUEST_SCHEMA,quantity,complex_of
from compose_cowling._run_io import digest,digest_obj,write_json,read_json
from compose_modes.operators import C_KM

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def physical(req):
    return digest_obj(dict(background={k:v for k,v in req["background"].items() if k not in ("rtol","max_step_h")},perturbation=req["perturbation"]))
def reference_score(c,value,bg):
    ref=c["accuracy"];rr=ref.get("background");req=c["request"]
    key=physical(req)
    if rr:
        if bg["model"]["identity"]!=rr["eos_identity"] or bg["surface_h"]!=rr["surface_h"] or not bg["surface"]["vacuum_matched"]:key="MISMATCH"
        if rr["central_h"] is not None and abs(bg["central_h"]-rr["central_h"])>1e-12:key="MISMATCH"
        if max(abs(bg[k]/rr[k]-1) for k in ("radius_km","mass_geom_km"))>1e-6:key="MISMATCH"
    v=score_frequency(value,ref,key)
    v["background_comparison"]=None if not rr else {k:abs(bg[k]/rr[k]-1) for k in ("radius_km","mass_geom_km")}
    return v

def install_build_cache(dest,b):
    """Copy prebuilt verified bytes into G17's own cache namespace."""
    verify_build(b)
    p=dest/"native"/b["key"]/"prebuilt";p.mkdir(parents=True)
    lib=p/"libcompose_modes.so"
    shutil.copy2(b["path"],lib);need(digest(lib)==b["sha256"],"prebuild byte copy")
    write_json(p/"manifest.json",dict(b,path=str(lib)))
def public(c,root,b):
    r=c["request"];case_root=root/"run";case_root.mkdir()
    if r["accuracy"]["backend"]=="fortran_native":install_build_cache(case_root,b)
    cfg=dict(schema=REQUEST_SCHEMA,cases=[r])
    a=run_request(cfg,case_root);initial=a["results"][0]["result"]
    attempts=[dict(action="fresh",attempt=a["results"][0]["attempt"],counts=a["counts"],result=initial)]
    total=initial["execution"]["evaluations"]
    if c["route"]=="resume":
        v=resume_run(case_root);need(v["counts"]["reused"]==1 and v["results"][0]["result"]==initial,"identical resume")
        attempts.append(dict(action="reuse",attempt=v["results"][0]["attempt"],counts=v["counts"]))
        p=case_root/v["results"][0]["attempt"]/"commit.json"
        marker=p.read_bytes();p.rename(p.with_name("interruption_marker_preserved.json"))
        try:inspect_run(case_root);raise RuntimeError("missing marker accepted")
        except (ValueError,OSError):pass
        z=resume_run(case_root);need(z["counts"]["executed"]==1 and z["results"][0]["attempt"]!=v["results"][0]["attempt"] and z["results"][0]["result"]==initial,"interrupted attempt not reexecuted")
        need((p.with_name("interruption_marker_preserved.json")).read_bytes()==marker,"interrupted marker evidence changed")
        attempts.append(dict(action="interrupted_marker_recompute",attempt=z["results"][0]["attempt"],counts=z["counts"]))
        total+=z["results"][0]["result"]["execution"]["evaluations"]
        need(inspect_run(case_root)==z,"resume readback")
    else:need(inspect_run(case_root)==a,"public readback")
    try:
        status,score=classify_public(c,initial)
    except (ValueError,KeyError,TypeError,RuntimeError) as e:
        # A verified physical receipt already exists. Never misclassify
        # analysis exceptions as a failure of the isolated solver process.
        return dict(disposition="ANALYSIS_FAILED",evaluation_count=total,score=None,result=initial,subattempts=attempts,
                    reason=str(e),trace=traceback.format_exc(),scope="postprocessing failure; valid raw solver receipt retained")
    return dict(disposition=status,evaluation_count=total,score=score,result=initial,subattempts=attempts,
        scope="G17 public solver; actual execution independent of reference score; no new integrated G16 accuracy certification")

def classify_public(c,initial):
    status=initial["execution"]["status"];score=None;kind=c["accuracy"].get("kind")
    if status=="COMPLETED":
        if kind=="neutral_screen":
            status=initial["modes"][0]["root_status"] if len(initial["modes"])==1 else "NUMERICALLY_UNRESOLVED"
        elif "real_target" in c["accuracy"]:
            if len(initial["modes"])!=1:status="INCOMPLETE_WINDOW"
            elif initial["modes"][0]["root_status"]=="NEUTRAL_UNRESOLVED":status="NEUTRAL_UNRESOLVED"
            else:
                m=initial["modes"][0];score=reference_score(c,m["omega"],initial["provenance"]["background"])
                status=score["status"]
                # G17 count must be recovered, not just a single root.
                if c["id"]=="axial_local" and not all(x["status"]=="COUNT_MATCHED_NUMERICALLY" and x["count"]==x["recovered"]==1 for x in initial["regions"]):status="INCOMPLETE_WINDOW"
                # Additional radial uncertainty check in the signed coordinate.
                if m["sector"]=="radial":
                    u=m["evidence"]["omega2_uncertainty"];x=m["evidence"]["omega2"]
                    amp=math.sqrt(abs(x));screen=max(abs(math.sqrt(abs(x)+u)-amp),abs(amp-math.sqrt(max(0.,abs(x)-u))))
                    target=c["accuracy"]["real_target" if x>0 else "imag_target"]
                    score["radial_phase_FE_screen_rad_s"]=screen
                    if screen>target:status="TARGET_MISSED"
        else:status="DIAGNOSTIC_ONLY"
    return status,score

def diag(c,b):
    from compose_modes.background import solve_background,BackgroundEOS,NativeKernel
    from compose_modes.radial import KRPolytrope,RadialProblem,NativeRadialKernel
    from compose_modes.dipole import DipoleProblem,NativeDipoleKernel
    from compose_modes.polar import NativePolarKernel
    from compose_modes.axial import NativeAxialKernel
    from compose_modes.lowfreq import AllVPolarMatching,NativeLowFrequencyKernel
    from compose_modes.exterior import NativeExteriorKernel
    from compose_modes.spectrum import StellarMatching,NativeMatchingKernel
    from compose_modes.contours import SpectralWindow,Pole,root_count
    from compose_modes.interfaces import LayeredPolar,NativeJunctionKernel,InterfaceLaw,junction_matrix,junction_residual
    from compose_modes.material import MaterialModel
    from compose_modes.conventions import CANONICAL,ModePhase,RateEvidence,observables
    cap=c["reserved"];r=c["request"];p=r.get("perturbation");ops=[];bg=None;count=0;extras=0;data={};score=None
    lib=b["path"]
    def used():
        return count+extras+sum(o._used() for o in ops)
    def remain():return max(1,cap-used())
    try:
        if c["id"]=="analytic_fixtures":
            f=lambda z:(z-.2)*(z+.3)/(z-.1j)
            win=SpectralWindow(0j,1.,ell=2,parity="axial",sheet="entire_fixture")
            z=root_count(f,win,[Pole(.1j,1)],n=8,budget=cap-4);count=z.get("calls",cap-4)+2
            d=observables(ModePhase(2,1,10.,-2.,RateEvidence.ESTIMATED,.01),CANONICAL)
            g=observables(ModePhase(2,-1,0.,2.,RateEvidence.ESTIMATED,.01),CANONICAL)
            need(z["status"]=="COUNT_STABLE_NUMERICALLY" and z["zero_count"]==2 and d["amplitude_damping_time_s"]==.5 and g["amplitude_growth_time_s"]==.5,"analytic fixture")
            return dict(disposition="DIAGNOSTIC_ONLY",evaluation_count=count,score=None,diagnostic=plain(dict(count=z,damped=d,growing=g)),scope="known rational pole/zero and exact sign fixture")
        # Fixed diagnostic background controls: analytic models max_step_h=.01,
        # same native TOV point kernel, fixed physical input; record actual controls.
        bb=dict(r["background"]);h=bb.get("central_h")
        if bb["kind"]=="css":
            eos=BackgroundEOS.piecewise_css(surface_energy=bb["surface_energy"],surface_density=bb["surface_density"],transition_h=bb["transition_h"],
                    energy_jumps=bb["energy_jumps"],sound_speeds=bb["sound_speeds"],h_max=bb["h_max"])
        elif bb["kind"]=="kr_polytrope":
            eos=KRPolytrope(bb["K_km2"],bb["index"]);h=eos.central_h_from_density(bb["rho_c_1e15"])
        else:eos=BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=bb["quartic_mev"],susceptibility_mev=bb["susceptibility_mev"]),completion="declared_analytic_to_zero")
        bg=solve_background(eos,central_h=h,max_step_h=bb.get("max_step_h",.01),rtol=bb.get("rtol",1e-10),max_evaluations=cap,native_kernel=NativeKernel(lib))
        count=bg.nfev;data["background"]=plain(bg.summary());need(count<cap,"RESOURCE_LIMIT background")
        if c["id"]=="dipole_COM":
            # Also count independent gauge transport RHS, not just main dipole.
            import compose_modes.dipole as mod
            original=mod.solve_ivp;counter=[0]
            def ivp(fun,*a,**kw):
                def rhs(t,y):
                    counter[0]+=1
                    need(count+counter[0]<=cap,"RESOURCE_LIMIT dipole including gauge")
                    return fun(t,y)
                return original(rhs,*a,**kw)
            mod.solve_ivp=ivp
            try:
                o=DipoleProblem(bg,"equilibrated",native=NativeDipoleKernel(lib))
                v=o.solve(r["bracket_khz"],profile_points=5,center_fraction=.002,surface_fraction=1e-5,rtol=1e-8,max_evaluations=remain())
            finally:
                mod.solve_ivp=original;extras+=counter[0]
            data["dipole"]=plain(v);data["gauge_inclusive_evals"]=counter[0]
            score=reference_score(c,dict(real=v.omega,imag=0.),bg.summary());disp=score["status"]
            need(v.news_flux==v.gw_damping_rate==0 and v.gauge_rank==1 and v.match_residual<1e-6,"dipole COM contract")
        elif c["id"]=="css_junctions":
            o=LayeredPolar(bg,"equilibrated",2,native=NativePolarKernel(lib),junction_native=NativeJunctionKernel(lib))
            om=complex(*r["omega"]);rows=[]
            for kind in r["perturbation"]["conversion"]:
                for i in range(len(bg.crossings)):
                    law=InterfaceLaw.from_background(bg,i,kind)
                    left=np.array([.3+.2j,-.2+.1j,.12-.03j,.04+.02j]);T=junction_matrix(om,o,law)
                    z=junction_residual(o,om,law,left,T@left);extras+=3
                    rows.append(dict(kind=kind,index=i,fluid=z["fluid_relative"],geometry=z["geometry_relative"],flux=z["flux_relative"],
                                     trace=plain(z)))
            surf=bg.surface_map();data.update(junctions=rows,surface=plain(surf),crossings=list(bg.crossings))
            need(len(rows)==4 and max(max(v["fluid"],v["geometry"],v["flux"]) for v in rows)<c["accuracy"]["geometry_target"] and surf["interior"]["pressure"]==0 and surf["interior"]["epsilon"]>0,"junction/surface trace")
            disp="DIAGNOSTIC_ONLY"
        elif c["id"]=="radial_n8_FE":
            N=r["mesh"];extras+=4*N;need(used()<=cap,"RESOURCE_LIMIT FE")
            o=RadialProblem(bg,"equilibrated",native_kernel=NativeRadialKernel(lib));vals,nodes,res=o.matrix(N,r["n"])
            f=math.sqrt(vals[r["n"]]*o.scale)/(2*math.pi);err=abs(f-c["accuracy"]["reference_hz"])
            data.update(frequency_hz=f,nodes=nodes,lambda_values=plain(vals),residuals=res,error_hz=err,target_hz=c["accuracy"]["target_hz"])
            disp="TARGET_MISSED" if err>c["accuracy"]["target_hz"] else "REFERENCE_TARGET_MATCHED"
        elif c["id"]=="polar_local":
            a=r["accuracy"];sd=r["spectral_domain"];k=complex_of(sd["center"],"Momega")
            win=SpectralWindow(k,sd["radius"],p["ell"],p["sector"],sd["sheet"])
            o=matcher(bg,p,a,win,b,remain());ops.append(o)
            f=o.determinant(k);h=1e-6;D=(o.determinant(k+h)-f)/h;z=k-f/D
            primary=o.residual(z)
            v=matcher(bg,p,a,win,b,remain(),alternate=True);ops.append(v);alt=v.residual(z)
            need(win.contains(z) and max(primary["svd_relative"],alt["svd_relative"])<1e-7 and max(primary["outgoing_mismatch"],alt["outgoing_mismatch"])<2e-6,"NUMERICALLY_UNRESOLVED local root")
            om=z*o.scale;data.update(k=plain(z),omega=quantity(float(om.real),float(om.imag),"rad/s"),correction=plain(-f/D),
                          primary=plain(primary),alternate=plain(alt),controls=[plain(o.controls),plain(v.controls)],count=None,label=None)
            score=reference_score(c,data["omega"],bg.summary());disp=score["status"]
        else:
            k=complex(*r["k"]);t=r["controls"]
            win=SpectralWindow(k,t["window"]["radius"],ell=2,parity="polar")
            o=AllVPolarMatching(bg,win,closure=p["closure"],polar_native=NativePolarKernel(lib),low_native=NativeLowFrequencyKernel(lib),
                  axial_native=NativeAxialKernel(lib),exterior_native=NativeExteriorKernel(lib),matching_native=NativeMatchingKernel(lib),
                  method="compactified_collocation",center=t["center"],surface=t["surface"],rtol=t["rtol"],step=t["step"],
                  mesh=t["mesh"],angle=t["theta"],collocation_points=t["collocation_points"],collocation_scale=t["collocation_scale"],max_operator=remain())
            ops.append(o);z=o.residual(k)
            data.update(k=plain(k),residual=plain(z),controls=plain(o.controls),damping="DAMPING_UNRESOLVED",count=None,label=None)
            disp="DIAGNOSTIC_ONLY"
        need(used()<=cap,"RESOURCE_LIMIT diagnostic")
        return dict(disposition=disp,evaluation_count=used(),score=score,diagnostic=plain(data),scope="installed lower-level diagnostic; not public API capability, no new completeness")
    except Exception as e:
        # Cap is a reservation, not an exact estimate after a failed call.
        return dict(disposition="NUMERICALLY_UNRESOLVED",evaluation_count=None if used()>cap or bg is None else used(),score=score,
            diagnostic=plain(data),reported_lower_bound=used(),reason=str(e),trace=traceback.format_exc(),scope="failed diagnostic retained")

def one(case_path,out,build_path):
    resource.setrlimit(resource.RLIMIT_AS,(2**31,2**31))
    c=read_json(case_path);b=verify_build(read_json(build_path));root=Path(out)
    src=runtime_identity();env=environment_identity();t=time.monotonic()
    try:r=diag(c,b) if c["route"]=="diagnostic" else public(c,root,b)
    except Exception as e:r=dict(disposition="WORKER_FAILED",evaluation_count=None,reason=str(e),trace=traceback.format_exc())
    need(runtime_identity()==src and environment_identity()==env,"installed source drift")
    r.update(case_id=c["id"],physics_key=physical(c["request"]) if "background" in c["request"] else digest_obj(c["request"]),
             source_sha256=src["code_sha256"],build_sha256=b["sha256"],case_sha256=digest_obj(c),inner_seconds=time.monotonic()-t)
    write_json(root/"job_result.json",r)

def descendants(pid):
    out=set();todo=[pid]
    while todo:
        p=todo.pop()
        if p in out:continue
        out.add(p)
        try:
            for t in Path(f"/proc/{p}/task").iterdir():todo.extend(int(q) for q in (t/"children").read_text().split())
        except (OSError,ValueError):pass
    return out
def pss(pids):
    value=0;seen=set()
    for pid in pids:seen.update(descendants(pid))
    for p in seen:
        try:
            for ln in Path(f"/proc/{p}/smaps_rollup").read_text().splitlines():
                if ln.startswith("Pss:"):value+=int(ln.split()[1]);break
        except (OSError,ValueError):pass
    return value
def mem_available():return int(next(x.split()[1] for x in Path("/proc/meminfo").read_text().splitlines() if x.startswith("MemAvailable:")))
def projection(row,c):
    r=row["result"]
    return dict(status=r["execution"]["status"],modes=r["modes"],regions=r["regions"],zero_subspaces=r["zero_subspaces"],continua=r["continua"],response=r["response"],
       target={k:c["accuracy"].get(k) for k in ("real_target","imag_target")},physics_key=row["physics_key"],source_sha256=row["source_sha256"],build_sha256=row["build_sha256"])
def execute(matrix,root,expected_hash):
    need(digest(matrix)==expected_hash,"frozen matrix identity")
    m=validate_matrix(read_json(matrix));root=Path(root).resolve();root.mkdir(exist_ok=False,parents=True)
    write_json(root/"frozen_matrix.json",m);src=runtime_identity();env=environment_identity()
    need(Path(__import__("compose_modes").__file__).is_relative_to(Path(sys.prefix)),"must run installed package")
    need(mem_available()*1024/2>=m["caps"]["allocation_gib"]*2**30,"memory preflight")
    initial_mem=mem_available();begin=time.monotonic();cpu=0.;charged=0;rows=[];schedules=[]
    t=time.monotonic();b=ensure_build(root/"native_anchor");build_wall=time.monotonic()-t
    write_json(root/"build.json",b)
    lookup={c["id"]:c for c in m["cases"]}
    script=Path(__file__).resolve()
    for s in m["schedule"]:
        n=s["workers"];pending=list(s["cases"]);live=[];block=[];peak=0;group_start=time.monotonic()
        if n==2:
            need(mem_available()*1024/2>=m["caps"]["allocation_gib"]*2**30,"post-pilot memory preflight")
        def launch(cid):
            c=lookup[cid];key=s["id"]+"-"+cid;dest=root/key;dest.mkdir()
            write_json(dest/"case.json",c)
            argv=["/usr/bin/time","-f","%e %U %S %M %x","-o",str(dest/"time.txt"),sys.executable,"-I",str(script),"--one",str(dest/"case.json"),str(dest),str(root/"build.json")]
            out=(dest/"stdout.txt").open("xb");err=(dest/"stderr.txt").open("xb")
            p=subprocess.Popen(argv,cwd=dest,stdout=out,stderr=err,start_new_session=True);out.close();err.close()
            return dict(id=key,cid=cid,p=p,dest=dest,t=time.monotonic(),peak_pss=0,argv=argv)
        while pending or live:
            while pending and len(live)<n:
                cid=pending.pop(0);c=lookup[cid]
                if charged+sum(lookup[v["cid"]]["reserved"] for v in live)+c["reserved"]>m["caps"]["evaluations"] or time.monotonic()-begin>m["caps"]["wall_seconds"] or cpu>m["caps"]["cpu_seconds"]:
                    row=dict(id=s["id"]+"-"+cid,case_id=cid,disposition="NOT_RUN_RESOURCE",evaluation_count=None,reserved=c["reserved"],wall_seconds=0.)
                    block.append(row);rows.append(row);continue
                live.append(launch(cid))
            peak=max(peak,pss([v["p"].pid for v in live]))
            for v in list(live):
                p=v["p"];v["peak_pss"]=max(v["peak_pss"],pss([p.pid]))
                if p.poll() is None:
                    if time.monotonic()-v["t"]>240 or time.monotonic()-begin>m["caps"]["wall_seconds"]:
                        for pid in sorted(descendants(p.pid),reverse=True):
                            try:os.kill(pid,signal.SIGKILL)
                            except ProcessLookupError:pass
                    continue
                c=lookup[v["cid"]];dest=v["dest"]
                if p.returncode==0 and (dest/"job_result.json").is_file():
                    r=read_json(dest/"job_result.json")
                    need(r["case_sha256"]==digest_obj(c) and r["source_sha256"]==src["code_sha256"] and r["build_sha256"]==b["sha256"],"result identity")
                else:r=dict(disposition="WORKER_FAILED",evaluation_count=None,reason="wrapper process failed",exit_code=p.returncode)
                tfile=dest/"time.txt";tm=tfile.read_text().split()[-5:] if tfile.is_file() else []
                seconds=time.monotonic()-v["t"];cpu_s=None;rss=None;time_wall=None
                if len(tm)==5:
                    time_wall,u,sy,rr,exitcode=map(float,tm);cpu_s=u+sy;rss=int(rr);cpu+=cpu_s
                count=r["evaluation_count"]
                # In a failed/unknown job reserve the whole allowance.
                if count is not None and count>c["reserved"]:
                    r["reported_over_cap"]=count;r["evaluation_count"]=None;r["disposition"]="RESOURCE_EXCEEDED";count=None
                charged+=c["reserved"] if count is None else count
                row=dict(r,id=v["id"],case_id=v["cid"],reserved=c["reserved"],wall_seconds=seconds,measured_process_wall_s=time_wall,
                         cpu_seconds=cpu_s,peak_single_process_rss_kib=rss,sampled_tree_peak_pss_kib=v["peak_pss"],argv=v["argv"],exit_code=p.returncode)
                write_json(dest/"attempt_receipt.json",row);rows.append(row);block.append(row);live.remove(v)
                print("JOB",row["id"],row["disposition"],row["evaluation_count"],round(seconds,3),"RSS",rss,"charged",charged,flush=True)
                write_json(root/"checkpoint.json",dict(rows=rows,schedules=schedules,charged=charged,source=src,matrix_sha256=expected_hash))
            if live:time.sleep(.04)
        elapsed=time.monotonic()-group_start
        schedules.append(dict(id=s["id"],workers=n,wall_seconds=elapsed,sampled_concurrent_tree_peak_pss_kib=peak,
            cpu_seconds=sum(r.get("cpu_seconds") or 0. for r in block),attempts=[r["id"] for r in block]))
        print("GROUP",schedules[-1],flush=True)
    summary=summarize(rows)
    # Actual solver result equivalence, not wall-time or source-only equality.
    by={r["id"]:r for r in rows};eq=[]
    for name in ("radial_F","axial_local"):
        anchor=by["serial0-"+name]
        for sch in ("parallel0","parallel1","serial1"):
            x=by[sch+"-"+name]
            q=equivalent(projection(anchor,lookup[name]),projection(x,lookup[name])) if "result" in anchor and "result" in x else dict(equal=False,differences=["missing physical result"])
            eq.append(dict(case=name,anchor=anchor["id"],other=x["id"],**q))
    st=[x["wall_seconds"] for x in schedules if x["id"].startswith("serial")]
    pt=[x["wall_seconds"] for x in schedules if x["id"].startswith("parallel")]
    accepted=all(r["disposition"]=="REFERENCE_TARGET_MATCHED" for r in rows if r["case_id"] in ("radial_F","axial_local")) and all(x["equal"] for x in eq)
    timing=dict(serial_s=st,parallel_s=pt,serial_median_s=statistics.median(st),parallel_median_s=statistics.median(pt),
        observed_speedup=statistics.median(st)/statistics.median(pt) if accepted else None,all_workload_target_matched=accepted,
        raw_wall_ratio=statistics.median(st)/statistics.median(pt),paired_ratios=[a/b for a,b in zip(st,pt)],
        scope="same two-case workload; includes warm verification, process start and result validation; cold native build excluded; 2 repeats, descriptive only")
    coverage=[]
    for ob in m["obligations"]:
        rr=[r for r in rows if r["case_id"] in ob["case_ids"]]
        coverage.append(dict(**ob,disposition="EXECUTED_SCOPED" if rr and any(not r["disposition"].startswith("NOT_RUN") for r in rr) else "NOT_RUN",attempts=[r["id"] for r in rr],
                    fresh_reference_matches=sum(r["disposition"]=="REFERENCE_TARGET_MATCHED" for r in rr),scope="representative case only, not full obligation or family coverage"))
    failures=[dict(id=r["id"],disposition=r["disposition"],reason=r.get("reason"),expected=r["disposition"] in lookup[r["case_id"]]["expected_disposition"])
              for r in rows if r["disposition"]!="REFERENCE_TARGET_MATCHED" and r["disposition"]!="DIAGNOSTIC_ONLY"]
    checks=dict(AC_G18_01=len(coverage)==32 and len(rows)==sum(len(s["cases"]) for s in m["schedule"]) and all(k in by for k in ("coverage-dipole_COM","coverage-css_junctions","coverage-low_g_probe","coverage-high_p_probe")),
        AC_G18_02=len(eq)==6 and all(x["equal"] for x in eq),
        AC_G18_03=all(r["cpu_seconds"] is not None and r["peak_single_process_rss_kib"] is not None for r in rows if not r["disposition"].startswith("NOT_RUN")) and charged<=200000,
        AC_G18_04=by["coverage-zero_resume"]["disposition"]=="DIAGNOSTIC_ONLY" and len(by["coverage-zero_resume"].get("subattempts",[]))==3 and summary["planned_attempts"]==len(rows))
    report=dict(science=dict(checks=checks,rows=rows,equivalence=eq,summary=summary),
        coverage=dict(obligations=coverage,total=32,fresh=sum(x["disposition"]=="EXECUTED_SCOPED" for x in coverage),not_run=sum(x["disposition"]=="NOT_RUN" for x in coverage)),
        cost=dict(schedules=schedules,timing=timing,cold_build_wall_seconds=build_wall,wall_seconds=time.monotonic()-begin,cpu_seconds=cpu,
                  initial_mem_available_kib=initial_mem,allocation_gib=m["caps"]["allocation_gib"],charged_evaluations=charged,
                  scope="GNU time max RSS per process-family, not summed; sampled concurrent process-tree PSS excludes parent scheduler; unknown work charged reservation"),
        failures=failures,provenance=dict(source=src,environment=env,build=b,matrix_sha256=expected_hash,host=dict(uname=list(os.uname()),cpu_affinity=sorted(os.sched_getaffinity(0)),thread_env={k:os.environ.get(k) for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS")}),
                 distribution="offline installed local wheel; not redistributable or certified"))
    write_json(root/"report.json",report)
    print("FINAL",checks,summary,timing,flush=True)
    need(all(checks.values()),"G18 scoped checks failed")
if __name__=="__main__":
    if len(sys.argv)>1 and sys.argv[1]=="--one":one(*sys.argv[2:])
    else:
        ap=argparse.ArgumentParser();ap.add_argument("--matrix",required=True);ap.add_argument("--sha256",required=True);ap.add_argument("--output",required=True)
        a=ap.parse_args();execute(Path(a.matrix).resolve(),a.output,a.sha256)
