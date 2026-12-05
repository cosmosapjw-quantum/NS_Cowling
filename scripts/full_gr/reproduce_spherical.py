#!/usr/bin/env python3
"""One bounded G19 replay from an immutable extracted offline packet."""
import argparse,copy,json,math,os,resource,sys,time,traceback
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from release_claims import check_packet,check_sources,sha,read,write,need
from compose_modes.provenance import runtime_identity,environment_identity,ensure_build
from compose_modes.run import run_request,resume_run,inspect_run
from compose_modes.api import plain
from compose_modes.campaign import score_frequency
from compose_modes.operators import C_KM
from compose_cowling._run_io import digest_obj
import numpy as np

def score(c,ref,r):
    if r["execution"]["status"]!="COMPLETED" or len(r["modes"])!=1:return dict(status="MISSING_ROOT")
    m=r["modes"][0];bg=r["provenance"]["background"];rr=ref["background"]
    model=digest_obj(dict(background={k:v for k,v in c["background"].items() if k not in ("rtol","max_step_h")},perturbation=c["perturbation"]))
    rel=max(abs(bg[k]/rr[k]-1) for k in ("radius_km","mass_geom_km"))
    if bg["model"]["identity"]!=rr["eos_identity"] or bg["surface_h"]!=rr["surface_h"] or not bg["surface"]["vacuum_matched"] or rel>1e-6:model="MISMATCH"
    if rr["central_h"] is not None and abs(bg["central_h"]-rr["central_h"])>1e-12:model="MISMATCH"
    x=score_frequency(m["omega"],ref,model);x["background_relative"]=rel
    if m["sector"]=="radial":
        lam=m["evidence"]["omega2"];u=m["evidence"]["omega2_uncertainty"]
        rate=math.sqrt(abs(lam));error=max(math.sqrt(abs(lam)+u)-rate,rate-math.sqrt(max(0.,abs(lam)-u)))
        x["radial_phase_FE_screen_rad_s"]=error
        if error>ref["real_target" if lam>0 else "imag_target"]:x["status"]="TARGET_MISSED"
    return x

def direct(d,b,packet):
    from compose_modes.background import BackgroundEOS,NativeKernel,solve_background
    from compose_modes.material import MaterialModel
    from compose_modes.radial import KRPolytrope,RadialProblem,NativeRadialKernel
    from compose_modes.dipole import DipoleProblem,NativeDipoleKernel
    from compose_modes.interfaces import InterfaceLaw,LayeredRadial,LayeredPolar,NativeJunctionKernel
    from compose_modes.polar import NativePolarKernel
    from compose_modes.axial import NativeAxialKernel
    from compose_modes.exterior import NativeExteriorKernel,line_distance
    from compose_modes.lowfreq import AllVPolarMatching,NativeLowFrequencyKernel
    from compose_modes.spectrum import NativeMatchingKernel
    from compose_modes.contours import SpectralWindow
    t=time.monotonic();cap=d["budget"];n=0;extra=0;ops=[];data={};lib=b["path"]
    def used():return n+extra+sum(f() for f in ops)
    def remaining():return max(1,cap-used())
    def guard():need(used()<=cap,"RESOURCE_LIMIT diagnostic")
    def record(status):
        guard()
        return dict(id=d["id"],status=status,evaluations=used(),reserved=cap,seconds=time.monotonic()-t,
                    scope="explicit installed lower-level solver, not public adapter",data=plain(data))
    try:
        q=d["request"];bb=q["background"];h=bb.get("central_h")
        if bb["kind"]=="analytic":
            eos=BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=bb["quartic_mev"],susceptibility_mev=bb["susceptibility_mev"]),completion="declared_analytic_to_zero")
        elif bb["kind"]=="css":
            eos=BackgroundEOS.piecewise_css(surface_energy=bb["surface_energy"],surface_density=bb["surface_density"],transition_h=bb["transition_h"],energy_jumps=bb["energy_jumps"],sound_speeds=bb["sound_speeds"],h_max=bb["h_max"])
        else:
            eos=KRPolytrope(bb["K_km2"],bb["index"]);h=eos.central_h_from_density(bb["rho_c_1e15"])
        bg=solve_background(eos,central_h=h,max_step_h=bb.get("max_step_h",.01),rtol=bb.get("rtol",1e-10),native_kernel=NativeKernel(lib),max_evaluations=remaining())
        n=bg.nfev;data["background"]=bg.summary();guard()
        if d["kind"]=="dipole":
            import compose_modes.dipole as mod
            orig=mod.solve_ivp;counter=[0]
            def ivp(fun,*a,**kw):
                def rhs(h,y):
                    counter[0]+=1;need(n+counter[0]<=cap,"RESOURCE_LIMIT including gauge transport")
                    return fun(h,y)
                return orig(rhs,*a,**kw)
            mod.solve_ivp=ivp
            try:
                o=DipoleProblem(bg,"equilibrated",native=NativeDipoleKernel(lib))
                v=o.solve(q["bracket_khz"],profile_points=5,center_fraction=.002,surface_fraction=1e-5,rtol=1e-8,max_evaluations=remaining())
            finally:
                mod.solve_ivp=orig;extra+=counter[0]
            ref=d["reference"];rr=ref["background"]
            delta=abs(v.omega-ref["real"]);geom=max(abs(bg.radius_km/rr["radius_km"]-1),abs(bg.mass_geom_km/rr["mass_geom_km"]-1))
            ok=geom<1e-6 and bg.eos.identity==rr["eos_identity"] and bg.central_h==rr["central_h"] and delta<=max(ref["real_target"],ref["real_ref_error"]) and v.gauge_rank==1 and v.news_flux==v.gw_damping_rate==0 and v.match_residual<1e-6
            data.update(mode=plain(v),reference_error_rad_s=delta,target_rad_s=ref["real_target"],background_relative=geom,gauge_inclusive_evals=counter[0],reference_match=bool(ok))
            return record("REFERENCE_MATCH_LOWER_LEVEL" if ok else "NUMERICALLY_UNRESOLVED")
        if d["kind"]=="css":
            ref=d["reference"];br=ref["background"];geom=max(abs(bg.radius_km/br["radius_km"]-1),abs(bg.mass_geom_km/br["mass_geom_km"]-1))
            need(geom<1e-6 and bg.eos.identity==ref["model"]["identity"] and bg.central_h==br["central_h"] and len(bg.crossings)==2 and bg.vacuum_matched,"CSS model identity")
            data["background_relative"]=geom;data["radial"]=[];data["polar"]=[];jn=NativeJunctionKernel(lib)
            for rr in ref["laws"]:
                laws=[InterfaceLaw.from_background(bg,i,rr["law"]) for i in range(2)]
                o=LayeredRadial(bg,"equilibrated",laws,native_junction=jn);limit=remaining();ops.append(lambda o=o:o.evaluations)
                controls=dict(center_fraction=.002,rtol=2e-8,step=.035,budget=limit);seed=rr["seed"];hh=1e-5
                a=o.block(seed,**controls);c=o.block(seed+hh,**controls)
                slope=(c["determinant"]-a["determinant"])/hh
                need(slope!=0,"zero radial determinant derivative")
                lam=seed-a["determinant"]/slope
                z=o.block(lam,**controls);tr=o.transfer(lam,**controls);guard()
                f=math.sqrt(lam)*C_KM/bg.radius_km/(2*math.pi)
                j=max(max(v["relative"],v["moving_mass_relative"],v["moving_pressure_relative"]) for v in z["interfaces"])
                ok=abs(f-rr["frequency_hz"])<=rr["target_hz"] and z["relative_singular_value"]<1e-7 and abs(tr["determinant"])<1e-5 and j<1e-8
                data["radial"].append(dict(law=rr["law"],lambda_value=lam,frequency_hz=f,error_hz=abs(f-rr["frequency_hz"]),target_hz=rr["target_hz"],local_correction=-z["determinant"]/slope,block=plain(z),transfer=plain(tr),max_interface_residual=j,reference_match=bool(ok),scope="seeded local signed radial root, no full independent error budget"))
                o=LayeredPolar(bg,"equilibrated",2,native=NativePolarKernel(lib),junction_native=jn)
                limit=remaining();ops.append(lambda o=o:o.operator_evaluations)
                om=complex(*q["omega"])
                z=o.solve_layered(om,laws,max_evaluations=limit)
                old=read(packet/"artifacts/full_gr/G09/finite_audit.json")["polar"]["two_"+rr["law"]]
                old_master=np.array([complex(*x) for x in old["master"]]);distance=line_distance(old_master,z["master"])
                j=max(max(v["geometry_relative"],v["fluid_relative"],v["flux_relative"]) for v in z["interfaces"])
                ok=max(j,z["match_relative"],z["surface"]["geometry_relative"],distance)<1e-8
                data["polar"].append(dict(law=rr["law"],result=plain(z),master_line_distance=distance,max_interface_residual=j,reference_match=bool(ok),scope="fixed-frequency interior, not outgoing eigenvalue"));guard()
            return record("REFERENCE_MATCH_LOWER_LEVEL" if all(v["reference_match"] for v in data["radial"]+data["polar"]) else "NUMERICALLY_UNRESOLVED")
        if d["kind"]=="fixed_probe":
            k=complex(*q["k"]);v=q["controls"];p=q["perturbation"]
            win=SpectralWindow(k,v["window"]["radius"],ell=2,parity="polar")
            o=AllVPolarMatching(bg,win,closure=p["closure"],polar_native=NativePolarKernel(lib),low_native=NativeLowFrequencyKernel(lib),
                axial_native=NativeAxialKernel(lib),exterior_native=NativeExteriorKernel(lib),matching_native=NativeMatchingKernel(lib),
                method="compactified_collocation",center=v["center"],surface=v["surface"],rtol=v["rtol"],step=v["step"],mesh=v["mesh"],angle=v["theta"],
                collocation_points=v["collocation_points"],collocation_scale=v["collocation_scale"],max_operator=remaining())
            ops.append(o._used);z=o.residual(k);guard()
            data.update(k=plain(k),residual=plain(z),controls=plain(o.controls),integrated_accuracy=d["reference"],amplitude_time_s=None)
            return record("DIAGNOSTIC_ONLY")
        if d["kind"]=="radial_FE":
            o=RadialProblem(bg,"equilibrated",native_kernel=NativeRadialKernel(lib));N=q["mesh"];extra+=4*N;guard()
            l,nodes,res=o.matrix(N,q["n"]);f=math.sqrt(l[q["n"]]*o.scale)/(2*math.pi);rr=d["reference"];err=abs(f-rr["reference_hz"])
            data.update(frequency_hz=f,error_hz=err,target_hz=rr["target_hz"],nodes=nodes,residuals=res,signed_lambda=l)
            return record("TARGET_MISSED" if err>rr["target_hz"] else "REFERENCE_TARGET_MATCHED")
        raise ValueError("unknown diagnostic")
    except Exception as e:
        return dict(id=d["id"],status="NUMERICALLY_UNRESOLVED",reason=str(e),trace=traceback.format_exc(),evaluations=None,reserved=cap,
                    reported_counter=used(),seconds=time.monotonic()-t,data=plain(data),scope="explicit failure preserved; charged reservation")

def main(packet,root):
    packet=Path(packet).resolve();root=Path(root).resolve();need(not root.is_relative_to(packet),"results outside immutable packet")
    resource.setrlimit(resource.RLIMIT_AS,(2**31,2**31));t=time.monotonic()
    pm=check_packet(packet);m=read(packet/"specs/full_gr/spherical_release_matrix.json");check_sources(packet,m["references"])
    need(sha(packet/"specs/full_gr/spherical_release_matrix.json")==pm["matrix_sha256"],"matrix identity")
    src=runtime_identity();old=read(packet/"source_identity.json");need(src=={k:old[k] for k in src},"installed runtime source identity")
    need(Path(__import__("compose_modes").__file__).is_relative_to(Path(sys.prefix)),"installed module")
    need(all(os.environ.get(k)=="1" for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS")),"one thread controls")
    root.mkdir(exist_ok=False,parents=True);need(m["caps"]["reservation"]<=200000,"frozen reservation")
    q=run_request(m["public"],root/"public")
    need(inspect_run(root/"public")==q,"public batch readback")
    rows={x["case_id"]:x["result"] for x in q["results"]};by={x["case_id"]:x for x in m["public"]["cases"]}
    scores={k:score(by[k],ref,rows[k]) for k,ref in m["targets"].items()}
    write(root/"public_scores.json",scores)
    for k,r in rows.items():print("PUBLIC",k,r["execution"],scores.get(k),flush=True)
    native=ensure_build(root/"public/native")
    z=m["restart"];d=root/"restart";a=run_request(dict(schema=m["public"]["schema"],cases=[z["initial"]]),d)
    b=resume_run(d);c=run_request(dict(schema=m["public"]["schema"],cases=[z["changed"]]),d)
    first,again,changed=[v["results"][0] for v in (a,b,c)]
    restart_ok=a["counts"]["executed"]==1 and b["counts"]["reused"]==1 and b["counts"]["reported_operator_evaluations"]==0 and first["result"]==again["result"] and c["counts"]["executed"]==1 and changed["attempt"]!=first["attempt"] and changed["result"]["provenance"]["background"]["identity"]!=first["result"]["provenance"]["background"]["identity"] and inspect_run(d)==c
    restart=dict(initial=a,resume=b,changed=c,verified=restart_ok)
    write(root/"restart_receipt.json",restart);print("RESTART",restart_ok,a["counts"],b["counts"],c["counts"],flush=True)
    ds=[]
    for d in m["diagnostics"]:
        r=direct(d,native,packet);ds.append(r);write(root/(d["id"]+".json"),r)
        print("DIAGNOSTIC",r["id"],r["status"],r["evaluations"],r.get("reason"),flush=True)
    known=q["counts"]["reported_operator_evaluations"]+a["counts"]["reported_operator_evaluations"]+c["counts"]["reported_operator_evaluations"]+sum(r["evaluations"] or 0 for r in ds)
    charged=known+sum(by[k]["accuracy"]["operator_budget"] for k,r in rows.items() if r["execution"]["evaluations"] is None)+sum(r["reserved"] for r in ds if r["evaluations"] is None)
    for v in (a,c):
        if v["counts"]["unknown_evaluation_cases"]:charged+=z["initial"]["accuracy"]["operator_budget"]
    need(charged<=200000 and time.monotonic()-t<=m["caps"]["wall_seconds"],"campaign cap")
    # Verify all native public results used actual build bytes (including restart).
    for r in list(rows.values())+[first["result"],changed["result"]]:
        if r["execution"]["status"]=="COMPLETED":need(r["provenance"]["build"]["sha256"]==native["sha256"],"native build discrepancy")
    report=dict(schema="ns_cowling.full_gr.G19.reproduction.v1",packet_manifest_sha256=sha(packet/"payload_manifest.json"),
        matrix_sha256=pm["matrix_sha256"],source=src,environment=environment_identity(),build=native,
        public=q,public_scores=scores,restart=restart,diagnostics=ds,
        usage=dict(known_evaluations=known,charged_evaluations=charged,reservation=m["caps"]["reservation"],seconds=time.monotonic()-t,worker_limit_gib=2,scope="fresh campaign; diagnostic failure work charged reservation; pilot and regression separate"),
        scope="fixed installed local replay; lower-level routes not public adapter; numerical accuracy separate")
    write(root/"reproduction.json",report);print("FINAL",report["usage"],flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--packet",required=True);p.add_argument("--output",required=True);a=p.parse_args();main(a.packet,a.output)
