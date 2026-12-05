"""N05 bounded transfer and actual one-jump sensitivity; no branch promotion."""
import json,math,time,sys,hashlib,gzip
from pathlib import Path
from dataclasses import asdict,replace
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"python_frontend/tests/production"))
from test_maxwell_interface_contract import oracle,physical,local
from test_native_source_state import load,NCS
from compose_eos.stellar_sharp_native import NativeSharpCowlingDVODE,native_interface_transfer
from compose_eos.stellar_cowling_tov_native import solve_tov_contract
from compose_eos.stellar_cowling import CowlingSettings,C_KM_S
from compose_eos.maxwell_interface_contract import SharpInterface,transfer_condition
from compose_eos.stellar_sharp import transfer_interface
OUT=Path(sys.argv[1])
def write(path,data):
    path.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
def relvec(a,b):
    return float(np.linalg.norm(np.asarray(a)-np.asarray(b),ord=np.inf)/max(np.linalg.norm(b,ord=np.inf),1e-300))
def calc(src,dst,y,k,law):
    v,diag=native_interface_transfer(y,src,dst,k,law)
    ref=oracle(src,dst,y,k,law)
    back,_=native_interface_transfer(v,dst,src,k,law)
    a=physical(src,y,k);b=physical(dst,v,k)
    which=1 if law=="slow" else 2
    return dict(expected=ref.tolist(),actual=v.tolist(),back=back.tolist(),
        native_vs_70digit=relvec(v,ref),native_vs_python=relvec(v,transfer_interface(y,src,dst,k,law)),
        inverse_error=relvec(back,y),traction_error=abs(a[0]-b[0])/max(abs(a[0]),abs(b[0]),1e-300),
        kinematic_error=abs(a[which]-b[which])/max(abs(a[which]),abs(b[which]),1e-300),
        **transfer_condition(src,dst,k,law))
rng=np.random.default_rng(5205)
results=[]
# Finite manufactured local geometry, including near-center r with g~r,
# and small H near surface, not whole-star models.
fixtures=[("regular",local(e=3.),local(e=5.)),
          ("near_center",local(r=1e-4,B=2e-7,e=3.),local(r=1e-4,B=2e-7,e=5.)),
          ("near_surface",local(r=15.,B=.015,p=1e-11,e=3e-8),local(r=15.,B=.015,p=1e-11,e=5e-8))]
for name,a,b in fixtures:
 for direction,src,dst in (("low_to_high",a,b),("high_to_low",b,a)):
  for law in ("slow","rapid"):
   for k in (.015,.04,.12):
    for y in ([.8,-.43],[-1.,.2],*[rng.uniform(-2,2,2) for _ in range(7)]):
     z=calc(src,dst,y,k,law)
     assert max(z[x] for x in ("native_vs_70digit","native_vs_python","inverse_error","traction_error","kinematic_error"))<=1e-11,z
     results.append(dict(fixture=name,direction=direction,law=law,k_per_km=k,input=list(y),**z))
cond=[]
for law in ("slow","rapid"):
 for k in (.04,.004,.0004,.00004,4e-7,4e-9):
  a,b=fixtures[0][1:];c=transfer_condition(a,b,k,law)
  try:
   z=calc(a,b,[.8,-.43],k,law)
   cond.append(dict(law=law,k_per_km=k,status="MEASURED_NOT_QUALIFIED_IF_ILL_CONDITIONED",**z))
  except (ValueError,RuntimeError,OverflowError) as exc:
   cond.append(dict(law=law,k_per_km=k,status="NUMERICAL_FAILURE",reason=str(exc),**c))
zero=[]
for law in ("slow","rapid"):
 for gap in (0.,1e-2,1e-4,1e-6,1e-8):
  a=local(e=3.);b=local(e=3.*(1+gap));y=[.8,-.43]
  z=calc(a,b,y,.04,law)
  zero.append(dict(law=law,relative_energy_jump=gap,identity_error=relvec(z["actual"],y),**z))
write(OUT/"transfer_checks.json",dict(schema="ns_cowling.n05.transfer.v1",status="PASS_SCOPED",seed=5205,
    tested=len(results),maxima={k:max(x[k] for x in results) for k in ("native_vs_70digit","native_vs_python","inverse_error","traction_error","kinematic_error","condition_inf")},
    well_conditioned=results,zero_jump=zero,low_frequency=cond,
    note="condition of scaled 2x2 transfer, not frequency root error; q and both physical laws unchanged"))

BASE=CowlingSettings(surface_h=3e-8,rtol=1e-9,atol=1e-12,max_step_h=.002)
BR={"M2":{"f":(1800.,1850.),"p1":(5100.,5150.)},
    "M3":{"f":(1550.,1600.),"p1":(3700.,3750.)}}
def star_for(e,name,**kw):
    defaults=dict(surface_h=3e-8,native_samples=2049,rtol=3e-10,atol=3e-11,max_step_h=.004)
    defaults.update(kw)
    return solve_tov_contract(e,NCS[name],**defaults)
def solve_modes(star,name,law,*,samples=4097,settings=BASE):
    s=NativeSharpCowlingDVODE(star,settings,samples=samples,coefficient_backend="native_source_cs2",
        source_restart_relative_jump=.01)
    event=SharpInterface.from_background(star,conversion=law)
    hi,lo=s._phases
    assert hi["h1"]==lo["h0"]==event.h and hi["s"][-1]==lo["s"][0]
    assert hi["vals"][4,-1]==event.high["cs2_over_c2"] and lo["vals"][4,0]==event.low["cs2_over_c2"]
    out=dict(M_msun=star.mass_msun,R_km=star.radius_km,interface_r_km=event.r_km,
        h_t=event.h,source_coefficient_sha256=event.coefficient_sha256,controls=dict(tov=star.config,mode=asdict(settings),geometry_samples=samples),
        phases=[dict(side=side,h_interval=[p["h0"],p["h1"]],samples=len(p["s"]),
                     source_derivative_restarts=p["source_restart_s"].tolist()) for side,p in zip(("high","low"),s._phases)],modes={})
    for label,br in BR[name].items():
        try:
            m=s.solve_mode(br,conversion=law,profile_points=360,root_backend="fortran_source_exact")
            j=m["interface_junctions"][0]
            k=2*math.pi*m["frequency_hz"]/C_KM_S
            d1=physical(event.low,j["before"],k);d2=physical(event.high,j["after"],k)
            i=1 if law=="slow" else 2
            err=[abs(d1[t]-d2[t])/max(abs(d1[t]),abs(d2[t]),1e-300) for t in (0,i)]
            # Relative to the actual physical traction/isobar, not the
            # transfer implementation itself. Existing root/transfer gates.
            assert max(err)<=1e-9
            assert m["root_fortran_restart_count"]==s.source_restart_count
            assert m["source_callback_rhs_calls"]==0
            assert abs(m["matching_residual"])<=1e-5 and m["relative_join_mismatch"]<=1e-5
            nodes=[m["W_nodes_per_phase"],m["V_nodes_per_phase"]]
            status="LOCAL_NODE_LABEL" if nodes==[int(label=="p1")]*2 else "UNRESOLVED_IDENTITY"
            out["modes"][label]=dict(status=status,frequency_hz=m["frequency_hz"],nodes=nodes,
                matching=m["matching_residual"],join=m["relative_join_mismatch"],physical_relative=err,
                transfer=transfer_condition(event.low,event.high,k,law),native_restarts=m["root_fortran_restart_count"],
                interface_junction=j,source_callback_rhs_calls=0,nfev=m["nfev"])
        except (ValueError,RuntimeError) as exc:
            out["modes"][label]=dict(status="UNRESOLVED_NUMERICAL",frequency_hz=None,reason=str(exc))
    return out
rows={}
for name,law in (("M2","rapid"),("M3","slow")):
    e,digest=load(name)
    star=star_for(e,name)
    base=solve_modes(star,name,law)
    assert all(x["status"]=="LOCAL_NODE_LABEL" for x in base["modes"].values())
    axes={"geometry_samples":[],"tov_rtol":[],"mode_rtol":[]}
    for v in (2049,4097,8193):
        axes["geometry_samples"].append(dict(control=v,result=solve_modes(star,name,law,samples=v)))
    for v in (1e-9,3e-10,1e-10):
        bg=star_for(e,name,rtol=v,atol=v*.1)
        axes["tov_rtol"].append(dict(control=v,result=solve_modes(bg,name,law)))
    for v in (3e-9,1e-9,3e-10):
        axes["mode_rtol"].append(dict(control=v,result=solve_modes(star,name,law,settings=replace(BASE,rtol=v,atol=v*.001))))
    # Both ideal laws on the SAME background; no continuation across
    # different laws and no assigning f/p1 merely by root order.
    alt="slow" if law=="rapid" else "rapid"
    s=NativeSharpCowlingDVODE(star,BASE,samples=4097,coefficient_backend="native_source_cs2")
    brackets,scan=s.scan_source_brackets_native(np.arange(500.,6001.,50.),conversion=alt)
    candidates=[]
    for br in brackets:
        try:
            m=s.solve_mode(br,conversion=alt,profile_points=360,root_backend="fortran_source_exact")
            candidates.append(dict(bracket=br,status="LOCAL_ROOT",frequency_hz=m["frequency_hz"],
                nodes=[m["W_nodes_per_phase"],m["V_nodes_per_phase"]],join=m["relative_join_mismatch"],
                residual=m["matching_residual"],junctions=m["interface_junctions"]))
        except (ValueError,RuntimeError) as exc:
            candidates.append(dict(bracket=br,status="UNRESOLVED",frequency_hz=None,reason=str(exc)))
    rows[name]=dict(source_contract_sha256=digest,law=law,baseline=base,axes=axes,
        counterfactual=dict(conversion=alt,scan=scan,candidates=candidates,
                           note="different physical conversion model; local roots only, no historical branch relabel"))
    print(name,"BASE",[(k,v["frequency_hz"]) for k,v in base["modes"].items()],"ALT",[(x["frequency_hz"],x.get("nodes")) for x in candidates],flush=True)
write(OUT/"interface_sensitivity.json",dict(schema="ns_cowling.n05.sensitivity.v1",scope="finite one-axis experiments; no integrated error bound",cases=rows))
