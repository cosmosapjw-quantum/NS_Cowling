"""One bounded downstream-facing comparator, not part of the oracle.

Separate native path using analytic EOS fixtures in SI. Match central
state, finite cutoff and time convention before numerical comparison.
The reference is frozen before this program runs; never use a native
frequency as an oracle target. This is not N09's integrated error budget.
"""
import json,hashlib,sys,math,time
from pathlib import Path
import numpy as np
from compose_eos.stellar_background import MEV_FM3_TO_PA
from compose_eos.stellar_cowling_tov_native import solve_background_native
from compose_eos.stellar_cowling_native import NativeCowlingDVODE
from compose_eos.stellar_cowling import CowlingSettings
from compose_eos.root_conditioning import search_smooth_window
C=299792458.
G=6.67430e-11
OUT=Path(sys.argv[1]);rpath=OUT/"independent_results.json"
r=json.loads(rpath.read_text())
class EnergyPolytrope:
    def enthalpy_at_density(self,h):return float(h)
    def state_at_enthalpy(self,h):
        # e=epsilon/epsilon_scale, h=2 ln(1+e)
        e=1e35*math.expm1(h/2)
        p=e*e/1e35
        return dict(p=p/MEV_FM3_TO_PA,epsilon=e/MEV_FM3_TO_PA,cs2_over_c2=2*e/1e35)
class RestMassPolytrope:
    def enthalpy_at_density(self,h):return float(h)
    def state_at_enthalpy(self,h):
        rho=C*C/.02*math.expm1(h);p=.01*rho*rho
        return dict(p=p/MEV_FM3_TO_PA,epsilon=(rho*C*C+p)/MEV_FM3_TO_PA,cs2_over_c2=2*p/(rho*C*C+2*p))
def scan(key,ref,control):
    e=EnergyPolytrope() if key.startswith(("B03","B04")) else RestMassPolytrope()
    hc=ref["hc"];hs=ref["surface_h"]
    n=control["samples"];r0=control["r0_km"];tol=control["tol"]
    b=solve_background_native(e,hc,r0_km=r0,surface_h=hs,native_samples=n,rtol=tol,atol=tol*.01,
           max_step_h=.001,source_backend="python_reference")
    st=CowlingSettings(surface_h=hs,rtol=tol,atol=tol*.001,max_step_h=.001,root_xtol_hz=1e-6)
    s=NativeCowlingDVODE(b,st,samples=n)
    hz=C/1000/(2*math.pi)*math.sqrt(b.mass_geom_km/b.radius_km**3)
    win=(.2*hz,8*hz)
    step=np.nextafter((win[1]-win[0])/128,np.inf)
    cov=search_smooth_window(s,win,frequency_unit="Hz",initial_step_hz=step,refinement_levels=0,max_points=2048)
    candidates=[]
    for q in cov["candidates"]:
        x=dict(q)
        if q["status"]=="LOCAL_ROOT_DIAGNOSTIC_ADMITTED":
            try:
                m=s.solve_mode(q["bracket_hz"],profile_points=360)
                x.update(native_profile_nodes=[m["W_nodes"],m["V_nodes"]],frequency_hz=m["frequency_hz"],
                    profile=m["profile"],physical_matching=m["matching_residual"],physical_join=m["relative_join_mismatch"],
                    surface_BC=m["surface_BC_relative"])
            except (ValueError,RuntimeError) as exc:
                x.update(status="PROFILE_UNRESOLVED",reason=str(exc),frequency_hz=None)
        candidates.append(x)
    labels={}
    for label,k in (("f",0),("p1",1)):
        matches=[x for x in candidates if x.get("native_profile_nodes")==[k,k] and x["status"]=="LOCAL_ROOT_DIAGNOSTIC_ADMITTED"]
        if len(matches)==1:labels[label]=matches[0]["frequency_hz"]
        else:labels[label]=None
    return dict(control=control,R_km=b.radius_km,M_geom_km=b.mass_geom_km,C=b.mass_geom_km/b.radius_km,
        labels=labels,coverage=cov,candidates=candidates,EOS="analytic fixture Python reference callback, native TOV and native shooting; not source-exact table")
cases={}
for key in ("B03_cut","B04_cut","B05","B06"):
    ref=r["cases"][key];b=ref["reference"]["background"];f=[x["frequency_hz"] for x in ref["reference"]["modes"][:2]]
    controls=[dict(samples=4097,r0_km=.001,tol=1e-9),dict(samples=8193,r0_km=.0003,tol=2e-10)]
    rows=[scan(key,b,c) for c in controls]
    comparison={}
    for i,label in enumerate(("f","p1")):
        a,z=[x["labels"][label] for x in rows]
        if a is None or z is None:
            comparison[label]=dict(status="UNRESOLVED_NATIVE_LOCAL_LABEL",reference_frequency_hz=f[i],production_hz=z)
            continue
        u=abs(a-z);du=ref["sampled_reference_sensitivity_hz"][i]
        diff=abs(z-f[i]);target=max(.3,3e-4*abs(f[i]))
        comparison[label]=dict(status="PASS_SAMPLED" if diff+u+du<=target else "UNRESOLVED_COMPARISON_TARGET",
            reference_frequency_hz=f[i],production_hz=z,abs_difference_hz=diff,
            reference_sampled_sensitivity_hz=du,native_two_control_shift_hz=u,
            comparison_sum_hz=diff+u+du,target_hz=target,
            note="observed two-control variation, not integrated production uncertainty")
    cases[key]=dict(reference_background=b,native=rows,comparison=comparison,source_model="matched finite cutoff")
    print("COMPARATOR",key,comparison,flush=True)
(OUT/"native_comparison.json").write_text(json.dumps(dict(schema="ns_cowling.n08.native_comparison.v1",cases=cases,
     oracle_sha256=hashlib.sha256(rpath.read_bytes()).hexdigest(),scope="bounded sample, not N09 integrated certification"),indent=2,allow_nan=False)+"\n")
