"""N03: independently vary Cowling geometry sampling on a fixed native TOV star.
No mode solves, no new scientific admission threshold.
"""
import json,sys,math,time
from pathlib import Path
import numpy as np
from scipy.integrate import quad
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"python_frontend/tests/production"))
from test_native_source_state import load,NCS
from compose_eos.native_source_state import NativeSourceEOS
from compose_eos.stellar_cowling_tov_native import solve_tov_contract,tov_state_at_enthalpy
from compose_eos.stellar_sharp_native import NativeSharpCowlingDVODE
from compose_eos.stellar_cowling import CowlingSettings
from compose_eos.stellar_background import MEV_FM3_TO_GEOM_KM2,MSUN_GEOM_KM
OUT=Path(sys.argv[1])
rows={}
for name in ("M2","M3"):
    e,digest=load(name);e=NativeSourceEOS(e)
    t=time.perf_counter()
    star=solve_tov_contract(e,NCS[name],surface_h=3e-8,native_samples=2049)
    st=tov_state_at_enthalpy(star,star.surface_h)
    cfg=CowlingSettings(surface_h=star.surface_h,rtol=1e-9,atol=1e-12,max_step_h=.002,root_xtol_hz=1e-5)
    same=(star.mass_geom_km,star.radius_km,star.h_start)
    refinements=[]
    for k in (1025,2049,4097):
        begin=time.perf_counter()
        obj=NativeSharpCowlingDVODE(star,cfg,samples=k,coefficient_backend="native_source_cs2",
                                     source_restart_relative_jump=.01)
        errors=[]
        for phase in obj._phases:
            assert phase["pchip"] is None
            hs=phase["h0"]-(phase["h0"]-phase["h1"])*np.array([.13,.29,.51,.73,.91])
            ss=np.sqrt(star.h_start-hs)
            v=obj._native_phase_profile_values(phase,ss)
            refs=[tov_state_at_enthalpy(star,float(h)) for h in hs]
            expected=np.array([[getattr(x,key) for x in refs] for key in ("r_km","Phi","Lambda","dPhi_dr_km")])
            error=np.abs(v[:4]-expected)
            assert np.all(np.isfinite(error))
            errors.append({"phase_h":[phase["h0"],phase["h1"]],"knots":len(phase["s"]),
                           "r_over_R":float(max(error[0])/star.radius_km),
                           "Phi_abs":float(max(error[1])),
                           "Lambda_abs":float(max(error[2])),
                           "Phi_prime_relative":float(max(error[3]/expected[3]))})
        assert (star.mass_geom_km,star.radius_km,star.h_start)==same
        refinements.append(dict(geometry_samples=k,phases=errors,elapsed_s=time.perf_counter()-begin))
    # Model-shift diagnostic only: fixed R,Phi' in thin shell. Difference
    # in native M across cutoff includes different sampling/integration errors.
    shell=[]
    for lower,upper in ((3e-8,3e-7),(3e-9,3e-8)):
        integ,_=quad(lambda h:e.state_at_enthalpy(h)["epsilon"]*MEV_FM3_TO_GEOM_KM2,
                      lower,upper,epsabs=1e-35,epsrel=1e-10)
        shell.append(dict(h_interval=[lower,upper],estimated_shell_mass_Msun=4*math.pi*star.radius_km**2/st.dPhi_dr_km*integ/MSUN_GEOM_KM,
                          estimated_radius_increment_km=(upper-lower)/st.dPhi_dr_km))
    rows[name]=dict(source_sha256=digest,fixed_tov_samples=2049,M_msun=star.mass_msun,R_km=star.radius_km,
                    geometry_sampling=refinements,thin_shell_diagnostic=shell,
                    elapsed_s=time.perf_counter()-t)
OUT.write_text(json.dumps({"status":"MEASURED_DIAGNOSTIC","scope":"geometry sampling at fixed TOV profile; thin shell first-order estimate, not an error bound","cases":rows},indent=2,allow_nan=False)+"\n")
print("N03_GEOMETRY_REFINEMENT",json.dumps(rows,allow_nan=False))
