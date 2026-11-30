"""Bounded N04 mode sensitivity. No 40-star campaign, no new root gate."""
import ctypes as ct, math, json, sys, time
from pathlib import Path
from dataclasses import replace
import numpy as np
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"python_frontend/tests/production"))
from test_native_source_state import load,NCS
from compose_eos.stellar_cowling_tov_native import solve_tov_contract,solve_background_native
from compose_eos.stellar_cowling_native import NativeCowlingDVODE
from compose_eos import stellar_cowling_native as native
from compose_eos.stellar_sharp_native import NativeSharpCowlingDVODE
from compose_eos.stellar_cowling import CowlingSettings,C_KM_S
from compose_eos.stellar_background import MEV_FM3_TO_GEOM_KM2
from compose_eos.cowling_operator_contract import center_coefficients,match_diagnostics,profile_kinetic_product
OUT=Path(sys.argv[1])
settings=CowlingSettings(surface_h=1e-4,rtol=1e-9,atol=1e-12,max_step_h=.002)
BR={"f":(2200.,2600.),"p1":(6300.,7100.)}
e,digest=load("smooth")
def make_star(r0=.001,hs=1e-4):
    return solve_tov_contract(e,.54,surface_h=hs,native_samples=4097,rtol=1e-10,atol=1e-12,r0_km=r0)
def solve_modes(star,sett,points=360):
    solver=NativeCowlingDVODE(star,sett,samples=4097)
    modes={k:solver.solve_mode(b,profile_points=points) for k,b in BR.items()}
    rows={}
    for i,(k,m) in enumerate(modes.items()):
        assert m["W_nodes"]==m["V_nodes"]==i
        assert abs(m["matching_residual"])<=1e-5 and m["relative_join_mismatch"]<=1e-5
        K=profile_kinetic_product(star,m["profile"])
        rows[k]={x:m[x] for x in ("frequency_hz","W_nodes","V_nodes","matching_residual","relative_join_mismatch","surface_BC_relative","nfev")}
        rows[k].update(K=K["K_a_geom_km3"],phase_fraction=K["phase_fraction_a"])
    cross=profile_kinetic_product(star,modes["f"]["profile"],modes["p1"]["profile"])
    return dict(M_msun=star.mass_msun,R_km=star.radius_km,h_s=star.surface_h,match_fraction=sett.match_h_fraction,
                points=points,modes=rows,same_mesh_kinetic_abs=cross["normalized_abs"]),solver,modes
def paired_root(star,solver,br,correction):
    # Candidate 2: same fixed background and native radial integration,
    # change only the inner initial vector to the next regular Taylor term.
    # This is an experiment, not a replacement production backend.
    c=star.eos.state_at_enthalpy(star.h_c)
    e0,p0=(c[k]*MEV_FM3_TO_GEOM_KM2 for k in ("epsilon","p"))
    phi_c=.5*math.log1p(-2*star.mass_geom_km/star.radius_km)-star.h_c+star.surface_h
    r0=star.config["r0_km"]; targets=np.array([0.,solver.match_s])
    md=min(solver.surface_s/200,solver.settings.max_step_h/(2*solver.surface_s))
    def func(f):
        _,_,_,outer,_,_=solver._shoot(f)
        y0,y2=center_coefficients(e0,p0,c["cs2_over_c2"],phi_c,f)
        y=np.ascontiguousarray(y0+y2*r0*r0 if correction else y0)
        out=np.zeros((2,2),order="F");st=ct.c_int(-1);n=ct.c_int()
        with native._LOCK:
            solver._setup()
            solver._lib.cowling_native_segment(2*math.pi*f/C_KM_S,2,solver.settings.rtol,solver.settings.atol,
                         md,solver.mf,2,targets,y,out,ct.byref(n),ct.byref(st))
        assert st.value==0
        return match_diagnostics(out[:,-1],outer[:,-1])[0]
    root=brentq(func,*br,xtol=solver.settings.root_xtol_hz,rtol=4*np.finfo(float).eps)
    assert abs(func(root))<=1e-5
    return root
start=time.perf_counter()
rows={}
star=make_star()
baseline,solver,modes=solve_modes(star,settings)
rows["baseline"]=baseline
centers=[]
for r0 in (.01,.003,.001):
    bg=make_star(r0=r0)
    row,sv,mm=solve_modes(bg,settings)
    row["r0_km"]=r0
    row["paired_leading_frequency_hz"]={k:paired_root(bg,sv,b,False) for k,b in BR.items()}
    row["corrected_start_frequency_hz"]={k:paired_root(bg,sv,b,True) for k,b in BR.items()}
    row["correction_delta_hz"]={k:row["corrected_start_frequency_hz"][k]-row["paired_leading_frequency_hz"][k] for k in BR}
    row["root_path_control_delta_hz"]={k:row["paired_leading_frequency_hz"][k]-row["modes"][k]["frequency_hz"] for k in BR}
    centers.append(row)
    print("CENTER",r0,row["correction_delta_hz"],flush=True)
rows["center_radius"]=centers
rows["match_location"]=[]
for frac in (.10,.15,.25):
    x,_,_=solve_modes(star,replace(settings,match_h_fraction=frac))
    rows["match_location"].append(x)
rows["surface_cutoff"]=[]
for hs in (1e-3,1e-4,1e-5):
    x,_,_=solve_modes(make_star(hs=hs),replace(settings,surface_h=hs))
    rows["surface_cutoff"].append(x)
rows["profile_sampling"]=[]
for points in (180,360,720):
    x,_,_=solve_modes(star,settings,points)
    rows["profile_sampling"].append(x)
# Two actual N03 Maxwell backgrounds. K diagnostic separate from W-only gate.
rows["sharp_profiles"]={}
for name,br,law in (("M2",{"f":(1800,1850),"p1":(5100,5150)},"rapid"),
                    ("M3",{"f":(1550,1600),"p1":(3700,3750)},"slow")):
    eos,d=load(name)
    bg=solve_tov_contract(eos,NCS[name],surface_h=3e-8,native_samples=2049)
    sol=NativeSharpCowlingDVODE(bg,replace(settings,surface_h=3e-8),samples=4097,
             coefficient_backend="native_source_cs2",source_restart_relative_jump=.01)
    ms={k:sol.solve_mode(b,conversion=law,profile_points=360,root_backend="fortran_source_exact") for k,b in br.items()}
    pp={}
    for k,m in ms.items():
        pp[k]=dict(frequency_hz=m["frequency_hz"],matching_residual=m["matching_residual"],join=m["relative_join_mismatch"],
                   surface=m["surface_BC_relative"],kinetic=profile_kinetic_product(bg,m["profile"]))
    cross=profile_kinetic_product(bg,ms["f"]["profile"],ms["p1"]["profile"])
    rows["sharp_profiles"][name]=dict(source_sha256=d,conversion=law,modes=pp,kinetic_abs=cross["normalized_abs"])
    print("SHARP_KINETIC",name,cross["normalized_abs"],flush=True)
# B02 test-only acausal limit. Use fixed C,R from benchmark matrix, not the
# full-gravity Kelvin value. Finite cutoff tiny vs hc, not production admission.
class WeakUniform:
    C=1e-5;R=12.
    e=3*C/(4*math.pi*R**2)
    hc=-math.log((3-1/math.sqrt(1-2*C))/2)
    def enthalpy_at_density(self,n):return float(n)
    def state_at_enthalpy(self,h):return dict(p=self.e*math.expm1(h)/MEV_FM3_TO_GEOM_KM2,epsilon=self.e/MEV_FM3_TO_GEOM_KM2,cs2_over_c2=1e100)
eos=WeakUniform();hs=1e-10
bg=solve_background_native(eos,eos.hc,surface_h=hs,source_backend="python_reference",rtol=1e-11,atol=1e-13,native_samples=4097,max_step_h=1e-8)
ref=C_KM_S/(2*math.pi)*math.sqrt(2*bg.mass_geom_km/bg.radius_km**3)
# Small h-step is necessary in weak field, but avoid oversampling excessively.
sol=NativeCowlingDVODE(bg,CowlingSettings(surface_h=hs,rtol=1e-10,atol=1e-13,max_step_h=1e-8),samples=4097)
m=sol.solve_mode((.98*ref,1.02*ref),profile_points=360)
err=abs(m["frequency_hz"]/ref-1)
assert m["W_nodes"]==m["V_nodes"]==0 and err<=1e-3
rows["B02_weak_field"]={"f_hz":m["frequency_hz"],"Newtonian_Cowling_hz":ref,"relative_difference":err,
                        "C":bg.mass_geom_km/bg.radius_km,"surface_h":hs,
                        "scope":"test-only acausal finite-cutoff weak-field; not full-GR Kelvin"}
# Explicit candidate selection: center variations and higher-order changes are
# measurements, not convergence proofs. Preserve default unless robust benefit.
rows["center_decision"]="retain historical leading startup; no independently certified improvement of f/p1 from O(r^2) candidate"
report=dict(schema="ns_cowling.n04.sensitivity.v1",source_sha256=digest,rows=rows,
            wall_seconds=time.perf_counter()-start,scope="bounded diagnostic axes; no integrated error budget or spectrum completeness")
OUT.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
print("N04_SENSITIVITY_COMPLETE",report["wall_seconds"],"B02",rows["B02_weak_field"],flush=True)
