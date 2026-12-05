"""Execute fixed N08 analytic reference suite, no production imports."""
import hashlib,json,math,platform,sys,time,gzip
from pathlib import Path
import numpy as np
import scipy,mpmath
from independent_cowling import *
ROOT=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def write(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
fixture=read(ROOT/"analytic_fixtures.json");table=read(ROOT/"yoshida_kojima_1997.json")
F={c["id"]:c for c in fixture["cases"]}
assert set(F)=={"B01","B02","LE1","B03","B04","B05","B06"}
assert fixture["constants"]=={"c_m_s":C_SI,"G_m3_kg_s2":G_SI,"nominal_solar_GM_m3_s2":GM_SUN}
assert table["rounding_half_unit"]==.005 and table["sanity_abs_tol"]==.01
TIGHT=dict(rtol=2e-13,atol=2e-15,max_step=.005,r0=3e-6)
BASE=dict(rtol=2e-11,atol=2e-13,max_step=.01,r0=1e-5)
NOMINAL=2048
payload={};results={}
def trim(z,key):
    for i,m in enumerate(z["modes"]):
        p=m.pop("profile");payload[key+":"+str(i)]=p
        m["profile_key"]=key+":"+str(i)
    return z
def extract(z):return np.array([m["frequency_hz"] for m in z["modes"][:2]])
def rel(x,y):return abs(x/y-1)
# B01 exact background, also finite-cutoff matching normalization.
uniform=[]
for hs in (F["B01"]["surface_h"],fixture["finite_cutoff_comparators"]["hcut"]):
    C0=F["B01"]["C"];e,h=constant_eos(C0,F["B01"]["R_km"]);b=radial_background(e,h,hcut=hs,**TIGHT)
    r,m=exact_uniform(C0,hs)
    rr=np.linspace(.05,1,101)*b.R;a=b.state(rr)
    u=np.sqrt(1-2*C0*rr*rr);s=math.sqrt(1-2*C0)
    p=e.constant_e*(u-s)/(3*s-u)
    shift=.5*math.log1p(-2*b.M/b.R)+hs-.5*math.log1p(-2*C0)
    pp=np.log((3*s-u)/2)+shift
    err=dict(R_rel=rel(b.R,r),M_rel=rel(b.M,m),pressure_over_eps_max=float(np.max(abs(a["p"]-p))/e.constant_e),
             lapse_max_abs=float(np.max(abs(a["Phi"]-pp))),mass_profile_over_M_max=float(np.max(abs(a["m"]-C0*rr**3))/b.M))
    assert max(err.values())<1e-9
    uniform.append(dict(background=b.summary(),analytic_R_km=r*e.length_km,analytic_M_geom_km=m*e.length_km,errors=err))
results["B01"]=dict(status="PASS_ANALYTIC",rows=uniform)
# Newtonian Lane-Emden numerical vs exact; relativistic sequence is only a limit.
a=newtonian_n1(F["LE1"]["rho_c_kg_m3"],F["LE1"]["K_SI"]);b=integrate_newtonian_n1(F["LE1"]["rho_c_kg_m3"],F["LE1"]["K_SI"])
assert max(rel(b[k],a[k]) for k in ("R_m","M_kg"))<1e-10
seq=[]
for sig in (1e-3,1e-4,1e-5):
    rho=sig*C_SI**2/.01;le=newtonian_n1(rho);z=radial_background(rest_mass_eos(),math.log1p(2*sig),**TIGHT)
    seq.append(dict(sigma=sig,background=z.summary(),R_rel_to_LE=rel(z.R*z.eos.length_km*1000,le["R_m"]),
         M_rel_to_LE=rel(z.M*z.eos.length_km*1000*C_SI**2/G_SI,le["M_kg"])))
assert seq[-1]["R_rel_to_LE"]<seq[0]["R_rel_to_LE"] and seq[-1]["M_rel_to_LE"]<seq[0]["M_rel_to_LE"]
results["LE1"]=dict(status="PASS_ANALYTIC",analytic=a,numerical=b,limit_sequence=seq)
# Incompressible Cowling: rank-one surface inertia. In GR at finite C
# the limiting Newtonian frequency is not exact; quantify that difference.
rows=[]
for C in (1e-3,1e-4,F["B02"]["C"]):
    e,h=constant_eos(C,F["B02"]["R_km"]);b=radial_background(e,h,**TIGHT)
    z=spectrum(b,512);f0=newtonian_cowling_f(b.M*e.length_km,b.R*e.length_km)
    q=z["modes"][0];delta=rel(q["frequency_hz"],f0)
    rows.append(dict(C=C,analytic_newtonian_hz=f0,relative_difference=delta,result=trim(z,"uniform:"+str(C))))
assert rows[-1]["relative_difference"]<F["B02"]["finite_C_limit_tolerance"] and rows[-1]["relative_difference"]<rows[0]["relative_difference"]
results["B02"]=dict(status="PASS_LIMIT",rows=rows,scope="finite-C GR Cowling vs exact Newtonian limit; not full GR Kelvin")
print("ANALYTIC",uniform[-1]["errors"],"LE",b if False else seq[-1]["M_rel_to_LE"],"B02",rows[-1]["relative_difference"],flush=True)

def reference_case(key,e,hc,hs,*,C=None,publication=None):
    t=time.perf_counter()
    if C is not None:
        tight=compactness_background(e,C,hcut=hs,**TIGHT)
        nominal=compactness_background(e,C,hcut=hs,**BASE)
    else:
        tight=radial_background(e,hc,hcut=hs,**TIGHT)
        nominal=radial_background(e,hc,hcut=hs,**BASE)
    # Reference accepted finest candidate, no extrapolation assumed.
    finest=spectrum(tight,NOMINAL,gauss=8)
    f=extract(finest)
    rows=[dict(axis="baseline",control=dict(N=NOMINAL,gauss=8,**TIGHT),result=trim(finest,key+":fine"))]
    experiments=[
        ("mesh",dict(N=512,gauss=8),tight),("mesh",dict(N=1024,gauss=8),tight),
        ("gauss",dict(N=NOMINAL,gauss=4),tight),("background_controls",dict(N=NOMINAL,gauss=8),nominal),
    ]
    # Separate central-radius and TOV tolerance sensitivity at fixed hc.
    for name,ctl in (("center_start",dict(TIGHT,r0=3e-5)),("tov_tolerance",dict(TIGHT,rtol=2e-10,atol=2e-12)),("tov_max_step",dict(TIGHT,max_step=.02))):
        bg=radial_background(e,tight.hc,hcut=hs,**ctl)
        experiments.append((name,dict(N=NOMINAL,gauss=8),bg))
    for i,(axis,ctl,bg) in enumerate(experiments):
        q=spectrum(bg,**ctl)
        rows.append(dict(axis=axis,control=ctl,result=trim(q,key+":"+str(i)),frequency_delta_hz=(extract(q)-f).tolist()))
    # Independent high precision algebraic calculation at one fixed
    # assembly. Both 40/60-digit bisections compare with float64 eigsh.
    p1=discrete_mp_eigenvalues(tight,256,gauss=8,dps=40)
    p2=discrete_mp_eigenvalues(tight,256,gauss=8,dps=60)
    p0=spectrum(tight,256,gauss=8)
    mp_errors=[]
    for i in range(2):
        assert p1["modes"][i]["inertia_ends"]==p2["modes"][i]["inertia_ends"]==[i,i+1]
        err=max(abs(p1["modes"][i]["frequency_hz"]-p0["modes"][i]["frequency_hz"]),
                abs(p2["modes"][i]["frequency_hz"]-p0["modes"][i]["frequency_hz"]))
        assert err<1e-6
        mp_errors.append(err)
    # Use maximum observed mesh delta including coarse mesh; add maximum
    # observed perturbation per distinct control (no RSS/no extrapolation).
    components={}
    for axis in {x["axis"] for x in rows if x["axis"]!="baseline"}:
        components[axis]=np.max([np.abs(x["frequency_delta_hz"]) for x in rows if x["axis"]==axis],axis=0).tolist()
    components["discrete_arithmetic"]=mp_errors
    u=np.sum(list(components.values()),axis=0)
    for row in rows:
        for i,q in enumerate(row["result"]["modes"][:2]):
            assert q["U_nodes"]==q["W_nodes"]==q["V_nodes"]==i,(key,row["axis"],q)
            assert q["matrix_residual"]<=1e-8
    assert np.all(u<=np.maximum(.1,1e-4*abs(f))),(key,u,f)
    literature=None
    if publication:
        literature={}
        for i,label in enumerate(("f","p1")):
            q=finest["modes"][i];ref=publication["cowling"][label]
            delta=q["sigma_bar"]-ref
            assert abs(delta)<=table["sanity_abs_tol"]
            literature[label]=dict(rounded_cowling=ref,rounded_full_GR=publication["full_GR"][label],
                computed_sigma=q["sigma_bar"],delta_sigma=delta,inside_rounding_interval=abs(delta)<=.005,
                sanity_pass=True,rounding_half_unit=.005,full_GR_not_numeric_error=True)
    z=dict(status="PASS_SCOPED",reference=rows[0]["result"],refinements=rows,
        mp_check=dict(float64=trim(p0,key+":algebra_float64"),dps40=p1,dps60=p2,frequency_error_hz=mp_errors),
        uncertainty_components_hz=components,sampled_reference_sensitivity_hz=u.tolist(),
        target_hz=np.maximum(.1,1e-4*abs(f)).tolist(),literature=literature,
        scope="sum of finite observed control deviations, not a rigorous continuum error bound; no production input",
        wall_seconds=time.perf_counter()-t)
    print("REFERENCE",key,f.tolist(),"sigma",[q["sigma_bar"] for q in finest["modes"][:2]],"u",u.tolist(),"surface",finest["surface_mass"],flush=True)
    return z
for i,k in enumerate(("B03","B04")):
    v=F[k];e=energy_eos(v["epsilon_scale_J_m3"])
    assert table["rows"][i]["id"]==k and table["rows"][i]["C"]==v["C"]
    z=reference_case(k,e,None,v["surface_h"],C=v["C"],publication=table["rows"][i]);results[k]=z
    hc=z["reference"]["background"]["hc"]
    results[k+"_cut"]=reference_case(k+"_cut",e,hc,fixture["finite_cutoff_comparators"]["hcut"])
    results[k+"_cut"]["zero_surface_model_shift_hz"]=(extract(results[k+"_cut"]["reference"])-extract(z["reference"])).tolist()
for k in ("B05","B06"):
    v=F[k];sig=v["sigma"];e=rest_mass_eos(v["K_SI"])
    results[k]=reference_case(k,e,math.log1p(2*sig),v["surface_h"])
    # Same positive cutoff and same background, deliberately omit boundary
    # mass as a negative control, not a competing physical model.
    bg=radial_background(e,math.log1p(2*sig),hcut=v["surface_h"],**TIGHT)
    wrong=spectrum(bg,NOMINAL,gauss=8,include_surface=False)
    results[k]["missing_surface_mass_negative_control"]=dict(frequency_hz=extract(wrong).tolist(),
        delta_hz=(extract(wrong)-extract(results[k]["reference"])).tolist(),status="WRONG_BOUNDARY_MODEL")
# Emit all profiles in deterministic compressed form, no production golden values.
raw=json.dumps(payload,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
(OUT/"reference_profiles.json.gz").write_bytes(gzip.compress(raw,compresslevel=9,mtime=0))
write(OUT/"independent_results.json",dict(schema="ns_cowling.n08.independent_results.v1",status="PASS_SCOPED",cases=results,
   profile_count=len(payload),profiles_sha256=sha(OUT/"reference_profiles.json.gz"),profiles_content_sha256=hashlib.sha256(raw).hexdigest(),
   source_hashes={p:sha(ROOT/p) for p in ("independent_cowling.py","analytic_fixtures.json","yoshida_kojima_1997.json")},
   software=dict(python=sys.version,platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__,mpmath=mpmath.__version__),
   scope="independent analytic smooth references only; no full source/sharp oracle or release certificate"))
print("DONE",len(results),len(payload),flush=True)
