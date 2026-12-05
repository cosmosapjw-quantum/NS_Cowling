"""G15 fixed time-domain verification campaign. Local-only wave evolution."""
import json,os,hashlib,math,time,sys
from pathlib import Path
import numpy as np
import scipy
from compose_modes.radial import KRPolytrope
from compose_modes.background import solve_background
from compose_modes.spectrum import StellarMatching,SpectralWindow
from compose_modes.operators import C_KM
from compose_modes.response import *
from reference.fullgr.time_domain.stellar import *

A=Path(__file__).parent;start=time.monotonic()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(A/"campaign_lock.json")=="cd33f9bf74776d7ecfafcd9102aa8c06e4948dc422aa26c9fabffbdfa1af2839"
spec=json.loads((A/"campaign_lock.json").read_text());tol=spec["tolerances"]
B=Path.home()/"ns_cowling_wt/backups/full-gr-general-modes-v1-20261201"
S=Path(os.environ.get("G15_SOURCE_DIR",str(B/"G15_source_bytes")))
sl=json.loads((A/"source_lock.json").read_text())
assert sha(B/"G14_source_bytes/AAKS.pdf")==sl["AAKS"]["sha256"]
for name,n in [("Ching_completeness","9507034"),("Ching_tail","9507035")]:
    assert sha(S/(n+".pdf"))==sl[name]["sha256"]
prior=json.loads((A.parent/"G14/finite_audit.json").read_text())
for a,b in [("polar_A","fluid_A"),("polar_B","fluid_B"),("axial_G14_high","spacetime_axial")]:
    assert spec["fixed_targets"][a]==next(r["candidate"] for r in prior["spectral"] if r["id"]==b)
e=KRPolytrope(100.,1.);star=solve_background(e,central_h=e.central_h_from_density(3.))
usage=dict(cases=0,background_rhs=star.nfev,geometry_samples=0,frequency_rhs=0,semidiscrete_rhs=0,gridpoint_updates=0,monitor_rhs_points=0)
def used():return sum(usage[k] for k in ("background_rhs","geometry_samples","frequency_rhs","semidiscrete_rhs"))
def check():
    assert usage["cases"]<=64 and used()<=200000 and time.monotonic()-start<7200,usage
def case():usage["cases"]+=1;check()
def enc(v):
    if isinstance(v,np.ndarray):return enc(v.tolist())
    if isinstance(v,np.generic):return enc(v.item())
    if isinstance(v,complex):return [v.real,v.imag]
    if isinstance(v,dict):return {str(k):enc(z) for k,z in v.items()}
    if isinstance(v,(list,tuple)):return [enc(z) for z in v]
    return v
def norm(v):return float(np.linalg.norm(v))
def rel(a,b):return norm(a-b)/max(norm(b),1e-300)
cache={};raw={}
def get_grid(n,L):
    if (n,L) not in cache:
        g=grid(star,n,L);cache[n,L]=g;usage["geometry_samples"]+=g["geometry_samples"];check()
    return cache[n,L]
def store(name,r,initial,g):
    usage["semidiscrete_rhs"]+=r["operator_evaluations"];usage["gridpoint_updates"]+=r["point_updates"];usage["monitor_rhs_points"]+=r.get("monitor_rhs_points",0);check()
    raw[name+"_t"]=r["t"];raw[name+"_wave"]=r["waveform"];raw[name+"_radii"]=r["radii"]
    raw[name+"_initial_metric"]=initial.metric;raw[name+"_initial_velocity"]=initial.velocity
    if initial.fluid is not None:raw[name+"_initial_fluid"]=initial.fluid
    raw[name+"_s"]=g["s"];raw[name+"_r"]=g["r"]
    d={k:v for k,v in r.items() if k not in ("t","waveform")}
    d.update(id=name,initial=initial.constraint_solution,grid=dict(ns=g["ns"],R=g["R"],ss=g["ss"],outer=g["s"][-1],M=g["M"],map_residual=g["map_residual"],background=g["background"]),peak=float(np.max(abs(r["waveform"]))))
    return d
def fits(r,windows,order,max_omega):
    rows=[]
    for j,R in enumerate(r["radii"]):
        windows1=[(a+float(R),b+float(R)) for a,b in windows]
        y=r["waveform"][:,j]
        f=fit_modes_and_tail(r["t"],y,windows1,causal_end=r["causal_limit"][j],max_omega=max_omega,order=order,noise_floor=1e-12*max(abs(y)))
        for z in f:
            z.update(radius=float(R),retarded_window=[v-float(R) for v in z["window"]])
            # Each fit has a full residual spectrum, not just peak.
            if z.get("poles") is not None:
                a,b=z["window"];m=(r["t"]>=a)&(r["t"]<=b);t=r["t"][m]-r["t"][m][0]
                X=np.column_stack([f for k in z["poles"] for f in (np.exp(k.imag*t)*np.cos(k.real*t),np.exp(k.imag*t)*np.sin(k.real*t))])
                v=y[m]-X@np.asarray(z["coefficients"])
                z["residual_spectrum"]=dict(omega=np.fft.rfftfreq(len(v),r["t"][1]-r["t"][0])*2*np.pi,power=abs(np.fft.rfft(v))**2)
            rows.append(z)
    return rows
def pick(rows,target,*,real_rel,imag_rel=None):
    out=[]
    for f in rows:
        if f["status"]!="RESOLVED_RINGDOWN_CANDIDATE" or not f.get("poles"):continue
        # Comparison AFTER blind fit. No target in fit or selection of windows.
        j=min(range(len(f["poles"])),key=lambda j:abs(f["poles"][j].real-target.real))
        k=f["poles"][j]
        if abs(k.real/target.real-1)>real_rel:continue
        if imag_rel is not None and abs(k.imag/target.imag-1)>imag_rel:continue
        if f["amplitudes"][j]<tol["min_amp_fraction"]*max(f["amplitudes"]):continue
        out.append(dict(radius=f["radius"],window=f["window"],k=k,amp=f["amplitudes"][j],relative_residual=f["relative_residual"],pole_index=j))
    return out
def sample_stats(rows,target):
    if not rows:return dict(status="RESPONSE_UNRESOLVED",n=0)
    z=np.array([x["k"] for x in rows]);med=complex(np.median(z.real),np.median(z.imag))
    return dict(n=len(z),median=med,real_range=[float(z.real.min()),float(z.real.max())],
      imag_range=[float(z.imag.min()),float(z.imag.max())],max_real_error=float(max(abs(z.real-target.real))),
      max_imag_error=float(max(abs(z.imag-target.imag))),spread_real=float(np.ptp(z.real)),spread_imag=float(np.ptp(z.imag)),
      target_in_observed_rectangle=bool(min(z.real)<=target.real<=max(z.real) and min(z.imag)<=target.imag<=max(z.imag)),
      scope="observed finite fit scatter, not certified uncertainty")

def polar_run(n,C,kind,name):
    case();g=get_grid(n,300.);p=ConstrainedPolarAAKS(g)
    init=p.initial(kind)
    r=p.evolve(init,235.,courant=C,radii=(25.,35.),stride=8 if C==.25 else 16,
        monitor_stride=max(1,int(4./(C*g["s"][1]))),max_evaluations=max(1,200000-used()))
    row=store(name,r,init,g)
    row["fits"]=fits(r,spec["polar"]["windows_retarded"],4,1.2)
    for a in ("polar_A","polar_B"):
        target=complex(*spec["fixed_targets"][a])
        row[a]=pick(row["fits"],target,real_rel=tol["polar_real_relative"])
    row["constraint_rms_T_le_160"]=float(np.sqrt(np.mean([v["absolute"]**2 for v in row["monitor"] if 0<v["t"]<=160.])))
    row["H_residual_rms_T_le_160"]=float(np.sqrt(np.mean([v["H_equation_absolute"]**2 for v in row["monitor"] if 0<v["t"]<=160.])))
    print(name,"init",row["initial_constraint"],"C RMS",row["constraint_rms_T_le_160"],"H RMS",row["H_residual_rms_T_le_160"],"fits",len(row["polar_A"]),len(row["polar_B"]),"used",used(),flush=True)
    return row

def axial_run(n,kind,L,T,name,*,do_fit=True):
    case();g=get_grid(n,L);p=axial_problem(g)
    if kind=="interior_displacement":c=g["ss"]*.62;w=g["ss"]*.28
    else:c=g["ss"]+8.;w=5.
    u,d,_=bump(g["s"],c,w)
    init=InitialData(u,np.zeros_like(u),dict(kind=kind,support_right=c+w),None) if kind=="interior_displacement" else InitialData(np.zeros_like(u),u,dict(kind=kind,support_right=c+w),None)
    r=evolve_linear(p,init,T,courant=.4,radii=(18.,28.),sample_stride=4,monitor=axial_monitor(g),monitor_stride=max(1,int(4./(.4*g["s"][1]))),max_evaluations=max(1,200000-used()))
    row=store(name,r,init,g)
    row["constraint_rms_T_le_60"]=float(np.sqrt(np.mean([v["absolute_constraint"]**2 for v in row["monitor"] if 0<v["t"]<=60.])))
    if do_fit:
        row["fits"]=fits(r,spec["axial"]["ring_windows_retarded"],2,2.)
        row["axial_local"]=pick(row["fits"],complex(*spec["fixed_targets"]["axial_local"]),real_rel=tol["axial_real_relative"],imag_rel=tol["axial_imag_relative"])
        row["axial_G14_high"]=pick(row["fits"],complex(*spec["fixed_targets"]["axial_G14_high"]),real_rel=.03,imag_rel=.08)
    if T>=450:
        row["tail"]=[]
        for j,R in enumerate(r["radii"]):
            y=r["waveform"][:,j]
            for w in spec["axial"]["tail_windows"]:
                z=tail_fit(r["t"],y,w,causal_end=r["causal_limit"][j],noise_floor=1e-13*max(abs(y)))
                z.update(radius=float(R),window=w)
                row["tail"].append(z)
        # Do not convert a monotone tail to a discrete pole.
        row["tail_ringdown_rejection"]=fit_modes_and_tail(r["t"],r["waveform"][:,0],[(250,350)],causal_end=r["causal_limit"][0],max_omega=2.,order=1)
    print(name,"energy",row["energy_relative_drift"],"constraint",row["constraint_rms_T_le_60"],"local fits",len(row.get("axial_local",[])),"high fits",len(row.get("axial_G14_high",[])),"used",used(),flush=True)
    return row
def waveform_difference(a,b,window):
    ta=raw[a+"_t"];tb=raw[b+"_t"];ya=raw[a+"_wave"];yb=raw[b+"_wave"]
    mask=(tb>=window[0])&(tb<=window[1])&(tb<=ta[-1]);x=tb[mask]
    z=np.column_stack([np.interp(x,ta,ya[:,i]) for i in range(ya.shape[1])])
    return rel(z,yb[mask])
def main():
    result=dict(schema="fullgr.G15.finite_audit.v1",manifest_sha256=sha(A/"campaign_lock.json"),source_lock_sha256=sha(A/"source_lock.json"),
        versions=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__),background=star.summary(),scope="smooth barotropic l=2 polar constrained S,F/H reconstruction, axial finite-energy CPM; no stratified/interface time evolution")
    # Revalidate the new local axial frequency-domain target on the same
    # background, without using it to synthesize initial data or fit.
    case();k=complex(*spec["fixed_targets"]["axial_local"]);freq=[]
    for method in ("complex_contour","compactified_collocation"):
        p=StellarMatching(star,SpectralWindow(k,.008,parity="axial"),method=method,rtol=2e-9,mesh=64,angle=1.5,collocation_points=100,max_operator=max(1000,200000-used()))
        z=p.residual(k);usage["frequency_rhs"]+=p._used();check()
        freq.append(dict(method=method,k=k,outgoing_mismatch=z["outgoing_mismatch"],svd_relative=z["svd_relative"],controls=p.controls))
    result["frequency_target_recheck"]=freq
    pol={}
    for n in (64,128,256):
        for kind in ("spacetime","fluid"):
            name=f"polar_{n}_{kind}";pol[name]=polar_run(n,.25,kind,name)
    pol["polar_128_spacetime_halfdt"]=polar_run(128,.125,"spacetime","polar_128_spacetime_halfdt")
    result["polar"]=pol
    ax={}
    for n in (96,192):
        for kind,T in (("interior_displacement",100.),("exterior_velocity",450.)):
            name=f"axial_{n}_{kind}";ax[name]=axial_run(n,kind,300.,T,name)
    short=axial_run(96,"exterior_velocity",60.,120.,"axial_short_outer",do_fit=False)
    ax["axial_short_outer"]=short;result["axial"]=ax
    # Deliberately reflective finite-domain control. Same n and dt as long
    # wave; compare before the continuum causal return with a guard band,
    # and observe post-return discrepancy. Numerical precursor not forbidden
    # exactly by a finite-difference stencil.
    t=raw["axial_short_outer_t"];y=raw["axial_short_outer_wave"]
    lt=raw["axial_96_exterior_velocity_t"];ly=raw["axial_96_exterior_velocity_wave"]
    other=np.column_stack([np.interp(t,lt,ly[:,i]) for i in range(2)])
    diff=abs(y-other);ref=np.max(abs(ly),axis=0);reflection=[]
    for j,R in enumerate(short["radii"]):
        cut=short["causal_limit"][j];pre=t<cut-5.;post=t>cut+5.
        hit=np.where(diff[:,j]>1e-4*ref[j])[0]
        reflection.append(dict(radius=float(R),causal_limit=cut,guard=5.,first_threshold_t=float(t[hit[0]]) if len(hit) else None,
             pre_relative=float(max(diff[pre,j])/ref[j]),post_relative=float(max(diff[post,j])/ref[j]),
             wrong_window_fit=fit_modes_and_tail(t,y[:,j],[(cut+2,cut+20)],causal_end=cut,max_omega=2.,order=1)))
    result["reflection"]=reflection
    result["refinement"]=dict(polar={kind:[waveform_difference(f"polar_{a}_{kind}",f"polar_{b}_{kind}",(80,215)) for a,b in ((64,128),(128,256))] for kind in ("fluid","spacetime")},
        temporal=waveform_difference("polar_128_spacetime","polar_128_spacetime_halfdt",(80,215)),
        axial={kind:waveform_difference(f"axial_96_{kind}",f"axial_192_{kind}",(20,90)) for kind in ("interior_displacement","exterior_velocity")})
    targetstats={}
    for kname in ("polar_A","polar_B","axial_local","axial_G14_high"):
        group=pol if kname.startswith("polar") else ax
        z=[]
        for name,r in group.items():
            for a in r.get(kname,[]):z.append(dict(run=name,**a))
        targetstats[kname]=sample_stats(z,complex(*spec["fixed_targets"][kname]))
        targetstats[kname]["runs"]=[a for a,b in group.items() if b.get(kname)]
        targetstats[kname]["all_matched_fits"]=z
    result["target_comparison"]=targetstats
    # Relative amplitude ratios use SAME run, window and extraction.
    # They are independent of arbitrary global normalization of initial data.
    amp={}
    for kind in ("fluid","spacetime"):
        r=pol[f"polar_256_{kind}"];rows=[]
        for a in r["polar_A"]:
            for b in r["polar_B"]:
                if a["window"]==b["window"] and a["radius"]==b["radius"]:
                    rows.append(dict(radius=a["radius"],window=a["window"],p_over_f=b["amp"]/a["amp"]))
        amp[kind]=rows
    result["excitation"]=amp
    # Tail must be a monotone finite timelike window with mesh agreement;
    # both radius samples, no fit after causal reflection.
    tails=[]
    for name in ("axial_96_exterior_velocity","axial_192_exterior_velocity"):
        for a in ax[name]["tail"]:
            tails.append(dict(run=name,**a))
    result["tail_comparison"]=tails
    # Scientific acceptance remains scoped. Full polar momentum-system
    # independent residual, interface/stratified IVP are separate blockers.
    loc=targetstats["axial_local"]
    polconv=all(pol[f"polar_256_{k}"]["initial_constraint"][0]<pol[f"polar_128_{k}"]["initial_constraint"][0]<pol[f"polar_64_{k}"]["initial_constraint"][0] and
        pol[f"polar_256_{k}"]["constraint_rms_T_le_160"]<pol[f"polar_64_{k}"]["constraint_rms_T_le_160"] and
        pol[f"polar_256_{k}"]["H_residual_rms_T_le_160"]<pol[f"polar_64_{k}"]["H_residual_rms_T_le_160"] for k in ("fluid","spacetime"))
    axconv=all(ax[f"axial_192_{k}"]["constraint_rms_T_le_60"]<ax[f"axial_96_{k}"]["constraint_rms_T_le_60"] for k in ("interior_displacement","exterior_velocity"))
    result["checks"]={
        "AC-G15-01":polconv and axconv and all(r["energy_relative_drift"]<tol["energy_drift"] for r in ax.values()),
        "AC-G15-02":all(a["outgoing_mismatch"]<1e-7 for a in freq) and loc["n"]>=4 and loc["target_in_observed_rectangle"] and
           all(ax[f"axial_192_{k}"]["axial_local"] for k in ("interior_displacement","exterior_velocity")) and
           all(pol[f"polar_256_{k}"][j] for k in ("fluid","spacetime") for j in ("polar_A","polar_B")),
        "AC-G15-03":all(amp.values()) and abs(np.median([z["p_over_f"] for z in amp["fluid"]])/np.median([z["p_over_f"] for z in amp["spacetime"]])-1)>.1,
        "AC-G15-04":all(r["status"]=="POWER_LAW_CANDIDATE" and abs(r["exponent"]-7.)<tol["tail_exponent_abs"] for r in tails) and
           all(abs(a["exponent"]-b["exponent"])<tol["tail_mesh_exponent_delta"] for a,b in zip(tails[:6],tails[6:])) and
           all(r["pre_relative"]<tol["pre_reflection_relative"] and r["post_relative"]>1e-3 and r["wrong_window_fit"][0]["status"]=="RESPONSE_UNRESOLVED" for r in reflection) and
           all(ax[f"axial_{n}_exterior_velocity"]["tail_ringdown_rejection"][0]["status"]=="RESPONSE_UNRESOLVED" for n in (96,192))}
    result["checks"]={k:bool(v) for k,v in result["checks"].items()}
    result["dispositions"]=dict(polar_A_B="REAL_FREQUENCY_SCOPED_DAMPING_NOT_CERTIFIED",axial_local="LOCAL_COMPLEX_RINGDOWN_COMPARISON",
       axial_G14_high="NOT_INDEPENDENTLY_RESOLVED_IN_THIS_RESPONSE",material_interface_IVP="NOT_RUN",stratified_IVP="NOT_RUN",
       polar_free_evolution="UNRESOLVED_CONSTRAINT_GROWTH",full_momentum_constraint_audit="NOT_RUN",global_mode_count="NOT_RUN")
    result["usage"]=dict(**usage,total_counted=used(),seconds=time.monotonic()-start,
        scope="final campaign whole semidiscrete operator calls, equilibrium samples, frequency RHS; gridpoint updates separately retained; exploratory runs excluded")
    check()
    np.savez_compressed(A/"waveforms.npz",**raw)
    result["waveforms_sha256"]=sha(A/"waveforms.npz")
    (A/"finite_audit.json").write_text(json.dumps(enc(result),indent=2,allow_nan=False)+"\n")
    print("FINAL",result["checks"],result["usage"],flush=True)
    for k,v in targetstats.items():print("TARGET",k,{x:y for x,y in v.items() if x!="all_matched_fits"},flush=True)
    print("EXCITATION",amp,"REFLECTION",reflection,flush=True)
    assert all(result["checks"].values()),result["checks"]
if __name__=="__main__":main()
