"""Postprocess preserved finite candidate results. No additional BVP calls."""
import json,hashlib,math
from pathlib import Path
import numpy as np
from dataclasses import asdict
from compose_modes.precision_policy import damping_estimate
from compose_modes.elastic import local_speeds,strain_stress,traction_jump
A=Path(__file__).parent
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
p=read(A/"matrix_primary_partial.json");c=read(A/"completion_results.json");m=read("specs/full_gr/elastic_matrix.json");s=read("specs/full_gr/elastic_completion_matrix.json")
r=p["results"];q=c["results"]
assert p["matrix_sha256"]==sha("specs/full_gr/elastic_matrix.json")
assert c["matrix_sha256"]==sha("specs/full_gr/elastic_completion_matrix.json")
assert p["source_sha256"]==c["source_sha256"]==sha("python_frontend/compose_modes/elastic.py")
assert c["parent_sha256"]==sha(A/"matrix_primary_partial.json")
assert len(r)==31 and len(c["failures"])==1 and c["failures"][0]["case"]=="A2a_RW_513"
assert p["operator_evaluations"]==sum(z["evaluations"] for z in p["charges"])
assert c["operator_evaluations"]==sum(z["evaluations"] for z in c["charges"])
assert "RESOURCE_LIMIT" in (A/"matrix.log").read_text()
assert "COMPLETION_CAP" in (A/"completion.log").read_text()
assert (A/"matrix.exit").read_text().strip()=="1" and (A/"completion.exit").read_text().strip()=="1"
assert "434 passed" in (A/"regression.log").read_text() and (A/"regression.exit").read_text().strip()=="0"
assert "8 passed" in (A/"mixed_green.log").read_text()
# Local plane wave acoustic tensor in an arbitrary propagation direction.
H=2.;mu=.02;chi=.3;nv=np.array([1.,2.,3.]);nv/=np.linalg.norm(nv)
# stress=-mu*TF(delta_gamma), delta_gamma= n_i xi_j+n_j xi_i
# omit common i|k|: contraction of pressure and stress gives acoustic tensor.
T=np.column_stack([(chi*H*np.dot(nv,e)*nv-strain_stress(np.outer(nv,e)+np.outer(e,nv),mu)@nv).real/H for e in np.eye(3)])
lam=np.linalg.eigvalsh(T);vT,vL=local_speeds(H,mu,chi)
wave_error=float(max(abs(lam-np.array([vT,vT,vL]))))
local_traction=traction_jump(1.,1.,np.zeros((3,3)),np.zeros((3,3)),nv)
ax={k:v for k,v in r.items() if k.startswith("axial_") or k.startswith("w_branch_")}
maxres=dict(offgrid=max(max(v["offgrid_relative"]) for v in ax.values()),traction=max(v["surface_traction_relative"] for v in ax.values()),
  metric=max(max(v["joins"]["core_metric"],v["joins"]["outer_metric"]) for v in ax.values()),
  svd=max(v["svd_relative"] for v in ax.values()),native=max(v["native_max_relative"] for v in ax.values()))
z0=complex(*r["zero_shear_root"]["k"]);g11=.2344867498907798-.23448915649264807j
zw=[complex(*r[k]["k"]) for k in ("w_branch_0","w_branch_1","w_branch_2")]
a,b,d=(complex(*r[k]["omega_rad_s"]) for k in ("axial_01","axial_02","axial_03"))
t_d=asdict(damping_estimate(b,{"radial_background_change":abs(b.imag-a.imag),"independent_exterior":abs(d.imag-b.imag),"coarse_to_fine_Im":abs(b.imag-complex(*r["axial_00"]["omega_rad_s"]).imag),"binary64_empirical_floor":max(1e-12,abs(b.real)*1e-12)}))
a,b=(complex(*r[k]["omega_rad_s"]) for k in ("w_branch_1","w_branch_2"))
w_d=asdict(damping_estimate(b,{"grid_exterior_change":abs(b.imag-a.imag),"binary64_empirical_floor":abs(b.real)*1e-12}))
def diff_freq(k,j):return abs(r[k]["frequency_Hz"]/r[j]["frequency_Hz"]-1)
def getcw(k,name,j):return r[k]["w"][j]*299792.458/(2*math.pi*r[name+"_TOV"]["radius_km"])
pairs=[]
for k,cw,name,j in [("axial_02","cowling_analytic_128","analytic",0),("axial_05","cowling_analytic_128","analytic",1),("axial_06","cowling_variant_0.8_0.0004","analytic",0),("axial_07","cowling_variant_0.9_0.0001","analytic",0),("axial_08","cowling_variant_0.9_0.0001","analytic",1),("axial_11","cowling_css_128","css",0),("axial_12","cowling_css_128","css",1)]:
    z=r[k];f=getcw(cw,name,j)
    # d variable overlap is a chart-dependent shape diagnostic only.
    d=np.array(z["fields"])[:,2,:];d=d[:,0]+1j*d[:,1];x=np.array(z["x"])
    ref=np.interp(x,r[cw]["x"],r[cw]["profiles"][j])
    overlap=abs(np.trapezoid(ref*d,x))/math.sqrt(np.trapezoid(ref**2,x)*np.trapezoid(abs(d)**2,x))
    pairs.append(dict(case=k,cowling=f,full_gr=z["frequency_Hz"],relative=abs(z["frequency_Hz"]/f-1),d_shape_overlap=float(overlap)))
polar=[]
for n in (64,128,256):
    ref=q[f"scalar_acoustic_{n}"];fl=q[f"polar_{n}_0"]
    arr=[]
    for ratio in (.00028,.00032,.00036,.0004,.00044):
        v=q[f"polar_{n}_{ratio}"];ii=sorted(np.argsort(abs(np.array(v["w"])-.503))[:2],key=lambda j:v["w"][j])
        f=dict(ratio=ratio,indices=list(map(int,ii)),w=[v["w"][i] for i in ii],shear_fraction=[v["shear_fraction"][i] for i in ii])
        if "overlap_abs" in v:
            O=np.array(v["overlap_abs"]);f["previous_peak_index"]=[int(np.argmax(O[:,i])) for i in ii];f["previous_peak_overlap"]=[float(max(O[:,i])) for i in ii]
        arr.append(f)
    polar.append(dict(mesh=n,zero_shear_nullity=fl["nullity"],scalar_w=ref["w"][:2],displacement_w=fl["w"][:2],relative_acoustic=[abs(x/y-1) for x,y in zip(fl["w"][:2],ref["w"][:2])],two_branch=arr))
th=m["thresholds"]
checks=dict(fluid_chart_dimension=r["zero_shear_reduction"]["dimension"]==2,fluid_reduction_line=max(x["fluid_line"] for x in r["zero_shear_reduction"]["rows"])<th["fluid_reduction_line"],
  fluid_local_spectrum_overlap=abs(z0-g11)<1e-8,finite_mu_w_trend=abs(zw[1]-z0)<abs(zw[0]-z0),
  local_dispersion=wave_error<1e-14,thin_shell=r["thin_shell"]["relative"]<th["thin_shell_relative"],rigid_zero=r["rigid_rotation"]["w"][0]==0,
  shear_scaling=abs(r["axial_06"]["frequency_Hz"]/(2*r["axial_02"]["frequency_Hz"])-1)<1e-4,
  axial_candidate_residuals=all(v["root_status"]=="LOCAL_COMPLEX_CANDIDATE" for v in ax.values()) and maxres["offgrid"]<th["offgrid_relative"] and maxres["svd"]<th["root_svd"],
  axial_traction=maxres["traction"]<th["traction_relative"] and maxres["metric"]<th["metric_join"],
  native_parity=maxres["native"]<th["point_native_rel"],local_normal_traction=bool(np.linalg.norm(local_traction)<1e-14),
  t0_damping_unresolved=t_d["status"]=="DAMPING_UNRESOLVED",
  polar_cowling_acoustic=max(polar[-1]["relative_acoustic"])<.001,
  full_gr_polar=False,exact_DH_reference=False,A2a_w_reference=False,global_complex_count=False,resource_cap_complete=False)
assert all(checks[k] for k in ("fluid_chart_dimension","fluid_reduction_line","fluid_local_spectrum_overlap","finite_mu_w_trend","local_dispersion","thin_shell","rigid_zero","shear_scaling","axial_candidate_residuals","axial_traction","native_parity","local_normal_traction","t0_damping_unresolved","polar_cowling_acoustic"))
out=dict(schema="ns_cowling.full_gr.G25.qualification.v1",source_results={k:sha(A/k) for k in ("matrix_primary_partial.json","completion_attempt1_partial.json","completion_results.json")},
 checks=checks,acceptance={"AC-G25-01":"PARTIAL_SCOPED","AC-G25-02":"PASS_SCOPED","AC-G25-03":"PARTIAL_SCOPED","AC-G25-04":"PASS_SCOPED"},
 scope="AC04 axial core-solid/ocean/vacuum slip/traction and unresolved damping only; no full-GR polar traction pass",
 local_acoustic_eigenvalues=lam.tolist(),local_dispersion_error=wave_error,axial_max=maxres,local_candidate_count=len(ax),
 zero_shear_root_delta_k=abs(z0-g11),finite_mu_w_delta_k=[abs(z-z0) for z in zw],torsion_FE_pairs=pairs,
 t0_real_grid_change=diff_freq("axial_00","axial_02"),css_t0_real_grid_change=diff_freq("axial_09","axial_11"),
 t0_damping=t_d,w_damping=w_d,polar=polar,reference_probe={k:{j:v for j,v in q[k].items() if j!="trace"} for k in ("A1a_RW_513","A1a_RW_1025")},
 source_background_errors={k:{j:q[k][j] for j in ("relative_M","relative_R")} for k in ("A1a_TOV","A2a_TOV")},
 resource=dict(primary_recorded_cases=p["cases"],primary_recorded_evaluations=p["operator_evaluations"],primary_terminal="RESOURCE_LIMIT during A1a direct G08; exact terminal counter not persisted; cap not passed",
  continuation_first_attempt_recorded_evaluations=read(A/"completion_attempt1_partial.json")["operator_evaluations"],continuation_first_attempt_terminal="matrix shape mismatch in overlap; fixed transpose",
  continuation_cases=c["cases"],continuation_counter=c["operator_evaluations"],continuation_terminal="RESOURCE_LIMIT A2a; final rejected call included in counter, 65001 vs 65000; A2a second grid not run",
  aggregate="NOT_S_CAP_PASS; pilot and regressions separate, no exact aggregate count claimed"),regression_passed=434,focused_passed=8,release="NOT_CERTIFIED")
(A/"qualification.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print(json.dumps({k:out[k] for k in ("checks","acceptance","axial_max","local_candidate_count","zero_shear_root_delta_k","t0_real_grid_change","css_t0_real_grid_change","t0_damping","w_damping","torsion_FE_pairs","resource")},indent=2))
