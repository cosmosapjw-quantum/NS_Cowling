"""Fixed finite G25 campaign. Candidate locator, not a contour count.
RNS table bytes remain local and are verified against the frozen matrix.
"""
import json,math,os,time,sys,hashlib
from pathlib import Path
import numpy as np
from scipy.optimize import root
from compose_modes.elastic import *
from compose_modes.material import MaterialModel
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.axial import AxialOperator
from compose_modes.precision_policy import damping_estimate
from reference_probe import RNSPressureTable
from dataclasses import asdict
A=Path(__file__).parent;P=Path("specs/full_gr/elastic_matrix.json")
M=json.loads(P.read_text());S=Path(os.environ["G25_SCRATCH"]);native=NativeElasticKernel(S/"libgr_elastic.so")
start=time.monotonic();used=0;cases=0
rows={};failures=[];charges=[]
def plain(x):
    if isinstance(x,complex):return [float(x.real),float(x.imag)]
    if isinstance(x,np.ndarray):return plain(x.tolist())
    if isinstance(x,np.generic):return plain(x.item())
    if isinstance(x,dict):return {str(k):plain(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [plain(v) for v in x]
    return x
def write():
    data=dict(matrix_sha256=sha(P),source_sha256=sha("python_frontend/compose_modes/elastic.py"),native_sha256=native.sha256,
              cases=cases,operator_evaluations=used,charges=charges,wall_s=time.monotonic()-start,results=rows,failures=failures)
    q=A/"matrix_results.tmp";q.write_text(json.dumps(plain(data),allow_nan=False,indent=2)+"\n");q.replace(A/"matrix_results.json")
def charge(k,n,new=True):
    global used,cases
    used+=int(n);cases+=int(new);charges.append(dict(case=k,evaluations=int(n)))
    if used>M["operator_cap"] or cases>M["case_cap"]:raise RuntimeError("RESOURCE_LIMIT")
def record(k,v,n):
    charge(k,n);rows[k]=v;write();print(k,n,used,flush=True)
def mat(b,lo,hi,s):return ElasticMaterial(b,lo,hi,s,"relaxed_pullback","zero","free_tangential_slip")
def failure(k,e,n=0):
    charge(k,n);failures.append(dict(case=k,reason=repr(e)));write();print("FAIL",k,repr(e),used,flush=True)
def run_axial(k,b,lo,hi,s,seed,N,mesh,ext,method,ray,rtol=3e-9):
    p=None
    try:
        p=ElasticAxialProblem(mat(b,lo,hi,s),2,radial_points=N,mesh=mesh,rtol=rtol,background_points=257 if N<=40 else 513,exterior_points=ext,exterior_method=method,ray=ray,native=native,budget=M["operator_cap"]-used)
        z=p.locate(seed,relative_window=.15,max_calls=12)
        z["k"]=z["w"]*b.compactness
        z["omega_rad_s"]=z["w"]*C_KM/b.radius_km
        z["operator_counts"]=p.counts
        z["inputs"]=dict(base=lo,top=hi,ratio=s,seed=seed,bg=b.identity,material=p.m.identity)
        record(k,z,p.used())
        print("ROOT",k,z["w"],z["frequency_Hz"],z["root_status"],z["surface_traction_relative"],max(z["offgrid_relative"]),flush=True)
        return z
    except Exception as e:failure(k,e,0 if p is None else p.used())
def fluid_root(k,b,seed,mesh,ext,method,ray,direct=False):
    p=ElasticAxialProblem(mat(b,.8,.98,0),2,radial_points=24,mesh=mesh,rtol=2e-9,background_points=513,exterior_points=ext,exterior_method=method,ray=ray,budget=M["operator_cap"]-used)
    independent=AxialOperator(b,2) if direct else None
    def f(w):
        if independent is not None:
            v=independent.propagate_regular(w*C_KM/b.radius_km,rtol=2e-9,mesh=mesh,profile_points=5,max_evaluations=max(1,M["operator_cap"]-used-p.used()-independent.evaluations-independent.background_samples))["surface_state"]
        else:v=p.fluid_response(w*C_KM/b.radius_km)
        o=p._outer(w,1.);v=v/np.linalg.norm(v)
        return np.linalg.det(np.column_stack((v,o)))
    def f2(v):
        z=f(complex(*v));return [z.real,z.imag]
    try:
        sol=root(f2,[seed.real,seed.imag],tol=1e-10,options={"maxfev":18});w=complex(*sol.x);res=abs(f(w))
        record(k,dict(w=w,k=w*b.compactness,frequency_Hz=w.real*C_KM/(2*math.pi*b.radius_km),tau_s=-b.radius_km/(C_KM*w.imag) if w.imag<0 else None,matching_wedge=res,root_solver_success=bool(sol.success),direct_G08=direct,root_status="LOCAL_COMPLEX_CANDIDATE" if res<1e-8 and abs(w/seed-1)<.15 else "NUMERICALLY_UNRESOLVED"),p.used()+(independent.evaluations+independent.background_samples if direct else 0))
        return rows[k]
    except Exception as e:failure(k,e,p.used()+(independent.evaluations+independent.background_samples if direct else 0))
bs={}
for name,c in M["backgrounds"].items():
    e=BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),completion="declared_analytic_to_zero") if name=="analytic" else BackgroundEOS.piecewise_css(surface_energy=c["surface_energy_MeV_fm3"],surface_density=c["surface_density_fm3"],transition_h=(),energy_jumps=(),sound_speeds=(c["chi"],),h_max=1.)
    b=solve_background(e,central_h=c["central_h"],max_step_h=c["max_step_h"]);bs[name]=b;record(name+"_TOV",b.summary(),b.nfev)
# Exact fluid chart and independent G08 line at two finite frequencies.
b=bs["analytic"];p=ElasticAxialProblem(mat(b,.8,.98,0),2,mesh=32,background_points=513);o=AxialOperator(b,2)
dist=[]
for w in [.12,2.1-2.1j]:
    om=w*C_KM/b.radius_km
    a=p.fluid_response(om);z=o.propagate_regular(om,mesh=32,profile_points=5)["surface_state"]
    pair=fluid_to_solid(1.,p.surfF,a);v=solid_to_fluid(1.,p.surfF,pair)
    dist.append(dict(w=w,fluid_line=line_distance(a,z),map_line=line_distance(a,v)))
record("zero_shear_reduction",dict(dimension=p.dimension,rows=dist),p.used()+o.evaluations+o.background_samples)
seed=(.2344867498907798-.23448915649264807j)/b.compactness
fluid=fluid_root("zero_shear_root",b,seed,32,112,"compactified_collocation",1.6)
# Real conservative references with three meshes, scaling and thinner shell.
cw={}
for name,c in M["backgrounds"].items():
    b=bs[name];lo,hi=c["shell"];s=c["ratio"]
    for n in M["torsion_FE_mesh"]:
        z=torsional_cowling(mat(b,lo,hi,s),2,n,3);cw[(name,lo,hi,s)]=z["w"]
        record(f"cowling_{name}_{n}",z,z["evaluations"])
b=bs["analytic"]
for lo,hi,s in [(.8,.98,.0004),(.9,.98,.0001)]:
    z=torsional_cowling(mat(b,lo,hi,s),2,128,3);cw[("analytic",lo,hi,s)]=z["w"]
    record(f"cowling_variant_{lo}_{s}",z,z["evaluations"])
z=torsional_cowling(mat(b,.969,.97,.0001),2,32,1);q=b.state_at_radius(.9695*b.radius_km);expect=math.exp(q.Phi)*math.sqrt(4e-4)/.9695
record("thin_shell",dict(w=z["w"][0],expected=expect,relative=abs(z["w"][0]/expect-1)),z["evaluations"]+1)
z=torsional_cowling(mat(b,.8,.98,.0001),1,32,2)
record("rigid_rotation",dict(w=z["w"],status="STATIONARY_CONSERVATIVE"),z["evaluations"])
for i,c in enumerate(M["axial_cases"]):
    name,lo,hi,s,j,N,mesh,ext,method,ray=c;b=bs[name]
    # Pilot seeds are only initial guesses; no frequency matching to published DH t modes.
    v=float(cw[(name,lo,hi,s)][j])
    if name=="analytic" and lo==.8:v=([.0200504172417,.1491887956026][j])*math.sqrt(s/1e-4)
    elif name=="css" and j==0:v=.0347284566412
    run_axial(f"axial_{i:02d}",b,lo,hi,s,complex(v),N,mesh,ext,method,ray,rtol=2e-9)
# Explicit decrease of shear at nonzero w; sufficiently resolved short shear wavelength.
b=bs["analytic"]
for i,(s,N,mesh,ext,method) in enumerate(M["w_branches"]):
    v=seed if fluid is None else fluid["w"]
    run_axial(f"w_branch_{i}",b,.8,.98,s,v,N,mesh,ext,method,1.6,rtol=2e-9)
# Actual A-table-only source references, independent full-GR fluid RW solve.
p=S/"rns_source_eos_eosA";assert sha(p)==M["reference"]["table_A_sha256"]
e=RNSPressureTable(p)
for label in ["A1a","A2a"]:
    rho,m,R,f,tau=M["reference"][label]
    b=solve_background(e,central_h=e.central_h_for_rho(rho),max_step_h=.003)
    record(label+"_TOV",dict(background=b.summary(),reference=[m,R],relative_M=abs(b.mass_msun/m-1),relative_R=abs(b.radius_km/R-1)),b.nfev)
    seed=complex(2*math.pi*f*1000,-1/(tau*1e-6))*b.radius_km/C_KM
    z=fluid_root(label+"_RW",b,seed,32,112,"compactified_collocation",1.6,direct=True)
    if z:
        z["published_f_Hz"]=f*1000;z["published_tau_s"]=tau*1e-6
        z["relative_f"]=abs(z["frequency_Hz"]/(f*1000)-1);z["relative_tau"]=abs(z["tau_s"]/(tau*1e-6)-1);write()
# Polar Cowling: retain observed rank pollution of original full quadrature,
# compare projected compression with independent acoustic scalar BVP.
b=bs["analytic"]
for n in M["polar_mesh"]:
    z=fluid_cowling_acoustic(b,2,n,nmode=3);record(f"scalar_acoustic_{n}",z,z["evaluations"])
    prev=None
    for s in M["polar_ratio"]:
        z=polar_cowling(mat(b,.8,.98,s),2,n,compression_projection=True)
        pos=np.flatnonzero(z["lambda"]>1e-7);ix=pos[np.sqrt(z["lambda"][pos])<1.4]
        # Store finite eigenpairs and shear shares in the selected window.
        q=dict(mesh=n,ratio=s,nullity=z["nullity"],w=np.sqrt(z["lambda"][ix]),shear_fraction=z["shear_fraction"][ix],
             max_residual=float(max(z["residuals"][ix])),profiles=z["profiles"][ix],x=z["x"],pieces=z["pieces"],indices=ix)
        if s>0 and prev is not None:
            U=prev["profiles"][:,z["keep"]];V=q["profiles"][:,z["keep"]]
            q["overlap_abs"]=abs(U@z["matrix_mass"]@V)
            q["previous_ratio"]=prev["ratio"]
        if s>0:prev=q
        record(f"polar_{n}_{s}",q,z["evaluations"])
# Damping indicators from real full-GR candidate attempts, not Cowling.
if all(k in rows and rows[k]["root_status"]=="LOCAL_COMPLEX_CANDIDATE" for k in ["axial_01","axial_02","axial_03"]):
    a,c,d=(rows[k]["omega_rad_s"] for k in ["axial_01","axial_02","axial_03"])
    u={"radial_background_change":abs(c.imag-a.imag),"independent_exterior":abs(d.imag-c.imag),"binary64_empirical_floor":max(1e-12,abs(c.real)*1e-12)}
    rows["torsional_damping_assessment"]=asdict(damping_estimate(c,u))
if all(k in rows and rows[k]["root_status"]=="LOCAL_COMPLEX_CANDIDATE" for k in ["w_branch_1","w_branch_2"]):
    a,c=(rows[k]["omega_rad_s"] for k in ["w_branch_1","w_branch_2"])
    rows["w_damping_assessment"]=asdict(damping_estimate(c,{"grid_exterior_change":abs(c.imag-a.imag),"binary64_floor":abs(c.real)*1e-12}))
write();print("DONE",cases,used,len(failures),time.monotonic()-start,flush=True)
