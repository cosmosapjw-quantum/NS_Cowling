"""Separately bounded continuation after the primary RESOURCE_LIMIT.
Primary evidence is immutable; no rerun of completed axial candidates.
"""
from pathlib import Path
import math,os,json,time
import numpy as np
from dataclasses import asdict
from compose_modes.elastic import *
from compose_modes.material import MaterialModel
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.precision_policy import damping_estimate
from reference_probe import RNSPressureTable
A=Path(__file__).parent;M=json.loads(Path("specs/full_gr/elastic_matrix.json").read_text());P=Path("specs/full_gr/elastic_completion_matrix.json");C=json.loads(P.read_text())
old=json.loads((A/C["parent_attempt"]).read_text());S=Path(os.environ["G25_SCRATCH"])
start=time.monotonic();used=0;cases=0;rows={};charges=[];failures=[]
def plain(x):
    if isinstance(x,complex):return [float(x.real),float(x.imag)]
    if isinstance(x,np.ndarray):return plain(x.tolist())
    if isinstance(x,np.generic):return plain(x.item())
    if isinstance(x,dict):return {str(k):plain(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [plain(v) for v in x]
    return x
def write():
    q=A/"completion_results.tmp";q.write_text(json.dumps(plain(dict(matrix_sha256=sha(P),parent_sha256=sha(A/C["parent_attempt"]),
       source_sha256=sha("python_frontend/compose_modes/elastic.py"),cases=cases,operator_evaluations=used,charges=charges,failures=failures,results=rows,wall_s=time.monotonic()-start)),indent=2,allow_nan=False)+"\n");q.replace(A/"completion_results.json")
def record(k,v,n,err=None):
    global used,cases
    used+=int(n);cases+=1;charges.append(dict(case=k,evaluations=int(n)))
    if err:failures.append(dict(case=k,reason=repr(err)))
    else:rows[k]=v
    write()
    print(k,used,cases,err or "",flush=True)
    if used>C["operator_cap"] or cases>C["case_cap"]:raise RuntimeError("COMPLETION_CAP")
def mat(b,s=0):return ElasticMaterial(b,.8,.98,s,"relaxed_pullback","zero","free_tangential_slip")
b=solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),completion="declared_analytic_to_zero"),central_h=.15,max_step_h=.01)
record("analytic_TOV_readback",dict(identity=b.identity,previous_identity=old["results"]["analytic_TOV"]["identity"]),b.nfev)
for n in C["polar_mesh"]:
    z=fluid_cowling_acoustic(b,2,n,nmode=3);record(f"scalar_acoustic_{n}",z,z["evaluations"])
    prev=None
    for s in C["polar_ratio"]:
        z=polar_cowling(mat(b,s),2,n,compression_projection=True)
        pos=np.flatnonzero(z["lambda"]>1e-7);ix=pos[np.sqrt(z["lambda"][pos])<1.4]
        q=dict(mesh=n,ratio=s,nullity=z["nullity"],w=np.sqrt(z["lambda"][ix]),shear_fraction=z["shear_fraction"][ix],max_residual=float(max(z["residuals"][ix])),profiles=z["profiles"][ix],x=z["x"],pieces=z["pieces"],indices=ix)
        if s>0 and prev is not None:
            U=prev["profiles"][:,z["keep"]];V=q["profiles"][:,z["keep"]]
            q["overlap_abs"]=abs(U@z["matrix_mass"]@V.T);q["previous_ratio"]=prev["ratio"]
        if s>0:prev=q
        record(f"polar_{n}_{s}",q,z["evaluations"])
# Local source table, actual bytes; not fitted to Table 1/2.
p=S/"rns_source_eos_eosA";assert sha(p)==M["reference"]["table_A_sha256"]
assert sha(S/"rns_source_eos_eosB")==M["reference"]["table_B_sha256"]
e=RNSPressureTable(p)
for label in ["A1a","A2a"]:
    rho,m,R,f,tau=M["reference"][label];b=solve_background(e,central_h=e.central_h_for_rho(rho),max_step_h=.003)
    record(label+"_TOV",dict(background=b.summary(),reference=[m,R],relative_M=abs(b.mass_msun/m-1),relative_R=abs(b.radius_km/R-1)),b.nfev)
    seed=complex(2*math.pi*f*1000,-1/(tau*1e-6))*b.radius_km/C_KM
    for N in C["reference_meshes"]:
        p=ElasticAxialProblem(mat(b),2,radial_points=24,mesh=24,rtol=3e-9,background_points=N,exterior_points=128,ray=1.6,budget=C["operator_cap"]-used)
        def fun(w):
            a=p.fluid_response(w*C_KM/b.radius_km);a/=np.linalg.norm(a);o=p._outer(w,1.)
            return np.linalg.det(np.column_stack([a,o]))
        try:
            w=seed;trace=[]
            # Finite local Newton, two calls per step; no unbounded root search.
            for j in range(C["reference_fixed_newton_steps"]):
                y=fun(w);h=max(1e-6,abs(w)*1e-5);der=(fun(w+h)-y)/h;dx=y/der
                trace.append(dict(w=w,wedge=y,correction=dx))
                w-=dx
                if abs(dx)<1e-10:break
            residual=abs(fun(w));fcalc=w.real*C_KM/(2*math.pi*b.radius_km);tcalc=-b.radius_km/(w.imag*C_KM) if w.imag<0 else None
            record(f"{label}_RW_{N}",dict(w=w,k=w*b.compactness,frequency_Hz=fcalc,tau_s=tcalc,
              published_f_Hz=f*1000,published_tau_s=tau*1e-6,relative_f=abs(fcalc/(f*1000)-1),relative_tau=abs(tcalc/(tau*1e-6)-1) if tcalc else None,
              matching_wedge=residual,trace=trace,root_status="LOCAL_COMPLEX_CANDIDATE" if residual<1e-6 and abs(w/seed-1)<.15 else "NUMERICALLY_UNRESOLVED",scope="TABLE2(a) reconstructed pressure table; historical interpolation/completion not established"),p.used())
        except Exception as ex:
            record(f"{label}_RW_{N}",None,p.used(),ex)
        if f"{label}_RW_{N}" in rows:seed=w
# Damping evidence from primary candidate attempts. Separate empirical
# radial/outer indicators from numerical floors; no bound on omitted physics.
r=old["results"]
a,c,d=(complex(*r[k]["omega_rad_s"]) for k in ["axial_01","axial_02","axial_03"])
rows["torsional_damping_assessment"]=asdict(damping_estimate(c,{"radial_background_change":abs(c.imag-a.imag),"independent_exterior":abs(d.imag-c.imag),"binary64_empirical_floor":max(1e-12,abs(c.real)*1e-12)}))
a,c=(complex(*r[k]["omega_rad_s"]) for k in ["w_branch_1","w_branch_2"])
rows["w_damping_assessment"]=asdict(damping_estimate(c,{"grid_exterior_change":abs(c.imag-a.imag),"binary64_empirical_floor":abs(c.real)*1e-12}))
write();print("DONE",cases,used,len(failures),time.monotonic()-start,flush=True)
