"""Actual G21 finite campaign, exact G20 equation consumer, two C values."""
import json,math,os,time,hashlib
from pathlib import Path
from dataclasses import asdict
import numpy as np
from scipy.integrate import quad
from compose_modes.rotating_modes import *
from compose_modes.background import solve_background
from compose_modes.slow_rotation import NativeRotationKernel
from compose_modes.zero_frequency import zero_frequency_sector
from compose_modes.conventions import convert
from compose_modes.api import plain
A=Path("artifacts/full_gr/G21");M=json.loads(Path("specs/full_gr/rotating_mode_matrix.json").read_text())
counts=dict(TOV=0,Hartle=0,mode_samples_and_fits=0,overlap_samples=0,singular_FE_samples=0,rest_mass_quadrature=0,zero_constraints=0);cases=0
native=NativeRotationBlocks(os.environ["G21_NATIVE_KERNEL"]);rot_native=NativeRotationKernel(os.environ["G20_NATIVE_KERNEL"])
def remaining():return 200000-sum(counts.values())
def guard():assert remaining()>=0
def make(h):
    global cases
    b=solve_background(RestMassPolytrope(M["model"]["K_km2"]),central_h=h,max_step_h=min(.002,h/60),rtol=1e-11,max_evaluations=remaining())
    counts["TOV"]+=b.nfev
    c=SlowRotationBackground.solve(b,center_fraction=.001,step=.02,rtol=2e-11,native=rot_native,max_evaluations=remaining())
    counts["Hartle"]+=c.evaluations;cases+=2;guard();return c
def at(c,eta,sgn=1,order=1):
    return c.at_spin(float(sgn*C_KM/c.tov.radius_km*math.sqrt(eta*c.tov.compactness)),expansion_order=order,rotation_tolerance=.01)
def run(c,eta,L,n,br,m=2,sgn=1,weighting="physical",check_native=False):
    global cases
    p=RotatingModeProblem(at(c,eta,sgn),m,"axial_led",L,1)
    z=p.solve_local_branch(degree=n,bracket=br,native=native if check_native else None,weighting=weighting)
    counts["mode_samples_and_fits"]+=p.evaluations;cases+=1;guard()
    print("MODE",c.tov.compactness,eta,L,n,m,sgn,weighting,z.kappa,z.residual,z.evidence["max_offgrid_residual"],max(z.evidence["omitted_angular_residual"].values()),z.character["root_status"],flush=True)
    return z
def ov(a,b,c):
    counts["overlap_samples"]+=len(a.profile["x"]);guard();return profile_overlap(a,b,c)
def ref_mass(c):
    b=c.tov;R=b.radius_km
    def f(x):
        counts["rest_mass_quadrature"]+=1;guard()
        q=b.state_at_radius(float(x*R));rho=q.epsilon-q.pressure
        return 4*math.pi*R**3*x*x*math.exp(q.Lambda)*rho
    mb,u=quad(f,0.,1.,epsrel=2e-10,epsabs=1e-10)
    return dict(baryon_mass_geom_km=mb,baryon_mass_msun=convert(mb,"gravitational_mass","geom_km","M_sun_nominal"),quadrature_error_geom_km=u)
def direct_newtonian():
    # Independent exact polynomial residual; m=l=2, U=x^3, no h/W/V.
    # At l=4 the potentially nonzero omitted axial curl also vanishes.
    from fractions import Fraction as F
    k=F(2,3);q2=F(1,7)
    return dict(theta_phi_coefficient=str(6*k-4),rtheta_coefficient=str(2*k*3-4*q2*3+2*(4+6*(q2-1))),
        omitted_l4_coefficient=str(-2*3+3*2),kappa=str(k),scope="exact Newtonian r solution including omitted harmonic, not a finite-C mode")
def main():
    global cases
    t=time.monotonic();weak=make(M["model"]["weak_h"]);table=make(M["model"]["table_h"])
    out=dict(schema="ns_cowling.full_gr.G21.audit.v1",matrix_sha256=digest("specs/full_gr/rotating_mode_matrix.json"),
       source_sha256=digest("python_frontend/compose_modes/rotating_modes.py"),G20_source_sha256=digest("python_frontend/compose_modes/slow_rotation.py"),
       native_sha256=native.sha256,G20_native_sha256=rot_native.sha256,newtonian_exact=direct_newtonian(),models={})
    z=M["targets"];eta=M["spins_eta"][0];L=M["l_cutoffs"][-1];n=M["degrees"][-1]
    fine={}
    for name,c in (("weak",weak),("table",table)):
        br=M["r_brackets"][name];i_br=M["i_brackets"][name]
        base=run(c,eta,L,n,br,check_native=True);fine[name]=base
        cuts=[run(c,eta,ll,n,br) for ll in M["l_cutoffs"][:-1]]+[base]
        degs=[run(c,eta,L,nn,br) for nn in M["degrees"][:-1]]+[base]
        spins=[base]+[run(c,s,L,n,br) for s in M["spins_eta"][1:]]
        # Two alternate controls on same physical pencil. Residual weights are
        # not independent physical references.
        alt=run(c,eta,L,n,br,weighting="column_row")
        mirrored=run(c,eta,L,n,[-br[1],-br[0]],m=-2)
        reversed_spin=run(c,eta,L,n,br,sgn=-1)
        secondary=run(c,eta,L,n,i_br,check_native=True)
        secondary_refine=run(c,eta,L,M["degrees"][1],i_br)
        zero=zero_frequency_sector(c.tov,"equilibrated",mesh=32);counts["zero_constraints"]+=32;cases+=1
        omega0=None
        try:RotatingModeProblem(at(c,0.,order=0),2,"axial_led",L,1)
        except ModeError as e:omega0=str(e)
        wrong_order=None
        try:RotatingModeProblem(at(c,eta,order=2),2,"axial_led",L,3)
        except ModeError as e:wrong_order=str(e)
        out["models"][name]=dict(background=c.tov.summary(),coefficient_identity=c.identity,rotation_controls=c.controls,
           reference_mass=ref_mass(c),frame_dragging=dict(center=c.fields(0.)["w"],surface=c.fields(1.)["w"],I=c.inertia*c.tov.radius_km**3),
           r_anchor=asdict(base),cutoffs=[asdict(x) for x in cuts],degrees=[asdict(x) for x in degs],spins=[asdict(x) for x in spins],
           alternate_weighting=asdict(alt),mirrored=asdict(mirrored),reversed_spin=asdict(reversed_spin),secondary=asdict(secondary),secondary_refine=asdict(secondary_refine),
           overlap=dict(cutoffs=[ov(base,x,c) for x in cuts],degrees=[ov(base,x,c) for x in degs],spins=[ov(base,x,c) for x in spins],alternate=ov(base,alt,c),secondary=ov(secondary,secondary_refine,c),cross_branch=ov(base,secondary,c)),
           zero=dict(spherical_constraint=asdict(zero),finite_frequency_request=omega0,higher_order_request=wrong_order),
           accuracy=dict(radial_kappa_relative=abs(degs[-2].kappa/base.kappa-1),angular_kappa_relative=abs(cuts[-2].kappa/base.kappa-1),
              alternate_weighting_relative=abs(alt.kappa/base.kappa-1),spin_ratio_variation=max(abs(x.kappa/base.kappa-1) for x in spins),
              omitted_angular_residual=max(base.evidence["omitted_angular_residual"].values()),next_spin_order=None,radiation_error=None,
              scope="finite discretization indicators only; O3 and radiative errors unmeasured"))
    sing=[]
    for nmesh in M["singular_mesh"]:
        s=singular_axial_pencil(table,2,2,nmesh);counts["singular_FE_samples"]+=s["evaluations"];cases+=1
        print("SINGULAR",nmesh,s["inside_count"],s["band"],"last",s["roots"][-1],flush=True);sing.append(s)
    out["singular_axial"]=sing
    b=out["models"]["table"];q=M["model"]["table"];R=b["background"]["radius_km"];C=b["background"]["compactness"]
    ref=dict(model="LAF rest-mass n1; scale K chosen using reported R; C matched",geometry_relative=dict(R=abs(R/q["R_km"]-1),C=abs(C/q["compactness"]-1),M=abs(b["background"]["mass_msun"]/q["M_msun"]-1),Mb=abs(b["reference_mass"]["baryon_mass_msun"]/q["baryon_mass_msun"]-1)),
        kappa_r_reference=q["kappa_r"],kappa_r_relative=abs(fine["table"].kappa/q["kappa_r"]-1),kappa_i_reference=q["kappa_i"],kappa_i_relative=abs(b["secondary"]["kappa"]/q["kappa_i"]-1),
        eigenfunction_reference="BLOCKED_REFERENCE: Table IV frequency only; Fig3/4 profiles are at C=.15, not C=.165; PDF screenshot cache miss, no numerical same-model arrays acquired",
        reference_rounding_halfwidth=.00005,scope="compare published values without claiming printed-digit agreement or full independent profile validation")
    out["reference_comparison"]=ref
    def finite_good(v):
        return v["character"]["root_status"]=="LOCAL_NEAR_ZONE_CANDIDATE" and v["evidence"]["max_offgrid_residual"]<z["local_row_residual"] and max(abs(x) for x in v["evidence"]["surface_matching"].values())<z["bc_abs"]
    w=out["models"]["weak"];rr=w["r_anchor"];rt=b["r_anchor"]
    mirror=max(abs(v["r_anchor"]["kappa"]+v["mirrored"]["kappa"]) for v in out["models"].values())
    spinrev=max(abs(v["r_anchor"]["kappa"]-v["reversed_spin"]["kappa"]) for v in out["models"].values())
    out["checks"]=dict(newtonian_limit=abs(rr["kappa"]-2/3)<z["weak_kappa_abs"] and rr["weights"]["A2"]>.99 and finite_good(rr) and all(out["newtonian_exact"][k]=="0" for k in ("theta_phi_coefficient","rtheta_coefficient","omitted_l4_coefficient")),
      sign_mirror=mirror<1e-7 and spinrev<1e-12,weak_profile_L2=float(np.linalg.norm(np.array(rr["profile"]["U2"])-np.array(rr["profile"]["x"])**3)/np.linalg.norm(np.array(rr["profile"]["x"])**3)),
      same_model_geometry=max(ref["geometry_relative"].values())<z["geometry_relative"],table_r_reference_target=ref["kappa_r_relative"]<z["reference_relative"],
      table_secondary_reference_target=ref["kappa_i_relative"]<z["reference_relative"],hybrid_nonzero=sum(rt["weights"].get(k,0.) for k in rt["weights"] if k.startswith("P"))>1e-6,
      native_residual=all(v["r_anchor"]["evidence"]["native_check"]["max_absolute_delta"]<z["native_abs"] for v in out["models"].values()),
      finite_r_rows=all(finite_good(v["r_anchor"]) for v in out["models"].values()),
      finite_cutoff_and_radial=all(v["accuracy"]["radial_kappa_relative"]<z["radial_relative"] and v["accuracy"]["angular_kappa_relative"]<z["cutoff_relative"] and v["accuracy"]["omitted_angular_residual"]<z["tail_row_residual"] and min(v["overlap"]["cutoffs"]+v["overlap"]["degrees"])>z["profile_overlap"] for v in out["models"].values()),
      singular_disposition=all(s["inside_count"]>0 and all(r["status"]=="SINGULAR_UNRESOLVED" for r in s["roots"] if r["inside_singular_band"]) for s in sing),
      canonical_sign_and_unmeasured_rate=all(v["r_anchor"]["character"]["canonical_energy_sign"]=="NEGATIVE" and v["r_anchor"]["character"]["kinematic_CFS_candidate"] and v["r_anchor"]["character"]["Imomega_rad_s"] is None and v["r_anchor"]["character"]["flux_outward"] is None for v in out["models"].values()),
      higher_order_comparison=False,same_model_independent_eigenfunction_comparison=False,spherical_finite_frequency_ancestor_continuation=False)
    out["acceptance"]={"AC-G21-01":"PASS_SCOPED" if out["checks"]["newtonian_limit"] and out["checks"]["sign_mirror"] else "PARTIAL_SCOPED",
      "AC-G21-02":"PARTIAL_SCOPED","AC-G21-03":"PARTIAL_SCOPED",
      "AC-G21-04":"PASS_SCOPED" if out["checks"]["canonical_sign_and_unmeasured_rate"] else "PARTIAL_SCOPED"}
    out["usage"]=dict(cases=cases,counts=counts,total_counted=sum(counts.values()),seconds=time.monotonic()-t,
      scope="TOV/Hartle point and quadrature, actual sampled mode grids, native points, fits, overlap/FE points; not scalar linear algebra operations; pilot runs separate")
    A.joinpath("finite_audit.json").write_text(json.dumps(plain(out),indent=2,allow_nan=False)+"\n")
    print("CHECKS",out["checks"],out["acceptance"],ref,out["usage"],flush=True)
if __name__=="__main__":main()
