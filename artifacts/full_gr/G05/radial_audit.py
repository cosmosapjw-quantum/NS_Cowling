"""Bounded G05 scientific campaign. Run with one BLAS/OpenMP worker."""
import json, math, os, platform, sys, time
from pathlib import Path
from functools import lru_cache
import numpy as np
import scipy
import mpmath as mp
from scipy.optimize import brentq, minimize_scalar
from scipy.linalg import eigh
from compose_modes.radial import KRPolytrope, RadialProblem, NativeRadialKernel, solve_radial, RadialError
from compose_modes.background import solve_background, BackgroundEOS
from compose_modes.material import MaterialModel

OUT=Path(__file__).with_name("radial_audit.json")
kernel=NativeRadialKernel(os.environ["G05_NATIVE_KERNEL"])
eos=KRPolytrope(100.,1.)
counts={"background_rhs":0,"radial_rhs":0,"quadrature_points":0,"cases":0}
cap=200000
started=time.monotonic()
def check_budget():
    assert sum(counts[k] for k in ("background_rhs","radial_rhs","quadrature_points"))<=cap,counts
    assert counts["cases"]<=64,counts
    assert time.monotonic()-started<7200
def remaining():
    return cap-sum(counts[k] for k in ("background_rhs","radial_rhs","quadrature_points"))
def background(e,h,**kw):
    kw.setdefault("max_step_h",.015)
    b=solve_background(e,central_h=h,max_evaluations=remaining(),**kw)
    counts["background_rhs"]+=b.nfev
    counts["cases"]+=1
    check_budget()
    return b
def kr(rho,**kw):
    return background(eos,eos.central_h_from_density(rho),**kw)
def solve(b,n=2,mesh=96,closure="equilibrated",**kw):
    p=RadialProblem(b,closure,native_kernel=kernel)
    modes=solve_radial(p,(-.5*p.scale,8*p.scale),n,mesh=mesh,budget=remaining()-4*mesh,**kw)
    counts["quadrature_points"]+=4*mesh
    counts["radial_rhs"]+=p.evaluations
    check_budget()
    return [m.as_dict() for m in modes]
def phase(b,lam,**kw):
    p=RadialProblem(b,"equilibrated",native_kernel=kernel)
    v=p.phase(lam,budget=remaining(),**kw)
    counts["radial_rhs"]+=p.evaluations;check_budget()
    return v
def matrix(b,N,n=2):
    p=RadialProblem(b,"equilibrated")
    assert remaining()>=4*N
    a,nodes,res=p.matrix(N,n)
    counts["quadrature_points"]+=4*N;check_budget()
    return dict(mesh=N,lambda_values=a.tolist(),nodes=nodes,residuals=res)
def root(b,n,v,**kw):
    width=max(.008,.02*abs(v))
    return brentq(lambda lam:phase(b,lam,**kw)-n*math.pi,v-width,v+width,xtol=2e-11)
def lam(m):return m["residuals"]["lambda_dimensionless"]
def main():
    fixture=json.loads(Path(__file__).with_name("kr_a18_fixture.json").read_text())
    data=dict(schema="ns_cowling.full_gr.G05.audit.v1",source_fixture=fixture,
        native_sha256=kernel.sha256,versions=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__,platform=platform.platform()),
        cases=[],checks={})
    stars={}
    for row in fixture["rows"]:
        rho=row["rho_1e15_g_cm3"];b=kr(rho);stars[rho]=b
        ms=solve(b)
        direct=[]
        for m in ms:
            p=RadialProblem(b,"equilibrated",native_kernel=kernel)
            direct.append(p.direct_shoot(lam(m),budget=remaining()))
            counts["radial_rhs"]+=p.evaluations;check_budget()
        fs=[m["frequency_khz"] for m in ms]
        tau=1000/ms[0]["growth_rate"] if ms[0]["growth_rate"] else None
        errs=[abs(f-r) if f is not None and r is not None else None for f,r in zip(fs,row["f_khz"])]
        tol=fixture["comparison_tolerance"]
        ok=(abs(b.radius_km-row["R_km"])<=tol["radius_km_abs"] and abs(b.mass_msun-row["M_msun"])<=tol["mass_msun_abs"]
            and all(e is None or e<=tol["freq_khz_abs"] for e in errs)
            and ((tau is None and row["tau_ms"] is None) or (tau is not None and row["tau_ms"] is not None and abs(tau/row["tau_ms"]-1)<=tol["tau_rel"])))
        assert ok,(row,fs,tau,errs)
        data["cases"].append(dict(rho=rho,M=b.mass_msun,R=b.radius_km,modes=ms,direct=direct,tau_ms=tau,frequency_abs_errors_khz=errs,source_comparison=ok))
    b=background(BackgroundEOS.from_material(MaterialModel.analytic(),completion="declared_analytic_to_zero"),.15)
    ms=solve(b)
    direct=[]
    for m in ms:
        p=RadialProblem(b,"equilibrated",native_kernel=kernel);direct.append(p.direct_shoot(lam(m),budget=remaining()))
        counts["radial_rhs"]+=p.evaluations;check_budget()
    data["analytic"]=dict(M=b.mass_msun,R=b.radius_km,modes=ms,direct=direct)
    data["frozen_fundamental"]=solve(b,n=0,mesh=64,closure="frozen")[0]
    data["checks"]["AC-G05-01"]=all(all(d["node_count"]==i and d["match_relative"]<2e-5 and abs(lam(m)-m["residuals"]["matrix_lambda"])/max(abs(lam(m)),.05)<.005
           for i,(d,m) in enumerate(zip(c["direct"],c["modes"]))) for c in data["cases"]+[data["analytic"]])
    data["checks"]["AC-G05-02"]=all(c["source_comparison"] for c in data["cases"])
    print("benchmark and direct checks",data["checks"],counts,flush=True)

    # Independent center, surface, precision and FE mesh ladders at fixed equilibrium.
    b=stars[3.0];base=data["cases"][0]["modes"];v=lam(base[0])
    ladders=[matrix(b,N) for N in (48,96,192)]
    refine={}
    for label,kw in {"center_half":{"center_fraction":5e-4},"surface_half":{"surface_fraction":5e-6},"surface_double":{"surface_fraction":2e-5},"tight_rtol":{"rtol":2e-10}}.items():
        refine[label]=root(b,0,v,**kw)
    p=RadialProblem(b,"equilibrated")
    K,M=p.assemble(24,2);counts["quadrature_points"]+=96;check_budget()
    fixed=eigh(K,M,subset_by_index=[0,2],driver="gvx")[0].tolist()
    hp={}
    for digits in (40,80):
        with mp.workdps(digits):
            k=mp.matrix(K.tolist());m=mp.matrix(M.tolist());L=mp.cholesky(m);inv=L**-1
            vals=mp.eigsy(inv*k*inv.T,eigvals_only=True)
            hp[str(digits)]=[mp.nstr(vals[i],digits-5) for i in range(3)]
    # A deliberately wrong Dirichlet zeta=0 at a finite pressure boundary.
    physical=phase(b,v,surface_fraction=.005)
    wrong=phase(b,v,surface_fraction=.005,wrong_surface=True)
    gamma_effect=lam(data["frozen_fundamental"])-lam(data["analytic"]["modes"][0])
    data["refinement"]=dict(mesh=ladders,phase_base=v,phase_perturbed=refine,
        fixed_matrix_precision=dict(binary64=fixed,mp_values=hp,scope="same assembled binary64 matrix; not high precision continuum or TOV"),
        mutation=dict(physical_phase=physical,wrong_dirichlet_phase=wrong,frozen_minus_equilibrated_lambda=gamma_effect))
    data["checks"]["AC-G05-04"]=(
      all(abs(refine[k]-v)<2e-5 for k in refine)
      and all(abs(ladders[2]["lambda_values"][i]-lam(base[i]))<=abs(ladders[0]["lambda_values"][i]-lam(base[i]))+1e-8 for i in range(3))
      and all(abs(float(hp["80"][i])-fixed[i])<1e-7 for i in range(3))
      and abs(wrong-physical)>1e-5 and abs(gamma_effect)>1e-6)
    print("refinement",data["refinement"],counts,flush=True)

    # Independent Newtonian Lane-Emden n=1 equilibrium and radial coefficient limit.
    class NewtonianOracle(RadialProblem):
        def coeff(self,q):
            x=q.r_km/self.R
            s=np.sin(np.pi*x)/(np.pi*x)
            mf=(np.sin(np.pi*x)-np.pi*x*np.cos(np.pi*x))/np.pi
            return s*s/x**2,4*s*mf/x**5,s/x**2
    weak=[]
    for rho in (.02,.002):
        b=kr(rho)
        p=RadialProblem(b,"equilibrated")
        C=p.background.mass_geom_km/b.radius_km if hasattr(b,"mass_geom_km") else b.compactness
        vals=matrix(b,96)["lambda_values"]
        oracle=NewtonianOracle(b,"equilibrated")
        nv=oracle.matrix(96,2)[0].tolist();counts["quadrature_points"]+=384;check_budget()
        err=max(abs(vals[i]/C/nv[i]-1) for i in range(3))
        weak.append(dict(rho=rho,R=b.radius_km,C=C,lambda_over_C=[v/C for v in vals],newtonian=nv,max_relative=err,
            newtonian_radius=math.sqrt(math.pi*100/2)))
    data["newtonian"]=weak
    data["checks"]["newtonian"]=weak[-1]["max_relative"]<.02 and weak[-1]["max_relative"]<weak[0]["max_relative"] and abs(weak[-1]["R"]/weak[-1]["newtonian_radius"]-1)<.01
    print("Newtonian",weak,counts,flush=True)

    # Turnover: first find M maximum from equilibrium only; separately root phase at lambda=0.
    turns=[]
    for level in (0,1):
        opt=dict(rtol=1e-10 if level==0 else 2e-12,atol=1e-12 if level==0 else 2e-14,max_step_h=.015 if level==0 else .01)
        @lru_cache(maxsize=32)
        def B(rho):return kr(float(rho),**opt)
        res=minimize_scalar(lambda rho:-B(rho).mass_msun,bounds=(5.60,5.72),method="bounded",options=dict(xatol=1e-6))
        phkw=dict(center_fraction=1e-3 if level==0 else 5e-4,surface_fraction=1e-5 if level==0 else 5e-6,rtol=2e-8 if level==0 else 2e-10)
        r=brentq(lambda rho:phase(B(rho),0.,**phkw),5.65,5.7,xtol=1e-7)
        b=B(float(res.x));neutral=solve(b,n=0,mesh=96,**phkw)[0]
        turns.append(dict(level=level,rho_mass_max=float(res.x),rho_zero=r,mass=b.mass_msun,delta_rho=r-float(res.x),neutral=neutral))
        print("turn",turns[-1],counts,flush=True)
    gap=abs(turns[1]["delta_rho"])
    resolution=max(abs(turns[1]["rho_mass_max"]-turns[0]["rho_mass_max"]),abs(turns[1]["rho_zero"]-turns[0]["rho_zero"]),1e-6)
    data["turning_point"]=dict(levels=turns,observed_density_resolution=resolution,final_gap=gap)
    data["checks"]["AC-G05-03"]=(gap<=max(5*resolution,5e-6) and all(t["neutral"]["stability"]=="NEUTRAL_UNRESOLVED" for t in turns) and data["cases"][-1]["modes"][0]["omega2"]<0)
    data["usage"]=dict(counts=counts,total_operator_and_quadrature_evaluations=sum(counts[k] for k in ("background_rhs","radial_rhs","quadrature_points")),seconds=time.monotonic()-started)
    data["checks"]={k:bool(v) for k,v in data["checks"].items()}
    OUT.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    print("FINAL",data["checks"],data["usage"],flush=True)
    assert all(data["checks"].values()),data["checks"]
if __name__=="__main__":main()
