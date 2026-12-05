"""Fixed G20 finite campaign. Independent tensor residual and Newtonian oracle.
Evaluate the unexpanded Einstein tensor of the truncated metric, not the
same coefficient ODE residual. Orders measured at fixed interior/exterior points.
"""
import math,os,json,time,hashlib
from pathlib import Path
import numpy as np
from compose_modes.background import solve_background,BackgroundEOS
from compose_modes.radial import KRPolytrope
from compose_modes.slow_rotation import SlowRotationBackground,NativeRotationKernel,RotationError,point_rhs,q_at,vacuum_basis,C_KM
from compose_modes.api import plain
from compose_cowling._run_io import digest
A=Path("artifacts/full_gr/G20")
native=NativeRotationKernel(os.environ["G20_NATIVE_KERNEL"])
MAX=200000
counts=dict(tov=0,rotation=0,tensor_metric_points=0,point_parity=0,profile_points=0,additional_evaluations=0);cases=0
def cap():return MAX-sum(counts.values())
def guard():assert cap()>=0
def build(h,step=.003,rtol=1e-11):
    b=solve_background(KRPolytrope(100.,1.),central_h=h,max_step_h=step,rtol=rtol,max_evaluations=cap())
    counts["tov"]+=b.nfev;guard();return b
def rot(b,center,step,rtol,n=native):
    c=SlowRotationBackground.solve(b,center_fraction=center,step=step,rtol=rtol,native=n,max_evaluations=cap())
    counts["rotation"]+=c.evaluations;guard();return c
def info(c):
    b=c.tov;C=b.compactness;R=b.radius_km;I=c.inertia;dM,K,hc=c.exterior_coefficients;f=c.fields(1.)
    Q=I*I/C+8/5*K*C**3*(1/C-1)**3
    counts["profile_points"]+=65;guard()
    return dict(identity=c.identity,background=b.summary(),controls=c.controls,
        matching=c.matching,evaluations=c.evaluations,I_geom_km3=I*R**3,I_integral_geom_km3=c.inertia_integral*R**3,
        I_over_MR2=I/C,dM_over_M_per_eta=dM, Q_oblate_over_Omega2R5_geom=Q,
        xi0_over_R_per_eta=C*f["xi0"],xi2_over_R_per_eta=C*f["xi2"],Rpolar_over_R_correction_per_eta=C*(f["xi0"]+f["xi2"]),
        Req_over_R_correction_per_eta=C*(f["xi0"]-f["xi2"]/2),Q_coefficient=Q,
        dM_alpha2_geom_km=R*dM,K_scaled=K,central_h0=hc,
        field_samples=[dict(x=float(x),**{k:float(v) for k,v in c.fields(float(x)).items()}) for x in np.linspace(0,1,65)])
def spin(c,eta,sign=1):
    a=c.at_spin(float(sign*math.sqrt(eta*c.tov.compactness)*C_KM/c.tov.radius_km))
    return a,dict(identity=a.identity,omega_rad_s=a.omega_rad_s,eta=eta,alpha=a.alpha,mass_geom_km=a.mass_geom_km,
        J_geom_km2=a.J_geom_km2,Q_oblate_geom_km3=a.Q_oblate_geom_km3,surface=a.surface,error_budget=a.error_budget)

def tensor_residual(a,x,theta,h):
    """Independent 5-point metric differentiation in (ct/R,x,theta,phi).
    Riemann convention R^a_bcd = d_c Gamma^a_db - d_d Gamma^a_cb + ... .
    No use of point_rhs to evaluate curvature. Compare exact algebraic
    stress from normalized circular u with Eulerian Taylor e,p.
    """
    R=a.tov.radius_km;scale=np.diag([1,1,1/R,1/R]); cache={}
    def metric(i,j):
        key=(i,j)
        if key not in cache:
            g=a.evaluate(float((x+i*h)*R),float(theta+j*h))["metric"]
            cache[key]=scale@g@scale;counts["tensor_metric_points"]+=1;guard()
        return cache[key]
    g=metric(0,0);gi=np.linalg.inv(g)
    dg=np.zeros((4,4,4));ddg=np.zeros((4,4,4,4))
    w={-2:1/12,-1:-2/3,1:2/3,2:-1/12}
    v={-2:-1/12,-1:4/3,0:-2.5,1:4/3,2:-1/12}
    for axis in (1,2):
        def at(i):return metric(i,0) if axis==1 else metric(0,i)
        dg[axis]=sum(c*at(i) for i,c in w.items())/h
        ddg[axis,axis]=sum(c*at(i) for i,c in v.items())/h**2
    ddg[1,2]=ddg[2,1]=sum(c*d*metric(i,j) for i,c in w.items() for j,d in w.items())/h**2
    # G^a_bc = 1/2 g^ad B_dbc and derivatives, first indices are derivative coordinates.
    B=np.empty((4,4,4));dB=np.empty((4,4,4,4))
    for d in range(4):
        for b in range(4):
            for c in range(4):
                B[d,b,c]=dg[b,d,c]+dg[c,d,b]-dg[d,b,c]
                dB[:,d,b,c]=ddg[:,b,d,c]+ddg[:,c,d,b]-ddg[:,d,b,c]
    G=.5*np.einsum("ad,dbc->abc",gi,B)
    dgi=-np.einsum("ab,kbc,cd->kad",gi,dg,gi)
    dG=.5*(np.einsum("kad,dbc->kabc",dgi,B)+np.einsum("ad,kdbc->kabc",gi,dB))
    ric=np.empty((4,4))
    for b in range(4):
        for d in range(4):
            ric[b,d]=sum(dG[i,i,b,d]-dG[d,i,b,i]+sum(G[i,i,j]*G[j,b,d]-G[i,d,j]*G[j,b,i] for j in range(4)) for i in range(4))
    ein=ric-.5*g*np.einsum("ab,ab",gi,ric)
    state=a.evaluate(float(x*R),float(theta))["matter"];counts["additional_evaluations"]+=1;guard()
    e=state["epsilon_geom_km2"]*R**2;p=state["pressure_geom_km2"]*R**2
    vel=np.array([1.,0.,0.,a.alpha]);norm=-vel@g@vel
    if x<1:
        assert norm>0 and e>0
        uc=g@vel/math.sqrt(norm);T=(e+p)*np.outer(uc,uc)+p*g
    else:T=np.zeros((4,4))
    E=gi@(ein-8*math.pi*T)
    return E

def main():
    global cases
    begin=time.monotonic();out=dict(schema="ns_cowling.full_gr.G20.audit.v1",source_sha256=digest("python_frontend/compose_modes/slow_rotation.py"),
        native_sha256=native.sha256,matrix_sha256=digest("specs/full_gr/slow_rotation_matrix.json"),scope="smooth fixed-central-density n=1 KR, finite residual samples, independent Newtonian limit, no nonlinear 2D certification")
    M=json.loads(Path("specs/full_gr/slow_rotation_matrix.json").read_text())
    h=KRPolytrope(100.,1.).central_h_from_density(3.);b=build(h)
    out["tov"]=b.summary();cases+=1
    rs=[]
    for ctl in M["refinements"]:
        c=rot(b,**ctl);rs.append(c);cases+=1
    out["refinements"]=[info(c) for c in rs]
    c=rs[-1]
    py=rot(b,**M["refinements"][-1],n=None);cases+=1
    out["python_native"]=dict(reference=info(py),relative_I=abs(py.inertia/c.inertia-1),max_ext_delta=float(max(abs(np.array(py.exterior_coefficients)-c.exterior_coefficients))))
    # Direct point parity on actual solution states.
    parity=[]
    for x in (.01,.1,.3,.6,.9,1.):
        q=q_at(b,x);y=c.raw(x);u=point_rhs(x,q,y);v=native.rhs(x,q,y);counts["point_parity"]+=2
        parity.append(float(np.max(abs(u-v)/np.maximum(1.,abs(u)))))
    out["point_parity"]=parity
    coeffkeys=["I_over_MR2","dM_over_M_per_eta","Q_coefficient","xi0_over_R_per_eta","xi2_over_R_per_eta"]
    ref=out["refinements"][-1];deltas=[{k:abs(v[k]/ref[k]-1) for k in coeffkeys} for v in out["refinements"][:-1]]
    out["discretization"]=dict(relative_to_fine=deltas,scope="finite center cut, maximum step and tolerance refinement; not spin truncation")
    z,zero=spin(c,0.);cases+=1
    zeroerr=[]
    for x in (0.,.1,.4,.8,1.,1.4,3.):
        r=x*b.radius_km;q=b.state_at_radius(r,side="interior" if x==1 else None);v=z.evaluate(r,1.1,side="interior" if x==1 else None)
        expect=np.diag([-math.exp(2*q.Phi),math.exp(2*q.Lambda),r*r,r*r*math.sin(1.1)**2])
        counts["additional_evaluations"]+=1;guard()
        zeroerr.append(max(np.max(abs(v["metric"]-expect)),abs(v["matter"]["epsilon_geom_km2"]-q.epsilon),abs(v["matter"]["pressure_geom_km2"]-q.pressure)))
    out["zero"]=dict(result=zero,max_error=float(max(zeroerr)))
    spins=[];objects=[]
    for eta in M["spin_eta"]:
        # Strict .04 and tolerance .002 screen can reject if large corrections.
        s,v=spin(c,eta);neg,nv=spin(c,eta,-1);cases+=2
        assert s.J_geom_km2==-neg.J_geom_km2 and s.mass_geom_km==neg.mass_geom_km and s.surface==neg.surface and s.Q_oblate_geom_km3==neg.Q_oblate_geom_km3
        v["negative"]=nv;spins.append(v);objects.append(s)
    out["spins"]=spins
    # Tensor truncation order from exact nonlinear residual of truncated metric.
    # Remove the static FD bias; parity-projected odd/even residual.
    pts=[]
    for x,theta in M["tensor_points"]:
        steps=[]
        for dh in M["tensor_steps"]:
            E0=tensor_residual(z,x,theta,dh);rows=[]
            for a in objects:
                neg=a.coefficients.at_spin(-a.omega_rad_s)
                Ep=tensor_residual(a,x,theta,dh);Em=tensor_residual(neg,x,theta,dh)
                odd=(Ep-Em)/2;even=(Ep+Em)/2-E0
                rows.append(dict(eta=a.eta,odd_norm=float(np.linalg.norm(odd)),even_norm=float(np.linalg.norm(even)),odd=odd.tolist(),even=even.tolist()))
            steps.append(dict(dh=dh,static_norm=float(np.linalg.norm(E0)),rows=rows))
        rows=steps[-1]["rows"];orders={}
        for k in ("odd_norm","even_norm"):
            orders[k]=[math.log(rows[i][k]/rows[i+1][k],2) for i in range(2)]
        floor=[dict(odd=float(np.linalg.norm(np.array(a["odd"])-v["odd"])),even=float(np.linalg.norm(np.array(a["even"])-v["even"]))) for a,v in zip(steps[0]["rows"],steps[1]["rows"])]
        pts.append(dict(x=x,theta=theta,steps=steps,orders=orders,step_difference=floor))
    out["einstein_residual"]=pts
    # Independent Newtonian n=1 rotating enthalpy solution.
    exact=dict(I_over_MR2=2/3-4/math.pi**2,dM_over_M_per_eta=2/3-2/math.pi**2,
        Q_coefficient=5/math.pi**2-1/3,xi0_over_R_per_eta=2/math.pi**2,xi2_over_R_per_eta=-5/math.pi**2,
        Rpolar_over_R_correction_per_eta=-3/math.pi**2,Req_over_R_correction_per_eta=4.5/math.pi**2)
    weak=[]
    for hc in M["weak_h"]:
        wb=build(hc,step=hc/50,rtol=1e-12);wc=rot(wb,.001,.01,2e-11)
        cases+=2;v=info(wc);v["relative_error"]={k:abs(v[k]/val-1) for k,val in exact.items()};weak.append(v)
    out["newtonian_reference"]=dict(exact=exact,rows=weak,scope="independently derived Newtonian n=1 hydrostatic rotating perturbation, not 2D GR at finite compactness")
    try:c.at_spin(C_KM/b.radius_km);raise AssertionError("high spin accepted")
    except RotationError as e:out["high_spin_rejection"]=str(e)
    # Independent variation of the zeroth-order TOV discretization, at same h_c.
    bb=build(h,step=.0015,rtol=2e-12);cc=rot(bb,**M["refinements"][-1]);cases+=2
    br=info(cc);out["background_refinement"]=dict(reference=br,relative={k:abs(br[k]/ref[k]-1) for k in coeffkeys},
        relative_R=abs(bb.radius_km/b.radius_km-1),relative_M=abs(bb.mass_geom_km/b.mass_geom_km-1))
    t=M["targets"]
    out["checks"]={
      "AC-G20-01":max(zeroerr)<1e-12 and all(s["J_geom_km2"]==-s["negative"]["J_geom_km2"] and s["Q_oblate_geom_km3"]==s["negative"]["Q_oblate_geom_km3"] for s in spins),
      "AC-G20-02":all(max(abs(x) for x in k.matching.values())<t["matching"] and abs(k.inertia_integral/k.inertia-1)<t["inertia_integral_relative"] for k in rs),
      "AC-G20-03":all(t["tensor_odd_order"][0]<=x<=t["tensor_odd_order"][1] for p in pts for x in p["orders"]["odd_norm"]) and all(t["tensor_even_order"][0]<=x<=t["tensor_even_order"][1] for p in pts for x in p["orders"]["even_norm"]) and all(e[k]/r[k+"_norm"]<t["tensor_fd_error_fraction"] for p in pts for r,e in zip(p["steps"][-1]["rows"],p["step_difference"]) for k in ("odd","even")) and max(v for d in deltas for v in d.values())<t["refinement_relative"] and max(out["background_refinement"]["relative"].values())<t["refinement_relative"],
      "AC-G20-04":max(weak[-1]["relative_error"].values())<t["weak_relative_final"] and all(weak[-1]["relative_error"][k]<weak[0]["relative_error"][k] for k in exact) and out["high_spin_rejection"]=="APPROXIMATION_OUT_OF_RANGE"
    }
    out["usage"]=dict(cases=cases,counts=counts,total_counted=sum(counts.values()),seconds=time.monotonic()-begin,scope="TOV RHS and rotation RHS/quadrature, sampled metric/profile/point checks; not every internal scalar arithmetic operation")
    # write raw evidence prior to claim checks
    A.joinpath("finite_audit.json").write_text(json.dumps(plain(out),indent=2,allow_nan=False)+"\n")
    print("refinement",deltas,"I parity",out["python_native"]["relative_I"],flush=True)
    print("weak",[(w["background"]["compactness"],w["relative_error"]) for w in weak],flush=True)
    print("tensor",[(p["x"],p["orders"],p["step_difference"]) for p in pts],flush=True)
    print("I",ref["I_over_MR2"],"dM",ref["dM_over_M_per_eta"],"Q",ref["Q_coefficient"],"xi",ref["xi0_over_R_per_eta"],ref["xi2_over_R_per_eta"],flush=True)
    print("usage",out["usage"],"checks",out["checks"],flush=True)
    assert all(out["checks"].values())
if __name__=="__main__":main()
