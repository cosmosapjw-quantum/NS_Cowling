"""G12 finite conditioning campaign. All errors empirical."""
import os,sys,time,math,json,importlib.util
from pathlib import Path
from dataclasses import asdict
import numpy as np, scipy
from scipy.integrate import solve_ivp
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel
from compose_modes.polar import PolarOperator,NativePolarKernel
from compose_modes.lowfreq import LowFrequencyPolar,NativeLowFrequencyKernel,AllVPolarMatching,ConditionedPolarMatching,zero_frequency_local_constraints
from compose_modes.spectrum import StellarMatching,NativeMatchingKernel
from compose_modes.contours import SpectralWindow
from compose_modes.axial import NativeAxialKernel
from compose_modes.exterior import NativeExteriorKernel,line_distance
from compose_modes.interfaces import LayeredPolar,InterfaceLaw,NativeJunctionKernel
from compose_modes.radial import KRPolytrope,RadialProblem,NativeRadialKernel
from compose_modes.scaled_propagation import AxialBlockMatching,NativeScaledKernel,scaled_radial_phase
from compose_modes.precision_policy import ConditioningPolicy,damping_estimate,solve_with_error_budget,scaled_columns,phase_mesh
from compose_modes.operators import C_KM
from precision_probe import point_probe,local_ivp
A=Path(__file__).parent;start=time.monotonic()
spec=importlib.util.spec_from_file_location("g10_mp",str(A.parent/"G10"/"precision_probe.py"))
g10=importlib.util.module_from_spec(spec);spec.loader.exec_module(g10)
pn=NativePolarKernel(os.environ["G07_NATIVE_KERNEL"]);an=NativeAxialKernel(os.environ["G08_NATIVE_KERNEL"])
en=NativeExteriorKernel(os.environ["G10_NATIVE_KERNEL"]);mn=NativeMatchingKernel(os.environ["G11_NATIVE_KERNEL"])
ln=NativeLowFrequencyKernel(os.environ["G12_LOW_NATIVE"]);sn=NativeScaledKernel(os.environ["G12_SCALED_NATIVE"])
rn=NativeRadialKernel(os.environ["G05_NATIVE_KERNEL"]);jn=NativeJunctionKernel(os.environ["G09_NATIVE_KERNEL"])
policy=ConditioningPolicy();ops=[];usage=dict(cases=0,background_rhs=0,mp_rhs=0,mp_background_samples=0,mp_points=0,mp_exterior_nodes=0,radial_FE_points=0,auxiliary=0)
def used(o):
    if isinstance(o,AxialBlockMatching):return o.used()
    if isinstance(o,StellarMatching):return o._used()
    if isinstance(o,PolarOperator):return o.operator_evaluations
    if isinstance(o,RadialProblem):return o.evaluations
    raise ValueError(type(o))
def counts():return dict(**usage,operator_evaluations=sum(used(o) for o in ops))
def total():return sum(v for k,v in counts().items() if k!="cases")
def check():
    assert total()<=200000 and usage["cases"]<=64 and time.monotonic()-start<7200,counts()
def case():usage["cases"]+=1;check()
def enc(v):
    if isinstance(v,np.ndarray):return enc(v.tolist())
    if isinstance(v,np.generic):return enc(v.item())
    if isinstance(v,complex):return [float(v.real),float(v.imag)]
    if isinstance(v,dict):return {str(k):enc(x) for k,x in v.items()}
    if isinstance(v,(tuple,list)):return [enc(x) for x in v]
    if hasattr(v,"__dataclass_fields__"):return enc(asdict(v))
    return v
def rel(a,b):return float(np.linalg.norm(np.asarray(a)-np.asarray(b))/max(np.linalg.norm(b),1e-300))
def build(eos,h,**kw):
    case();b=solve_background(eos,central_h=h,**kw);usage["background_rhs"]+=b.nfev;check();return b
def cap():return max(1,200000-total()-1000)
def local_check(b):
    y=np.array([.05+.01j,.07,.16,-.09]);out=[]
    for cl in ("equilibrated","frozen_composition"):
        p=LowFrequencyPolar(b,cl,2,native=pn,low_native=ln);ops.append(p)
        q=b.state_at_radius(.3*b.radius_km)
        for w in (.3-.002j,.04592-2e-12j,1e-6,1e-8):
            case();a=point_probe(p,q,w,y,50);z=point_probe(p,q,w,y,80);usage["mp_points"]+=2
            f=p.bulk_low(q,w*C_KM/p.R,y)
            ld=p.bulk(q,w*C_KM/p.R,z["ld_state"])
            row=dict(closure=cl,w=w,mp50=a,mp80=z,native_rhs_error=rel(f["rhs"]*q.r_km,z["rhs"]),
                mp_precision_error=rel(a["rhs"],z["rhs"]),low_V_error=abs(f["V"]-z["V"]),
                LD_V_error=abs(ld["V"]-z["V"]),denominator=native_den(p,q),physical_state=y)
            out.append(row);check()
    zero=[];ivps=[]
    for cl,w in (("equilibrated",0.),("frozen_composition",.04592-2e-12j)):
        p=LowFrequencyPolar(b,cl,2,low_native=ln);ops.append(p);case()
        q=b.state_at_radius(.3*b.radius_km);a=zero_frequency_local_constraints(p,q,y);zero.append(dict(closure=cl,**a))
        if cl=="equilibrated":
            a0=p.bulk_low(q,0.,y);at=p.bulk_low(q,1e-8*C_KM/p.R,y)
            zero[-1]["finite_limit_error"]=rel(at["rhs"],a0["rhs"])
        else:
            try:p.bulk_low(q,0.,y)
            except ValueError as ex:zero[-1]["rejected"]=str(ex)
        def fun(x,z):
            q=b.state_at_radius(float(x*p.R));return p.bulk_low(q,w*C_KM/p.R,z)["rhs"]*p.R
        a=solve_ivp(fun,(.2,.35),y,method="DOP853",rtol=2e-12,atol=2e-14,max_step=.005)
        assert a.success
        v=[]
        for steps,dps,chart in ((32,40,"low"),(128,70,"low"),(128,70,"ld")) if w else ((32,40,"low"),(128,70,"low")):
            case();z=local_ivp(p,w,y,.2,.35,steps,dps,chart);usage["mp_rhs"]+=z["counted_rhs"];usage["mp_background_samples"]+=z["background_samples"]
            v.append(dict(**z,error_to_adaptive=rel(z["state"],a.y[:,-1])));check()
        ivps.append(dict(closure=cl,w=w,adaptive_state=a.y[:,-1],mp=v))
    return dict(points=out,zero=zero,ivps=ivps)
def native_den(p,q):
    x,u,e,*_=p.q(q);return (p.ell-1)*(p.ell+2)/2+3*u-4*math.pi*x*x*e
def polar_op(b,k,r,cls=AllVPolarMatching,closure="equilibrated",**kw):
    win=SpectralWindow(k,r,ell=2,parity="polar")
    opt=dict(closure=closure,polar_native=pn,exterior_native=en,matching_native=mn,
        method="compactified_collocation",rtol=2e-8,step=.05,center=.0015,surface=2e-4,match=.45,
        angle=math.pi/2,collocation_points=112,collocation_scale=20. if k.real<.03 else None,max_operator=cap())
    opt.update(kw)
    if cls is not StellarMatching:opt["low_native"]=ln
    o=cls(b,win,**opt);ops.append(o);return o
def polish(o,seed,*,h=1e-6,tol=3e-13,max_iter=3):
    # Fixed forward derivative, then chord steps close to the independently
    # localized seed. Always evaluate the corrected state (even below the
    # requested tolerance) so tiny imaginary shifts are not rounded to zero
    # by the real-frequency stopping criterion. Report final indicator.
    z=complex(seed);rows=[];f=o.determinant(z)
    D=(o.determinant(z+h)-f)/h
    assert np.isfinite(D) and abs(D)>0
    for i in range(max_iter):
        delta=f/D
        rows.append(dict(k=z,det=f,derivative=D,correction=delta,h=h))
        z-=delta
        f=o.determinant(z);check()
        if abs(f/D)<=tol:break
    v=o.residual(z);check()
    return dict(k=z,trace=rows,residual=v,controls=o.controls,
        correction_indicator=float(abs(f/D)),final_det=f,derivative=D,
        status="LOCAL_ROOT_REFINED" if abs(f/D)<=tol else "LOCAL_ROOT_REFINEMENT_INCOMPLETE",
        scope="local locator, chord error indicator; no new count or family assignment")
def roundoff_indicator(o,k,h):
    A=o.matching_matrix(k);sc=np.linalg.norm(A,axis=0);B=A/sc
    U,S,Vh=np.linalg.svd(B)
    # Hold column scales fixed across derivative samples.
    Ap=(o.matching_matrix(k+h)-A)/h/sc
    slope=abs(np.vdot(U[:,-1],Ap@Vh[-1].conj()))
    floor=64*np.finfo(float).eps*S[0]/max(slope,1e-300)
    return dict(k_floor=float(floor),slope=float(slope),safety_factor=64.,
        singular_values=S,scope="heuristic first-order backward-error amplification")
def overlap(b):
    rows=[]
    # One counted G11 root, a second exploratory higher-frequency root.
    for k in (.17153392690126096-6.928640423164345e-8j,.28499536876154524-2.578127287007269e-11j):
        case();p=polar_op(b,k,.008,StellarMatching);a=polish(p,k,h=2e-6,tol=1e-12,max_iter=2)
        case();v=polar_op(b,k,.008,AllVPolarMatching);c=polish(v,a["k"],h=2e-6,tol=1e-12,max_iter=2)
        line=line_distance(a["residual"]["interior_master"],c["residual"]["interior_master"])
        rows.append(dict(ld=a,low=c,root_delta=abs(a["k"]-c["k"]),master_line=line))
        print("overlap",k,a["k"],c["k"],rows[-1]["root_delta"],line,"count",total(),flush=True)
    return rows
def mp_ext_at(o,k,dps,N=72):
    z=g10.collocate_mp(o.window.ell,o.parity,k,o.R/o.M,o.theta,o.L,N,dps)
    usage["mp_exterior_nodes"]+=N+1
    v=z["state"].copy();v[1]*=o.R/o.M
    orig=o.cache[k]["exterior"]
    S=o.cache[k]["surface_master"];A=o.matching_matrix(k).copy();A[4,2:]=S[0]*v[1]-S[1]*v[0]
    return dict(dps=dps,points=N,state=v,state_mp=z["state_mp"],line=line_distance(v,orig),
        normalization=rel(v,orig),det=mn.determinant(A),algebraic_residual=z["residual"])
def low_g(b,refb):
    k=.005060154108941584-2.2304686786074757e-13j;rad=.0008
    case();p=polar_op(b,k,rad,closure="frozen_composition")
    a=polish(p,k,h=1e-7,tol=2e-13,max_iter=2)
    rows={}
    for name,star,kw in (
        ("interior",b,dict(center=.00075,rtol=2e-10,step=.025)),
        ("surface",b,dict(surface=5e-5)),
        ("background",refb,dict()),
        ("exterior",b,dict(method="complex_contour",order=20,endpoint=6500.)),
        ("root",b,dict())):
        case();r=p if name=="root" else polar_op(star,k,rad,closure="frozen_composition",**kw)
        z=polish(r,a["k"],h=5e-8 if name=="root" else 1e-7,tol=3e-15 if name=="root" else 2e-13,max_iter=1)
        rows[name]=z
        print("g",name,z["k"],abs(z["k"]-a["k"]),"used",total(),flush=True)
    # Recompute exterior only in genuine 40/70 digits; use local determinant
    # derivative to estimate impact, not full arbitrary-precision stellar solve.
    ro=roundoff_indicator(p,a["k"],1e-7);mp=[];D=a["derivative"]
    base=p.determinant(a["k"]);case()
    for d in (40,70):
        v=mp_ext_at(p,a["k"],d,72);v["linearized_root_shift"]=-(v["det"]-base)/D;mp.append(v);check()
    # Convert each k error into physical omega. For changed background mass
    # compare physical omega, not the dimensionless k alone.
    omega=a["k"]*p.scale;errors={};real={}
    for name,z in rows.items():
        scale=C_KM/refb.mass_geom_km if name=="background" else p.scale
        delta=z["k"]*scale-omega;errors[name]=abs(delta.imag);real[name]=abs(delta.real)
    errors["roundoff"]=ro["k_floor"]*p.scale
    errors["exterior_precision"]=max(abs(z["linearized_root_shift"].imag) for z in mp)*p.scale
    errors["root_residual"]=a["correction_indicator"]*p.scale
    d=damping_estimate(omega,errors)
    return dict(primary=a,refinements=rows,mp_exterior=mp,roundoff=ro,omega_rad_s=omega,
        frequency_hz=omega.real/(2*math.pi),real_error_indicators=real,damping=d,scope="low-frequency stratified candidate; no g-order identity or new count")
def high_p(b):
    k=.5556924691768331-6.64451424156084e-15j;rad=.006
    case();p=polar_op(b,k,rad);a=polish(p,k,h=2e-6,tol=5e-12,max_iter=2)
    case();q=polar_op(b,k,rad,surface=5e-5);z=polish(q,a["k"],h=2e-6,tol=5e-12,max_iter=3)
    ro=roundoff_indicator(p,a["k"],2e-6)
    delta=(z["k"]-a["k"])*p.scale
    errs=dict(surface=abs(delta.imag),roundoff=ro["k_floor"]*p.scale,root=a["correction_indicator"]*p.scale)
    omega=a["k"]*p.scale
    mp=[];D=a["derivative"];base=p.determinant(a["k"])
    # Actual precision ladder on the exterior only; fixed surface error
    # cannot be reduced by increasing exterior arithmetic.
    def attempt(d):
        nonlocal mp
        shift=0j
        if d>16:
            v=mp_ext_at(p,a["k"],d,52);shift=-(v["det"]-base)/D;v["linearized_root_shift"]=shift;mp.append(v)
        ee=dict(errs,exterior_precision=max(abs(shift.imag)*p.scale,1e-16))
        return dict(omega=omega+shift*p.scale,real_error=abs(delta.real),imag_errors=ee,
            precision_scope="binary64 full BVP; arbitrary precision exterior only; linearized correction" if d>16 else "binary64 full BVP")
    # Targets fixed before comparing: 1e-6 relative real angular freq,
    # 1e-9 rad/s imaginary error (strict weak-damping diagnostic).
    target_real=1e-6*abs(omega.real);target_imag=1e-9
    ladder=solve_with_error_budget(attempt,target_real=target_real,target_imag=target_imag)
    check();print("high polar",a["k"],z["k"],ladder["status"],"count",total(),flush=True)
    return dict(primary=a,refined_surface=z,roundoff=ro,mp_exterior=mp,
        target_real=target_real,target_imag=target_imag,ladder=ladder,
        status=ladder["status"],scope="higher-frequency polar candidate; p-family/order not assigned")
def high_axial(b):
    k=1.0589969799605072-.39643817707365747j;win=SpectralWindow(k,.008,parity="axial")
    case();p=AxialBlockMatching(b,win,axial_native=an,exterior_native=en,scaled_native=sn,rtol=1e-8,max_operator=cap())
    ops.append(p);a=polish(p,k,h=1e-6,tol=2e-10,max_iter=2)
    # Independent single shooting and contour evaluator.
    case();q=StellarMatching(b,win,axial_native=an,exterior_native=en,matching_native=mn,rtol=2e-10,
         mesh=64,method="complex_contour",order=20,endpoint=55.,max_operator=cap());ops.append(q)
    z=polish(q,a["k"],h=1e-6,tol=2e-10,max_iter=1)
    # Refine phase cells at common refined root, measure actual residual;
    # local correction from two fixed probes, no claimed complete count.
    case();r=AxialBlockMatching(b,win,axial_native=an,exterior_native=en,scaled_native=sn,rtol=2e-10,
        phase_factor=.5,points=128,max_operator=cap());ops.append(r)
    f=r.determinant(z["k"]);fp=r.determinant(z["k"]+1e-6)
    correction=f/((fp-f)/1e-6);res=r.residual(z["k"]);check()
    err=abs(a["k"]-z["k"]);ok=err<2e-7 and abs(correction)<2e-7 and res["outgoing_mismatch"]<2e-6 and         res["next_rank"]>1e-4 and res["local_rank_min"]>policy.rank_floor
    print("high axial",a["k"],z["k"],err,"refined correction",correction,"used",total(),flush=True)
    return dict(block=a,independent=z,mesh_refinement=dict(controls=r.controls,residual=res,local_correction=correction),
        root_delta=err,target_k_error=2e-7,status="RESOLVED_EMPIRICALLY" if ok else "NUMERICALLY_UNRESOLVED",
        scope="high-frequency axial candidate; w-order not assigned")
def radial_high():
    e=KRPolytrope(100.,1.);b=build(e,e.central_h_from_density(3.))
    p=RadialProblem(b,"equilibrated",native_kernel=rn);ops.append(p)
    rows=[]
    for mesh in (128,256,512):
        case();v,n,r=p.matrix(mesh,9);usage["radial_FE_points"]+=4*mesh
        rows.append(dict(mesh=mesh,lambda8=float(v[8]),node_count8=n[8],residual8=r[8]));check()
    lam=29.119351329433286;q=b.state_at_enthalpy(.45*b.central_h);P,Q,W=p.coeff(q)
    scale=math.sqrt(P*(Q+lam*W));target=8*math.pi;case()
    a=scaled_radial_phase(p,lam,flux_scale=scale,mesh=128,rtol=2e-10,budget=min(30000,cap()))
    d=scaled_radial_phase(p,lam+.001,flux_scale=scale,mesh=128,rtol=2e-10,budget=min(30000,cap()))
    slope=(d["phase"]-a["phase"])/.001;root=lam-(a["phase"]-target)/slope
    c=scaled_radial_phase(p,root,flux_scale=scale,mesh=256,rtol=2e-10,budget=min(30000,cap()))
    direct=p.direct_shoot(root,rtol=2e-10,budget=p.evaluations+min(30000,cap()))
    delta=abs(c["phase"]-target)/abs(slope)
    ok=(direct["node_count"]==8 and all(a["node_count8"]==8 for a in rows) and
        c["phase_status"]=="PHASE_RESOLVED_SAMPLED" and delta<2e-5 and
        abs(rows[-1]["lambda8"]/root-1)<.002 and direct["match_relative"]<1e-5)
    check();print("radial n8",root,delta,direct["match_relative"],"count",total(),flush=True)
    return dict(background=b.summary(),n=8,lambda8=root,frequency_khz=math.sqrt(root*p.scale)/(2*math.pi*1000),
        phase=a,phase_refined=c,slope=slope,phase_lambda_indicator=delta,FE=rows,direct=direct,
        status="RESOLVED_EMPIRICALLY" if ok else "NUMERICALLY_UNRESOLVED",
        damping=damping_estimate(complex(math.sqrt(root*p.scale),0),{},absence_reason="spherical_radial_gravitational_radiation"))
def close_interface():
    b=build(BackgroundEOS.piecewise_css(transition_h=(.1,.1001)),.15)
    p=LayeredPolar(b,"equilibrated",2,native=pn,junction_native=jn);ops.append(p)
    laws=[InterfaceLaw.from_background(b,i,"rapid" if i else "slow") for i in range(2)]
    om=2*math.pi*(2400-12j);case();a=p.solve_layered(om,laws,max_evaluations=cap())
    case();z=p.solve_layered(om,laws,rtol=2e-10,center_fraction=.001,max_step_fraction=.0125,max_evaluations=cap())
    err=line_distance(a["master"],z["master"]);check()
    return dict(radius_gap_km=laws[1].radius-laws[0].radius,base_rank=a["singular_values"],
        refined_rank=z["singular_values"],master_line_error=err,base_geometry=max(x["geometry_relative"] for x in a["interfaces"]),
        refined_geometry=max(x["geometry_relative"] for x in z["interfaces"]),scope="fixed-frequency response; no interface QNM")
def main():
    result=dict(schema="ns_cowling.full_gr.G12.audit.v1",versions=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__),
        scope="smooth LD/V overlap and local high precision, stratified low-g, high polar/axial and radial n=8 conditioning; no new mode counts",
        native_hashes=dict(low=ln.sha256,scaled=sn.sha256,polar=pn.sha256,axial=an.sha256,exterior=en.sha256,matching=mn.sha256,radial=rn.sha256,junction=jn.sha256),policy=policy,checks={})
    eos=BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),completion="declared_analytic_to_zero")
    b=build(eos,.15,max_step_h=.01);rb=build(eos,.15,max_step_h=.003,rtol=2e-12,atol=2e-14)
    result["background"]=b.summary();result["refined_background"]=rb.summary()
    result["local"]=local_check(b);result["overlap"]=overlap(b)
    result["low_g"]=low_g(b,rb)
    result["high_p"]=high_p(b);result["high_axial"]=high_axial(b)
    result["radial"]=radial_high();result["close_interface"]=close_interface()
    loc=result["local"];ol=result["overlap"]
    result["checks"]["AC-G12-01"]=all(z["root_delta"]<2e-6 and z["master_line"]<2e-4 and
        max(z["ld"]["residual"]["outgoing_mismatch"],z["low"]["residual"]["outgoing_mismatch"])<2e-5 for z in ol)
    result["checks"]["AC-G12-02"]=all(z["native_rhs_error"]<1e-10 and float(z["mp80"]["chain_error"])<1e-40 for z in loc["points"]) and all(
        z["low_V_error"]<1e-14 and z["LD_V_error"]>1e-4 for z in loc["points"] if z["w"]==1e-8) and         loc["zero"][0]["finite_limit_error"]<1e-12 and loc["zero"][1]["rejected"] and         all(z["mp"][-1]["error_to_adaptive"]<2e-6 for z in loc["ivps"]) and         result["low_g"]["primary"]["residual"]["outgoing_mismatch"]<2e-6
    result["checks"]["AC-G12-03"]=result["high_axial"]["status"]=="RESOLVED_EMPIRICALLY" and         result["radial"]["status"]=="RESOLVED_EMPIRICALLY" and         result["high_p"]["status"] in ("RESOLVED_EMPIRICALLY","NUMERICALLY_UNRESOLVED") and         result["close_interface"]["master_line_error"]<2e-5 and         phase_mesh(1e8,2.,0.,1.,policy)["status"]=="NUMERICALLY_UNRESOLVED" and         scaled_columns(np.array([[1,1],[0,1e-15]]),policy)["status"]=="NUMERICALLY_UNRESOLVED"
    p=result["high_p"]["ladder"];dg=result["low_g"]["damping"]
    result["checks"]["AC-G12-04"]=all(x["damping"].time_seconds is None for x in p["attempts"] if "damping" in x and abs(x["damping"].value)<=5*x["damping"].bound) and         (dg.time_seconds is None if abs(dg.value)<=5*dg.bound else dg.time_seconds is not None) and         result["radial"]["damping"].status=="ABSENT_BY_MODEL" and         damping_estimate(1+1e-15j,{"roundoff":1e-13}).status=="DAMPING_UNRESOLVED"
    result["checks"]={k:bool(v) for k,v in result["checks"].items()}
    check();result["usage"]=dict(counts=counts(),total_counted=total(),seconds=time.monotonic()-start,
       scope="final campaign only; actual ODE columns, collocation nodes, mp RHS/points/background samples, radial FE quadrature points; separate exploratory and regression runs")
    (A/"finite_audit.json").write_text(json.dumps(enc(result),indent=2,allow_nan=False)+"\n")
    print("FINAL",result["checks"],result["usage"],flush=True)
    assert all(result["checks"].values()),result["checks"]
if __name__=="__main__":main()
