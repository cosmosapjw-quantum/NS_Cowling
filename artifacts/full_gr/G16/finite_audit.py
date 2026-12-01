"""G16 bounded paired refinement and componentwise physical error budget.

All values are binary64 unless explicitly identified as mp exterior-only.
No claim of certified continuum error or global mode identity.
"""
import os,sys,time,math,json,hashlib,importlib.util
from pathlib import Path
from dataclasses import asdict
import numpy as np
import scipy
from scipy.optimize import brentq
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel
from compose_modes.radial import KRPolytrope,RadialProblem,NativeRadialKernel
from compose_modes.polar import NativePolarKernel
from compose_modes.axial import NativeAxialKernel
from compose_modes.lowfreq import AllVPolarMatching,NativeLowFrequencyKernel
from compose_modes.spectrum import StellarMatching,NativeMatchingKernel,SpectralWindow
from compose_modes.exterior import NativeExteriorKernel,line_distance
from compose_modes.interfaces import InterfaceLaw,LayeredRadial,NativeJunctionKernel
from compose_modes.error_budget import *
from compose_modes.operators import C_KM
from reference.fullgr.oracles import IndependentKR,Counter

A=Path(__file__).parent;root=Path(".");start=time.monotonic()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
matrix=root/"specs/full_gr/error_budget_matrix.json"
assert sha(matrix)=="affebd3559d9f3fe5dcf8e5d3e34e51ea0db3d1b7d5675ddc96379736b3c545e"
spec=json.loads(matrix.read_text());cfg=spec["fresh_campaign"];accuracy=spec["accuracy"]
g12=json.loads((A.parent/"G12/finite_audit.json").read_text())
g14=json.loads((A.parent/"G14/finite_audit.json").read_text())
g15=json.loads((A.parent/"G15/finite_audit.json").read_text())
g09=json.loads((A.parent/"G09/finite_audit.json").read_text())
g13=json.loads((A.parent/"G13/finite_audit.json").read_text())
B=Path.home()/"ns_cowling_wt/backups/full-gr-general-modes-v1-20261201"
pn=NativePolarKernel(B/"G07_0755f4dc/native/libgr_polar.so")
an=NativeAxialKernel(B/"G08_b58fb104/native/libgr_axial.so")
en=NativeExteriorKernel(B/"G10_75e39ec2/native/libgr_exterior.so")
mn=NativeMatchingKernel(B/"G11_3b53eb87/native/libgr_matching.so")
ln=NativeLowFrequencyKernel(B/"G12_01e0f91e/native/libgr_lowfreq.so")
rn=NativeRadialKernel(B/"G06_a9127363/native/libgr_radial.so")
jn=NativeJunctionKernel(B/"G09_31e0c42d/native/libgr_junctions.so")
native=dict(polar=pn.sha256,axial=an.sha256,exterior=en.sha256,matching=mn.sha256,low=ln.sha256,radial=rn.sha256,junction=jn.sha256)
for k in native:assert native[k]==g12["native_hashes"][k],k
s=importlib.util.spec_from_file_location("g10_precision_probe",str(A.parent/"G10/precision_probe.py"))
mpmod=importlib.util.module_from_spec(s);s.loader.exec_module(mpmod)
ops=[];count=Counter();usage=dict(cases=0,background_rhs=0,radial_FE_points=0,mp_collocation_nodes=0,toy_evaluations=0)
def counts():
    return dict(**usage,reference_evaluations=count.n,operator_evaluations=sum(o._used() if isinstance(o,StellarMatching) else o.evaluations for o in ops))
def total():return sum(v for k,v in counts().items() if k!="cases")
def check():
    assert total()<=cfg["caps"]["operator_evaluations"] and usage["cases"]<=cfg["caps"]["cases"] and time.monotonic()-start<cfg["caps"]["wall_s"],counts()
def cap():return max(1,cfg["caps"]["operator_evaluations"]-total()-64)
def case():usage["cases"]+=1;check()
def enc(x):
    if isinstance(x,np.ndarray):return enc(x.tolist())
    if isinstance(x,np.generic):return enc(x.item())
    if isinstance(x,complex):return [float(x.real),float(x.imag)]
    if isinstance(x,dict):return {str(k):enc(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [enc(v) for v in x]
    if hasattr(x,"__dataclass_fields__"):return enc(asdict(x))
    if isinstance(x,float) and not math.isfinite(x):return None
    return x
def save(r):
    (A/"finite_audit.json").write_text(json.dumps(enc(r),indent=2,allow_nan=False)+"\n")
def z(x):return complex(*x) if isinstance(x,(list,tuple)) else complex(x)
def component(name,val,method,evidence,*,status="MEASURED",scope="paired finite difference; not rigorous"):
    if val is None:return ErrorComponent(name,None,None,status,method,evidence,scope)
    if isinstance(val,complex):val=(abs(val.real),abs(val.imag))
    return ErrorComponent(name,val[0],val[1],status,method,evidence,scope)
def unknown(name,reason):return component(name,None,reason,"",status="UNKNOWN")
def na(name,reason):return component(name,None,reason,"analytic model/sector contract",status="NOT_APPLICABLE",scope="no such numerical approximation in declared model")
def compmax(name,values,method,evidence):
    return component(name,(max(abs(v.real) for v in values),max(abs(v.imag) for v in values)),method,evidence)
def physical_model(b):
    return hashlib.sha256(json.dumps(dict(eos=b.eos.identity,hc=b.central_h,hs=b.surface_h,surface=b.controls["surface_policy"]),sort_keys=True).encode()).hexdigest()
def build(e,h,**kw):
    case();b=solve_background(e,central_h=h,**kw);usage["background_rhs"]+=b.nfev;check();return b
def targets(omega,kind):
    if kind=="w":r=accuracy["w_real_relative"]*abs(omega.real);i=accuracy["w_imag_relative"]*abs(omega.imag)
    else:
        floor=accuracy["low_g_interface_f_Hz_floor"] if kind=="low_g" else accuracy["ordinary_f_Hz_floor"]
        r=max(2*math.pi*floor,accuracy["fluid_real_relative"]*abs(omega.real))
        i=accuracy["fluid_imag_relative"]*abs(omega.imag)
    return r,max(i,np.finfo(float).tiny)
def domain(b,name,parity,closure):
    return PhysicalDomain(physical_model(b),closure,parity,2,"retarded_outgoing","retarded_right_upper_ray","rad/s",-1,name,"asymptotic_time_infinity")
def scalar_oracle():
    case();rows=[]
    for a in (0.,1.,20.,100.):
        f=lambda k:np.exp(a*(k-1))*(k-1)
        for eps in (1e-4,1e-6):
            v=determinant_diagnostic(f,1+eps,1e-7)
            expected=-eps/(1+a*eps);usage["toy_evaluations"]+=3
            rows.append(dict(a=a,eps=eps,**v,exact_correction=expected,correction_error=abs(v["correction"]-expected)))
    # Analytic pencil perturbation: J_d=[[d,1],[e,-d]].
    # Actual positive root sqrt(d^2+e), compare linear e/(2d).
    split=[]
    for d in (1.,1e-2,1e-4,1e-6):
        for e in (1e-12,1e-8):
            actual=math.sqrt(d*d+e)-d
            linear=e/(2*d)
            # Numerically stable exact delta independent of subtraction.
            ref=e/(math.sqrt(d*d+e)+d)
            assert abs(actual-ref)<=1e-15
            split.append(dict(d=d,e=e,delta=ref,linear=linear,relative_failure=abs(linear-ref)/ref,
                              exact_residual=(d+ref)**2-d*d-e))
            usage["toy_evaluations"]+=1
    case()
    p=lambda k:np.array([[k,1],[0,k]],complex)
    defective=simple_root_diagnostic(p,0j,1e-5,separation_radius=.001)
    near=simple_root_diagnostic(lambda k:np.diag([k*k-1e-12,1]),1e-6,1e-5,separation_radius=.01)
    good=simple_root_diagnostic(lambda k:np.diag([k-1,1]),1+1e-7j,1e-5,separation_radius=.01)
    usage["toy_evaluations"]+=15;check()
    return dict(scaling=rows,near_double_split=split,jordan=defective,near=near,simple=good,
        scope="analytic finite NEP fixtures only; not physical stellar conditioning proof")
def op(b,name,controls):
    x=spec["fixed_targets"][name];k=z(x["seed"])
    kw=dict(closure=x["closure"],polar_native=pn,axial_native=an,exterior_native=en,
            matching_native=mn,method="compactified_collocation",max_operator=cap())
    kw.update(controls)
    cls=AllVPolarMatching if name.startswith("analytic_") and x["parity"]=="polar" else StellarMatching
    if cls is AllVPolarMatching:kw["low_native"]=ln
    o=cls(b,SpectralWindow(k,x["radius"],ell=x["ell"],parity=x["parity"]),**kw)
    ops.append(o);return o
def local_run(b,name,label,controls,seed,*,baseline=False):
    case();t=time.monotonic();o=op(b,name,controls);h=cfg[name]["derivative_h"];k=complex(seed)
    f=o.determinant(k);fp=o.determinant(k+h);D=(fp-f)/h
    if not np.isfinite(D) or abs(D)==0:raise BudgetError("zero local determinant derivative")
    dgn=None;scale=None
    if baseline:
        scale=np.linalg.norm(o.matching_matrix(k),axis=0)
        dgn=simple_root_diagnostic(o.matching_matrix,k,h,separation_radius=spec["fixed_targets"][name]["radius"],column_scale=scale)
    trace=[]
    # Correct once, evaluate corrected state. Allow one additional chord
    # only when the first-order residual remains large. No new root count.
    for j in range(2):
        d=-f/D;trace.append(dict(k=k,det=f,correction=d))
        k+=d;f=o.determinant(k);check()
        if abs(f/D)<2e-11:break
    r=o.residual(k);check()
    status="LOCAL_ROOT_VALIDATED" if abs(f/D)<2e-7 and r["outgoing_mismatch"]<2e-6 and r["svd_relative"]<1e-7 else "NUMERICALLY_UNRESOLVED"
    out=dict(label=label,status=status,k=k,omega=k*o.scale,scale=o.scale,trace=trace,
        final_det=f,derivative=D,correction_indicator=-f/D,residual=r,
        controls=o.controls,background=b.identity,model=physical_model(b),
        condition=dgn,local_seconds=time.monotonic()-t,operator_evaluations=o._used(),
        matrix=o.matching_matrix(k).copy(),scope="fixed local seed disk; first-order correction, no multiplicity proof")
    print("ROOT",name,label,k,status,"corr",abs(f/D),"count",total(),flush=True)
    return o,out
def variants(name,b,br):
    base=dict(cfg[name]["base"]);v=cfg["variant_controls"]
    C=dict(center=base["center"]*v["center_factor"])
    S=dict(surface=base["surface"]*v["surface_factor"])
    I=dict(rtol=v["rtol"],step=v["step"],mesh=v["mesh"])
    E=dict(collocation_points=v["collocation_points"])
    k=z(spec["fixed_targets"][name]["seed"]);r=spec["fixed_targets"][name]["radius"]
    ray=dict(method="complex_contour",angle=v["ray_angle"],order=20,
             endpoint=max(55.,24/(abs(k)-r))*v["contour_endpoint_factor"])
    # method is inserted by caller; ensure no duplicate key
    changes=dict(background=(br,{}),center=(b,C),surface=(b,S),interior=(b,I),
                 exterior_grid=(b,E),exterior_ray=(b,ray),joint=(br,{**C,**I,**E,**(S if spec["fixed_targets"][name]["parity"]=="polar" else {})}))
    return [(n,bb,{**base,**kw}) for n,(bb,kw) in changes.items() if n in cfg[name]["variants"]]
def fixed_precision(o,row):
    """Actual 16/40/80-digit same N exterior matrix reconstruction.
    Interior and root remain binary64; perturb the same final matching frame.
    """
    case();k=row["k"];N=cfg["precision"]["points"]
    assert o.N==N and o.method=="compactified_collocation"
    base=o.cache[k]["exterior"];M=o.matching_matrix(k);D=row["derivative"];f=row["final_det"]
    rows=[dict(digits=16,points=N,state=base,linearized_shift_k=0j,source="actual cached binary64 exterior")]
    for d in (40,80):
        t=time.monotonic();v=mpmod.collocate_mp(o.window.ell,o.parity,k,o.R/o.M,o.theta,o.L,N,d)
        usage["mp_collocation_nodes"]+=N+1
        x=v["state"].copy();x[1]*=o.R/o.M
        Q=M.copy()
        if o.parity=="axial":Q[:,1]=-x
        else:
            S=o.cache[k]["surface_master"];Q[4,2:]=S[0]*x[1]-S[1]*x[0]
        delta=-(mn.determinant(Q)-f)/D
        rows.append(dict(**v,digits=d,scaled_state=x,linearized_shift_k=delta,
            line_distance=line_distance(base,x),normalization_relative=float(np.linalg.norm(base-x)/np.linalg.norm(base)),
            seconds=time.monotonic()-t))
        check()
    print("MP",o.parity,k,[(v["digits"],v["linearized_shift_k"]) for v in rows],"count",total(),flush=True)
    return dict(rows=rows,precision_scope="same exterior grid and ray; independent mp nodes/matrix/LU; converted Jost vector then binary64 determinant; not full BVP precision")
def g14_reference(b,d,row,name,tr,ti):
    table={"KR3_fluid_A":"fluid_A","analytic_low_g":"stratified_g"}
    if name not in table:return None
    a=next(q for q in g14["spectral"] if q["id"]==table[name]);v=a["comparison"]["input"]
    assert v["background"]==b.identity and v["closure"]==d.closure and v["sector"]==d.sector and v["ell"]==d.ell and v["time_sign"]==d.time_sign and v["window"]["sheet"]==d.sheet
    assert a["comparison"]["status"]=="PASS_SCOPED"
    c=a["comparison"]["reference_refinement"];ref=z(a["reference"][-1]["k"])*row["scale"]
    re=abs(c[0])*row["scale"];im=abs(c[1])*row["scale"] if len(c)==2 else None
    q=compare_reference(d,d,row["omega"],ref,real_error=re,imag_error=im,real_target=tr,imag_target=ti,
       method="G14_GL6_LD_oracle",correlation="shared G03 background; overlapping LD continuum and endpoints; independent discretization/exterior")
    q.update(reference=ref,reference_input=v,evidence="G14/finite_audit.json spectral/"+table[name]);return q
def g15_reference(b,d,row,name,tr,ti):
    table={"KR3_fluid_A":"polar_A","KR3_axial_local":"axial_local"}
    if name not in table:return None
    a=g15["target_comparison"][table[name]]
    assert g15["background"]["identity"]==b.identity and d.closure=="equilibrated" and d.ell==2
    assert all(t["radius"] in (18.,28.,25.,35.) for t in a["all_matched_fits"])
    # G15 reports matches selected after blind fits with predeclared gates.
    # We compare observed scatter, not a coverage confidence interval.
    med=z(a["median"])*row["scale"]
    vals=[z(x["k"])*row["scale"] for x in a["all_matched_fits"]]
    re=max(abs(x.real-med.real) for x in vals)
    im=max(abs(x.imag-med.imag) for x in vals) if name=="KR3_axial_local" else None
    q=compare_reference(d,d,row["omega"],med,real_error=re,imag_error=im,real_target=tr,imag_target=ti,
         method="G15_time_domain",correlation="shared background; independent time evolution; window/radius/mesh scatter correlated")
    q.update(reference=med,fit_count=len(vals),evidence="G15/finite_audit.json target_comparison/"+table[name],
        selection="G15 fixed accepted blind-fit association; raw rejected fits retained in G15; not independent stochastic coverage",
        boundary="finite causal truncation checked in G15; compare retarded poles only before reflection")
    return q
def budgets(name,b,br):
    base=dict(cfg[name]["base"]);seed=z(spec["fixed_targets"][name]["seed"]);kind=spec["fixed_targets"][name]["kind"]
    o,row=local_run(b,name,"base",base,seed,baseline=True)
    d=domain(b,name,o.parity,o.closure);om=row["omega"];tr,ti=targets(om,kind)
    vrows={}
    for label,bb,kw in variants(name,b,br):
        q,r=local_run(bb,name,label,kw,row["k"])
        assert physical_model(bb)==d.model and q.window.parity==d.sector and q.closure==d.closure
        vrows[label]=r
    mp=fixed_precision(o,row) if name in cfg["precision"]["cases"] else None
    cc={n:unknown(n,"not measured separately on this fixed campaign") for n in REQUIRED_NUMERICAL}
    cc["eos_representation"]=na("eos_representation","closed analytic EOS evaluated pointwise; EOS model uncertainty separate")
    cc["interface"]=na("interface","smooth no interface")
    if d.sector=="axial":cc["surface"]=na("surface","direct master at exact vanishing-density surface; no fluid surface cutoff")
    shifts={n:r["omega"]-om for n,r in vrows.items() if r["status"]=="LOCAL_ROOT_VALIDATED"}
    for n in ("background","center","surface","interior"):
        if n in shifts:cc[n]=component(n,shifts[n],"single-factor paired root recomputation","G16 finite_audit variants/"+n)
    ext=[shifts[k] for k in ("exterior_grid","exterior_ray") if k in shifts]
    if ext:cc["exterior"]=compmax("exterior",ext,"grid/alternate contour maximum, not RSS","G16 finite_audit variants exterior_grid/exterior_ray")
    if "joint" in shifts:
        factors=["background","center","interior","exterior_grid"]+(["surface"] if d.sector=="polar" else [])
        if all(k in shifts for k in factors):
            cross=shifts["joint"]-sum(shifts[k] for k in factors)
            cc["interaction"]=component("interaction",cross,"joint minus sum of individual signed shifts","G16 variants/joint",scope="selected finite factor interaction only")
    # Use magnitude as a conservative component indicator; complex correction
    # alone can be direction-dependent when weak damping is unresolved.
    search=max([abs(r["correction_indicator"])*r["scale"] for r in [row,*vrows.values()]])
    cc["search"]=component("search",(search,search),"post-correction residual/derivative max","G16 matching local root residuals",status="ESTIMATED",scope="first-order root correction indicator; no certified root enclosure")
    dn=row["condition"];floor=dn["roundoff_floor"]*row["scale"] if dn.get("roundoff_floor") is not None else None
    if floor is not None:
        vals=[abs(z["linearized_shift_k"])*row["scale"] for z in mp["rows"]] if mp else []
        m=max([floor,*vals])
        cc["roundoff"]=component("roundoff",(m,m),"64 epsilon scaled-pencil heuristic and same-grid exterior precision delta" if mp else "64 epsilon scaled-pencil heuristic",
             "G16 condition and precision records",status="ESTIMATED",
             scope="finite roundoff screening indicator; full interior arbitrary precision not measured")
    # Reuse G12 measured low-frequency/background terms only in a separate
    # historical comparison: old grid N=112 differs from this base N=64.
    # Do not pretend they isolate a missing factor in the current budget.
    historical=None
    if name=="analytic_low_g":
        historical=dict(controls=g12["low_g"]["primary"]["controls"],omega=g12["low_g"]["omega_rad_s"],
          real_indicators=g12["low_g"]["real_error_indicators"],imag_indicators=g12["low_g"]["damping"]["contributions"],
          prior_damping=g12["low_g"]["damping"]["status"],scope="G12 grouped center/interior and different exterior resolution; NOT merged into fresh factor sum")
    elif name=="analytic_high_p":
        historical=dict(controls=g12["high_p"]["primary"]["controls"],surface=g12["high_p"]["refined_surface"]["k"],
          precision_ladder=g12["high_p"]["ladder"]["status"],scope="G12 different N; prior surface and precision failure not converted to fresh missing terms")
    refs=[]
    for q in (g14_reference(b,d,row,name,tr,ti),g15_reference(b,d,row,name,tr,ti)):
        if q:refs.append(q)
    if "exterior_ray" in vrows:
        q=vrows["exterior_ray"]
        refs.append(compare_reference(d,d,om,q["omega"],real_error=abs(q["correction_indicator"])*q["scale"],
            imag_error=abs(q["correction_indicator"])*q["scale"],real_target=tr,imag_target=ti,
            contaminated=q["status"]!="LOCAL_ROOT_VALIDATED",method="G16_independent_exterior_contour",
            correlation="same interior BVP; independent outgoing path; not full independent solver"))
    model_scope=dict(eos="declared fixed analytic model; physical EOS uncertainty UNKNOWN",
       closure="fixed; no inference to other composition responses",family="unclassified local branch; G13 ambiguity retained",
       residue="NOT_RUN full QNM excitation normalization; local derivative pairing only",
       numeric_scope="finite selected controls, unmeasured full arbitrary precision and global isolation")
    budget=ErrorBudget(om.real,om.imag,cc,dn,d,True,model_scope,tuple(refs))
    decision=evaluate_budget(budget,target_real=tr,target_imag=ti,safety=accuracy["sign_factor"])
    print("BUDGET",name,decision.frequency_status,decision.damping_status,"known",decision.known_sum_real,decision.known_sum_imag,"unknown",decision.unknown_real,flush=True)
    return dict(base=row,variants=vrows,shifts=shifts,precision=mp,budget=budget,decision=decision,historical=historical)
def historical_high_axial(b):
    case();q=g12["high_axial"];a=q["block"];r=q["independent"];c=q["mesh_refinement"]
    assert a["controls"]["background"]==b.identity and r["controls"]["background_identity"]==b.identity
    om=z(a["k"])*C_KM/b.mass_geom_km
    delta=(z(r["k"])-z(a["k"]))*C_KM/b.mass_geom_km
    re=-z(c["local_correction"])*C_KM/b.mass_geom_km
    cc={n:unknown(n,"no isolated G12 measurement on this high-w branch") for n in REQUIRED_NUMERICAL}
    cc["eos_representation"]=na("eos_representation","analytic EOS")
    cc["surface"]=na("surface","axial exact surface")
    cc["interface"]=na("interface","smooth")
    cc["interaction"]=compmax("interaction",[delta,re],"G12 combined phase/center/rtol/exterior changes","G12 high_axial block/independent/mesh_refinement")
    cc["search"]=component("search",(a["correction_indicator"]*C_KM/b.mass_geom_km,)*2,
        "G12 local residual indicator","G12/high_axial/block",status="ESTIMATED")
    # Not a certified simple algebraic root: scaled block determinant is
    # nonholomorphic away from the zero. G12 root-local diagnostic only.
    dn=dict(status="CONDITIONING_UNRESOLVED",reason="no new fixed-frame analytic derivative/isolation test for this high-w branch")
    d=domain(b,"analytic_high_axial","axial","equilibrated")
    bb=ErrorBudget(om.real,om.imag,cc,dn,d,True,dict(eos="fixed analytic",family="w subtype unresolved"))
    tr,ti=targets(om,"w");return dict(budget=bb,decision=evaluate_budget(bb,target_real=tr,target_imag=ti),prior_delta=delta,prior_refined_correction=re,
      evidence="G12/finite_audit.json high_axial; exact matching background, no new high-w count")
def radial_audit(kr):
    e=KRPolytrope(100.,1.);rcfg=cfg["radial"];history=[]
    def locator(rho):
        case();v=IndependentKR(100.,1.,rho,count);l,meta=v.ritz(16,128)
        history.append(dict(rho=rho,lambda0=float(l[0]),R=v.R,M=v.M,reference=meta));check();return float(l[0])
    # Actual fixture-generation locator was completed in attempt 2.
    # Reuse exact density and history, do not repeat the locator in final
    # campaign. All FE and independent Ritz comparison runs are fresh.
    fixture=json.loads((A/"neutral_fixture.json").read_text())
    assert sha(A/"attempt2_partial.json")==fixture["source_sha256"]
    rho=float(fixture["density"]);history=fixture["locator"]
    assert rcfg["rho_neutral_bracket"][0]<rho<rcfg["rho_neutral_bracket"][1]
    assert history[0]["lambda0"]>0 and history[1]["lambda0"]<0
    b=build(e,e.central_h_from_density(rho));r=RadialProblem(b,"equilibrated",native_kernel=rn);ops.append(r)
    rows=[]
    for mesh in rcfg["fixed_density_FE_meshes"]:
        case();v,n,s=r.matrix(mesh,0);usage["radial_FE_points"]+=4*mesh
        assert n==[0];rows.append(dict(mesh=mesh,lambda0=float(v[0]),residual=s[0],node_count=0));check()
    case();v=IndependentKR(100.,1.,rho,count);ref=[]
    for n in rcfg["Ritz_degrees"]:
        l,m=v.ritz(n,rcfg["Ritz_nodes"]);ref.append(dict(lambda0=float(l[0]),**m));check()
    a=rows[-1]["lambda0"];rr=ref[-1]["lambda0"]
    u=abs(a-rows[-2]["lambda0"])+abs(a-rr)+abs(ref[-1]["lambda0"]-ref[-2]["lambda0"])
    neut=signed_radial_interval(a,accuracy["sign_factor"]*u,scale=r.scale)
    print("NEUTRAL",rho,a,rr,u,neut["status"],"count",total(),flush=True)
    # Existing high-n G12 independent phase and FE, new FE refinement.
    case();p=RadialProblem(kr,"equilibrated",native_kernel=rn);ops.append(p);higher=[]
    for N in rcfg["overtone_meshes"]:
        case();v,n,s=p.matrix(N,8);usage["radial_FE_points"]+=4*N
        assert n[8]==8;higher.append(dict(mesh=N,lambda8=float(v[8]),residual=s[8],nodes=n[8]));check()
    prior=g12["radial"];assert prior["background"]["identity"]==kr.identity
    ref8=float(prior["lambda8"]);a8=higher[-1]["lambda8"]
    u8=abs(a8-higher[-2]["lambda8"])+abs(a8-ref8)+prior["phase_lambda_indicator"]
    zz=signed_radial_interval(a8,accuracy["sign_factor"]*u8,scale=p.scale)
    f=math.sqrt(a8*p.scale)/(2*math.pi);fref=math.sqrt(ref8*p.scale)/(2*math.pi)
    # The 1D high-overtone fixture uses the fluid-frequency target;
    # failure to achieve it is retained rather than changing discretization.
    tf=max(.1,1e-4*abs(f));df=abs(f-fref)
    print("RADIAL8",a8,f,fref,df,tf,"count",total(),flush=True)
    # Each radial item tracks the signed quantity before sqrt. No exterior
    # radiation damping, no fictitious finite damping time.
    return dict(neutral=dict(rho_1e15=rho,locator=history,background=b.summary(),FE=rows,Ritz=ref,
        lambda_uncertainty=u,decision=neut,known_terms=dict(interior=abs(a-rows[-2]["lambda0"]),
        reference_discrepancy=abs(a-rr),reference_refinement=abs(ref[-1]["lambda0"]-ref[-2]["lambda0"]),
        background=None,eos_representation="NOT_APPLICABLE_ANALYTIC",center=None,surface=None,interface="NOT_APPLICABLE",
        exterior="NOT_APPLICABLE_RADIAL",search=None,roundoff=None,interaction=None),
        scope="near-neutral density selected with independent signed Ritz locator in attempt 2, exact checkpoint reused; FE and Ritz at fixed density fresh; empirical interval, not exact stability threshold",fixture_sha256=sha(A/"neutral_fixture.json")),
        high_n=dict(background=kr.identity,FE=higher,reference_lambda=ref8,reference_source="G12 signed phase and direct node count",
            lambda_uncertainty=u8,decision=zz,frequency_hz=f,reference_frequency_hz=fref,frequency_error_hz=df,
            target_hz=tf,status="TARGET_MISSED" if df>tf else "COMPATIBLE_EMPIRICALLY",
            damping_status="ABSENT_BY_MODEL",known_terms=dict(interior=abs(a8-higher[-2]["lambda8"]),reference_discrepancy=abs(a8-ref8),
            background=None,eos_representation="NOT_APPLICABLE_ANALYTIC",center=None,surface=None,interface="NOT_APPLICABLE",
            exterior="NOT_APPLICABLE_RADIAL",search=prior["phase_lambda_indicator"],roundoff=None,interaction=None)))
def layered_audit():
    css=build(BackgroundEOS.piecewise_css(),.35)
    assert css.identity==g09["backgrounds"]["two"]["identity"]
    out=[]
    for kind,br in zip(cfg["interface"]["laws"],cfg["interface"]["brackets"]):
        prior=g09["radial"]["two_"+kind];seed=float(prior["signed_lambda"])
        laws=[InterfaceLaw.from_background(css,i,kind) for i in range(len(css.crossings))]
        rows=[]
        for label in ("base","refined"):
            case();p=LayeredRadial(css,"equilibrated",laws,native_junction=jn);ops.append(p)
            kw=cfg["interface"][label];h=1e-5
            a=p.block(seed,budget=cap(),**kw);v=p.block(seed+h,budget=cap()+p.evaluations,**kw)
            D=(v["determinant"]-a["determinant"])/h
            lam=seed-a["determinant"]/D
            assert br[0]<lam<br[1]
            z=p.block(lam,budget=cap()+p.evaluations,**kw);tr=p.transfer(lam,budget=cap()+p.evaluations,**kw)
            assert z["relative_singular_value"]<1e-7 and abs(tr["determinant"])<1e-5
            rows.append(dict(label=label,lambda_value=lam,local_correction=-z["determinant"]/D,
                block=z,transfer=tr,controls=kw,operator_evaluations=p.evaluations));check()
        scale=(C_KM/css.radius_km)**2;a,b=[r["lambda_value"] for r in rows]
        u=abs(a-b)+max(abs(r["local_correction"]) for r in rows)
        out.append(dict(law=kind,background=css.identity,prior=prior["signed_lambda"],rows=rows,known_lambda_indicator=u,
            frequency_hz=math.sqrt(b*scale)/(2*math.pi),frequency_shift_hz=abs(math.sqrt(a*scale)-math.sqrt(b*scale))/(2*math.pi),
            decision=signed_radial_interval(b,5*u,scale=scale),numerical_components=dict(
                background=None,eos_representation="NOT_APPLICABLE_ANALYTIC_CSS",center=None,surface="EXACT_FINITE_DENSITY_BOUNDARY",
                interior=None,interface=None,exterior="NOT_APPLICABLE_RADIAL",search=max(abs(r["local_correction"]) for r in rows),
                roundoff=None,interaction=abs(a-b)),
            scope="combined center/interior/interface transfer refinement; separate error terms unknown; slow/rapid are different physical models, not numerical perturbations"))
        print("INTERFACE",kind,a,b,u,"count",total(),flush=True)
    return dict(background=css.summary(),cases=out,model_difference_hz=abs(out[0]["frequency_hz"]-out[1]["frequency_hz"]),
        polar_interface_frequency="UNKNOWN_NO_INTERFACE_POLAR_QNM",prior_fixed_frequency_line_error=g12["close_interface"]["master_line_error"])
def main():
    out=dict(schema="fullgr.G16.finite_audit.v1",scope="fixed model finite componentwise accuracy, no global bounds",
        matrix_sha256=sha(matrix),versions=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__),
        native_hashes=native,prior_artifacts={f"G{n:02d}":sha(A.parent/f"G{n:02d}/finite_audit.json") for n in (9,12,13,14,15)})
    out["analytic_fixtures"]=scalar_oracle()
    e=KRPolytrope(100.,1.);h=e.central_h_from_density(3.)
    kr=build(e,h);krf=build(e,h,rtol=2e-12,atol=2e-14,max_step_h=.0015)
    assert kr.identity==g15["background"]["identity"]
    ae=BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),completion="declared_analytic_to_zero")
    ab=build(ae,.15,max_step_h=.01)
    assert ab.identity==g12["background"]["identity"]
    out["backgrounds"]=dict(KR3=kr.summary(),KR3_refined=krf.summary(),analytic=ab.summary(),
        KR3_RM_relative=max(abs(kr.radius_km/krf.radius_km-1),abs(kr.mass_geom_km/krf.mass_geom_km-1)))
    out["spectral"]={}
    for name,b,br in [("KR3_axial_local",kr,krf),("KR3_fluid_A",kr,krf),("analytic_low_g",ab,ab),("analytic_high_p",ab,ab)]:
        out["spectral"][name]=budgets(name,b,br)
        out["usage"]=dict(counts=counts(),total_counted=total(),seconds=time.monotonic()-start);save(out)
    out["spectral"]["analytic_high_axial"]=historical_high_axial(ab)
    out["radial"]=radial_audit(kr);save(out)
    out["interface"]=layered_audit()
    # Intentional reference contamination and model mismatch (including
    # Cowling-to-full-GR). These are separate scientific axes.
    d=out["spectral"]["KR3_fluid_A"]["budget"].domain
    from dataclasses import replace
    ref=out["spectral"]["KR3_fluid_A"]["base"]["omega"]
    out["negative_reference_checks"]=dict(cowling=compare_reference(d,replace(d,boundary="cowling_no_metric_radiation"),ref,ref,real_error=0.,imag_error=None),
       units=compare_reference(d,replace(d,unit="Hz"),ref,ref,real_error=0.,imag_error=0.),
       contaminated=compare_reference(d,d,ref,ref,real_error=0.,imag_error=0.,contaminated=True))
    out["model_selection"]=dict(cowling_vs_GR="MODEL_MISMATCH; metric perturbations excluded in Cowling, not numerical roundoff",
        composition_closure="different physical equations",conversion_laws="slow vs rapid model difference",published_KR_other_rows="G14 BLOCKED_VALIDATION preserved")
    sp=out["spectral"];fx=out["analytic_fixtures"]
    ac={}
    ac["AC-G16-01"]=all(set(r["budget"].components)==set(REQUIRED_NUMERICAL) for r in sp.values()) and         any(r["decision"].unknown_real for r in sp.values()) and all(r["decision"].model_scope for r in sp.values()) and         out["interface"]["polar_interface_frequency"]=="UNKNOWN_NO_INTERFACE_POLAR_QNM" and out["radial"]["high_n"]["FE"][-1]["nodes"]==8
    ac["AC-G16-02"]=out["radial"]["neutral"]["decision"]["status"]=="NEUTRAL_UNRESOLVED" and         all(sp[n]["decision"].time_seconds is None for n in ("analytic_low_g","analytic_high_p")) and         fx["jordan"]["status"]==fx["near"]["status"]=="CONDITIONING_UNRESOLVED" and fx["simple"]["status"]=="SIMPLE_LOCAL"
    ac["AC-G16-03"]=all(v["status"]==s for v,s in zip(out["negative_reference_checks"].values(),["MODEL_MISMATCH","UNIT_MISMATCH","REFERENCE_UNRESOLVED"])) and         any(r["method"]=="G14_GL6_LD_oracle" for r in sp["KR3_fluid_A"]["budget"].reference_checks) and         any(r["method"]=="G15_time_domain" for r in sp["KR3_axial_local"]["budget"].reference_checks) and         all(r["correlation"] for x in sp.values() for r in x["budget"].reference_checks)
    ac["AC-G16-04"]=all(len(sp[n]["variants"])>=1 for n in cfg if n in spec["fixed_targets"] and n!="analytic_high_axial") and         all([r["digits"] for r in sp[n]["precision"]["rows"]]==[16,40,80] for n in cfg["precision"]["cases"]) and         all(r["base"]["status"]=="LOCAL_ROOT_VALIDATED" for r in sp.values() if "base" in r) and         all(r["correction_error"]<2e-8 for r in fx["scaling"])
    out["checks"]={k:bool(v) for k,v in ac.items()};check()
    out["usage"]=dict(counts=counts(),total_counted=total(),seconds=time.monotonic()-start,scope="final counted campaign only; actual native/production columns, background RHS, independent TOV/Ritz nodes, FE quadrature and mp exterior collocation nodes; neutral density locator checkpoint from attempt 2 excluded and separately preserved")
    save(out);print("FINAL",out["checks"],out["usage"],flush=True)
    assert all(out["checks"].values()),out["checks"]
if __name__=="__main__":main()
