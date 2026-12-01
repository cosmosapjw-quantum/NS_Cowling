"""G13 bounded numerical campaign: identity separate from root existence."""
from dataclasses import asdict,replace
import os,sys,time,json,math,hashlib
from pathlib import Path
import numpy as np
import scipy
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel
from compose_modes.polar import NativePolarKernel
from compose_modes.lowfreq import NativeLowFrequencyKernel
from compose_modes.axial import NativeAxialKernel
from compose_modes.exterior import NativeExteriorKernel,line_distance
from compose_modes.spectrum import StellarMatching,NativeMatchingKernel
from compose_modes.contours import SpectralWindow
from compose_modes.mode_profiles import ProfiledPolarMatching,axial_profile
from compose_modes.mode_identity import *
from compose_modes.continuation import *
from compose_modes.radial import KRPolytrope,RadialProblem,NativeRadialKernel
from compose_modes.operators import C_KM

A=Path(__file__).parent;start=time.monotonic()
pn=NativePolarKernel(os.environ["G07_NATIVE_KERNEL"]);an=NativeAxialKernel(os.environ["G08_NATIVE_KERNEL"])
en=NativeExteriorKernel(os.environ["G10_NATIVE_KERNEL"]);mn=NativeMatchingKernel(os.environ["G11_NATIVE_KERNEL"])
ln=NativeLowFrequencyKernel(os.environ["G12_LOW_NATIVE"]);rn=NativeRadialKernel(os.environ["G05_NATIVE_KERNEL"])
ops=[];rad=[];usage=dict(cases=0,background_rhs=0,profile_samples=0,fixture_eigensolves=0,fixture_quadrature=0,auxiliary=0)
def counts():return dict(**usage,operator_evaluations=sum(o._used() for o in ops)+sum(o.evaluations for o in rad))
def total():return sum(v for k,v in counts().items() if k!="cases")
def check():assert total()<=200000 and usage["cases"]<=64 and time.monotonic()-start<7200,counts()
def case():usage["cases"]+=1;check()
def cap():return max(1,200000-total()-1000)
def encode(v):
    if isinstance(v,np.ndarray):return encode(v.tolist())
    if isinstance(v,np.generic):return encode(v.item())
    if isinstance(v,complex):return [float(v.real),float(v.imag)]
    if isinstance(v,dict):return {str(k):encode(x) for k,x in v.items()}
    if isinstance(v,(tuple,list)):return [encode(x) for x in v]
    if hasattr(v,"__dataclass_fields__"):return encode(asdict(v))
    return v
def build(h=.15,S=300.):
    case();b=solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.,susceptibility_mev=S),
        completion="declared_analytic_to_zero"),central_h=h,max_step_h=.01)
    usage["background_rhs"]+=b.nfev;check();return b
def fixture(i,k,v,err=0.,m=1,sector="fixture",status="EXACT_FIXTURE"):
    return ModeSample(i,sector,2,complex(k),err,status,np.asarray(v,complex) if v is not None else None,m,{"kind":"analytic_fixture"})

def fixtures():
    result={};case()
    g=.16;fine=np.linspace(-1.,1.,41)
    # Two orthogonal restoring coordinates; exact eigenvalue formula and
    # independent numerical Hermitian diagonalization. Frequency shifted
    # positive. Profiles carry arbitrary complex normalizations.
    def solve(t,prev):
        H=np.array([[3+t,g],[g,3-t]])
        val,v=np.linalg.eigh(H);usage["fixture_eigensolves"]+=1
        np.testing.assert_allclose(val,[3-math.hypot(t,g),3+math.hypot(t,g)],atol=2e-15)
        return [fixture(f"ac:{t:.8f}:{j}",val[j],v[:,j]*np.exp(1j*(2*t+j))*(1e-90 if j else 1e90)) for j in range(2)]
    q=continue_branch(fine,solve,budget=41,min_overlap=.9,margin=.06,max_relative_step=2)
    c=continue_branch([-1.,1.],solve,budget=2,min_overlap=.9,margin=.06,max_relative_step=2)
    cmp=compare_path_refinement(c,q)
    chars=[]
    for r in q["rows"]:
        vals=[]
        for v in r["roots"]:
            z=np.asarray(v.profile);z=z/max(abs(z));z/=np.linalg.norm(z)
            vals.append(dict(root=v.root_id,eigenvalue=v.omega.real,pressure_character=float(abs(z[0])**2),
                buoyancy_character=float(abs(z[1])**2),branch=r["branch_ids"].get(v.root_id)))
        chars.append(dict(t=r["parameter"],modes=vals))
    assert all(r["branch_ids"] and not (r["report"] and r["report"].ambiguities) for r in q["rows"])
    assert cmp["status"]=="AMBIGUOUS_IDENTITY" and len(c["rows"][-1]["branch_ids"])==2
    assert chars[0]["modes"][0]["pressure_character"]>.99 and chars[-1]["modes"][0]["buoyancy_character"]>.99
    assert abs(chars[len(chars)//2]["modes"][0]["pressure_character"]-.5)<1e-12
    result["avoided_crossing"]=dict(fine=q,coarse=c,coarse_vs_fine=cmp,characters=chars,gap_min=2*g,
        interpretation="exact 2x2 conservative coupled restoring-channel fixture; not a stellar avoided crossing")
    case()
    a=fixture("a",1,[1,0]);b=fixture("b",2,[0,1]);c=fixture("c",.9,[0,1e120j]);d=fixture("d",2.1,[-1e-130,0])
    r=assign_step([a,b],[c,d],max_relative_step=2)
    assert {v["previous"]:v["current"] for v in r.assignments}=={"a":"d","b":"c"}
    result["frequency_reversal"]=r
    case()
    x=np.eye(4)[:,:2];y=x@np.array([[1,2j],[.2j,1]])*np.array([1e-140,1e140])
    deg=compare_subspaces(x,y,np.arange(1.,5.));bad=compare_subspaces(x,np.column_stack([x[:,0],x[:,0]]))
    assert deg["status"]=="SUBSPACE_MATCH" and min(deg["principal_cosines"])>1-1e-12 and bad["status"]=="AMBIGUOUS_IDENTITY"
    r=assign_step([fixture("a",1,x[:,0]),fixture("b",1,x[:,1])],
        [fixture("c",1,y[:,0]),fixture("d",1,y[:,1])])
    assert not r.assignments and r.ambiguities[0]["subspace"]["status"]=="SUBSPACE_MATCH"
    near=assign_step([fixture("u",1,[1,0],err=1e-6),fixture("v",1.000002,[0,1],err=1e-6)],
       [fixture("w",1,[1,1],err=1e-6),fixture("z",1.000002,[1,-1],err=1e-6)])
    assert not near.assignments and near.ambiguities[0]["kind"]=="DEGENERATE_SUBSPACE"
    result["degeneracy"]=dict(subspace=deg,rank_collapse=bad,exact=r,near=near)
    case()
    jordan=local_adjoint_condition(np.array([[0,1],[0,0]],complex),np.eye(2))
    simple=local_adjoint_condition(np.diag([0,1]),np.eye(2))
    full=local_adjoint_condition(np.eye(2),np.eye(2))
    mult=assign_step([fixture("J",1,[1,0],m=2)],[fixture("J2",1,[1,0],m=2)])
    assert jordan["status"]==full["status"]=="AMBIGUOUS_IDENTITY" and simple["status"]=="SIMPLE_ROOT_PAIRING" and not mult.assignments
    result["adjoint"]=dict(jordan=jordan,simple=simple,full_rank=full,multiple=mult)
    case()
    missing=continue_branch([0,1,2,3],lambda t,p:[] if t==1 else [fixture(str(t),1,[1,0])],budget=4)
    assert missing["rows"][2]["branch_ids"]==missing["rows"][3]["branch_ids"]=={}
    dup=assign_step([a],[c,c]);un=assign_step([a],[c,fixture("bad",1.1,None,status="UNRESOLVED_ROOT")])
    assert not dup.assignments and not un.assignments
    result["missing_duplicate"]=dict(missing=missing,duplicate=dup,unresolved_competitor=un)
    # Analytic regular Dirichlet SL fixture: sin((n+1) pi x), n=0..5.
    case();xx=np.linspace(0,1,257);rows=[]
    for n in range(6):
        v=np.sin((n+1)*np.pi*xx);z=radial_nodes(v*np.exp(1j*.73),sector="radial",self_adjoint=True)
        assert z==n;rows.append(dict(n=n,nodes=z,eigenvalue=((n+1)*math.pi)**2))
    try:radial_nodes(np.sin(3*np.pi*xx),sector="polar",self_adjoint=True)
    except IdentityError as exc:rejected=str(exc)
    else:raise AssertionError("complex QNM node rule promoted")
    result["radial_analytic"]=dict(rows=rows,rejected_polar=rejected,
        complex_shape=near_real_profile_diagnostic([1,1j,-1]))
    # Exact planar deep-water interface gravity wave fixture, no stellar
    # interpretation. The profile weight includes the density on each side.
    case();qz=np.linspace(-1.,1.,513);a0=20.;rho=np.where(qz<0,2.,1.)
    # integrate separately at z=0 to avoid smearing density discontinuity
    def band(N,delta):
        z=np.linspace(0,delta,N);integrand=np.exp(-2*a0*z)
        return np.trapezoid(integrand,z)
    ref=(1-math.exp(-2*a0*.1))/(1-math.exp(-2*a0))
    loc=[band(N,.1)/band(N,1.) for N in (129,513,2049)]
    usage["fixture_quadrature"]+=2*(129+513+2049)
    # Exact dispersion from continuity of interface displacement and pressure.
    omega2=9.81*a0*(2-1)/(2+1)
    result["interface_fixture"]=dict(omega2=omega2,zero_jump_omega2=0.,band=.1,analytic_fraction=ref,
        numerical_fractions=loc,scope="Newtonian two half spaces, finite observation interval; not a stellar i-mode")
    assert abs(loc[-1]-ref)<1e-4
    check();return result

def op(b,k,parity,closure,*,fine=False):
    r=max(abs(k)*.10,1e-4)
    win=SpectralWindow(k,r,ell=2,parity=parity)
    kw=dict(polar_native=pn,axial_native=an,exterior_native=en,matching_native=mn,
       closure=closure,method="compactified_collocation",rtol=8e-9 if fine else 2e-8,
       center=.0015,surface=2e-4,step=.04 if fine else .05,mesh=32,
       angle=math.pi/2 if parity=="polar" else None,collocation_points=112 if parity=="polar" else 96,
       collocation_scale=20. if abs(k)<.03 else None,max_operator=cap())
    o=ProfiledPolarMatching(b,win,low_native=ln,**kw) if parity=="polar" else StellarMatching(b,win,**kw)
    ops.append(o);return o
def local_root(b,seed,parity,closure,*,origin,tag,adjoint=False):
    case();o=op(b,seed,parity,closure)
    h=1e-7 if abs(seed)<.03 else 1e-6;k=complex(seed);f=o.determinant(k)
    D=(o.determinant(k+h)-f)/h;trace=[]
    assert abs(D)>0 and np.isfinite(D)
    for j in range(5):
        delta=f/D;trace.append(dict(k=k,det=f,correction=delta))
        k-=delta
        f=o.determinant(k);check()
        if abs(f/D)<3e-10:break
    res=o.residual(k)
    # Independent exterior contour, same actual interior frames.
    e=o.ext.contour(k*o.scale,o.R,theta=o.theta,endpoint=o.endpoint,order=18,
        rtol=2e-10,budget=min(cap(),max(1,o.max_operator-o._used())))
    v=e["state"].copy();v[1]*=o.R/o.M
    m=o.matching_matrix(k).copy()
    if parity=="polar":
        S=o.cache[k]["surface_master"];m[4,2:]=S[0]*v[1]-S[1]*v[0]
    else:m[:,1]=-v
    alt=abs(mn.determinant(m)/D)
    err=float(max(abs(f/D),alt,2e-9))
    line=line_distance(v,o.cache[k]["exterior"])
    norm=float(np.linalg.norm(v-o.cache[k]["exterior"])/np.linalg.norm(v))
    rank_indicator=float(res["singular_values"][-2]/res["singular_values"][0]);ok=rank_indicator>1e-8 and abs(f/D)<2e-7 and alt<2e-7 and line<2e-6 and norm<2e-5 and res["outgoing_mismatch"]<2e-6 and res["svd_relative"]<1e-7
    assert ok,(tag,k,abs(f/D),alt,line,norm,res["outgoing_mismatch"],res["svd_relative"])
    if parity=="polar":
        p=o.profile_at(k,points=65);q=o.profile_at(k,points=129)
        d=p["diagnostics"];df=q["diagnostics"]
        for a in (p,q):
            a["diagnostics"]["radial_sign_diagnostic"]=near_real_profile_diagnostic(a["diagnostics"]["radial_profile"])
            a["diagnostics"]["tangential_sign_diagnostic"]=near_real_profile_diagnostic(a["diagnostics"]["tangential_profile"])
        ad=o.adjoint_at(k,h=h) if adjoint else None
    else:
        p=axial_profile(o,k,points=65);q=axial_profile(o,k,points=129)
        ad=None
    usage["profile_samples"]+=194
    # Actual root identity includes the unnormalized complex result and
    # exact background identity; no order-dependent family label.
    rid=hashlib.sha256(repr((b.identity,closure,parity,2,k.real.hex(),k.imag.hex(),o.method,o.center,o.surface,o.rtol)).encode()).hexdigest()[:24]
    provenance=dict(tag=tag,background=b.identity,k=k,closure=closure,source_commit="01e0f91ec99c199b0b4f19e9763b5585fe5e1724",
       origin=origin,scope="local validated root; no new root count or independent global family anchor",
       damping_status="DAMPING_NOT_REASSESSED",parameter_coordinate="physical_omega_rad_s_for_assignment",
       comparison_space=f"G13:{parity}:x=.01..99:65:half_density",
       local_rank_one_indicator=True,next_singular_ratio=rank_indicator,algebraic_multiplicity="NOT_COUNTED_G13")
    a=ModeSample(rid,parity,2,k*o.scale,err*o.scale,"LOCAL_ROOT_VALIDATED",p["profile"],None,provenance)
    af=replace(a,profile=q["profile"],provenance={**provenance,"comparison_space":f"G13:{parity}:x=.01..99:129:half_density"})
    record=dict(sample=a,refined_sample=af,coarse_profile=p,fine_profile=q,trace=trace,k=k,omega=k*o.scale,
       frequency_hz=k.real*o.scale/(2*math.pi),error_k_indicator=err,root_correction=abs(f/D),alternate_root_correction=alt,
       exterior_line=line,exterior_normalization=norm,controls=o.controls,adjoint=ad,
       phase_scale_invariance=profile_overlap(p["profile"],p["profile"]*1e120*np.exp(.73j)))
    check();print("root",tag,k,"Hz",record["frequency_hz"],"res",res["outgoing_mismatch"],"used",total(),flush=True)
    return record
def paths():
    bgs={h:build(h) for h in (.15,.1515,.153)}
    result={};track={};fine_track={}
    recs={}
    # Two polar and one axial branches; both polar candidates considered
    # jointly at every point, not independently frequency-sorted.
    seeds=[.17153392690126096-6.928640423164345e-8j,
        .11110049984258502-1.7072133719335062e-6j,
        .23448674989077606-.23448915649264612j,
        .04500740304904393-9.574438793472477e-6j]
    prev=None
    for h,b in bgs.items():
        rows=[]
        for j,k0 in enumerate(seeds):
            parity="axial" if j==2 else "polar"
            k=k0 if prev is None else prev[j]["k"]*(h/(h-.0015))
            a=local_root(b,k,parity,"equilibrated",origin=(("G11 predecessor seed" if j in (0,2) else "G13 exploratory seed") if prev is None else prev[j]["sample"].root_id),
                tag=f"hc={h:.4f}/candidate={j}",adjoint=prev is None and j==0)
            rows.append(a)
        prev=rows;recs[h]=rows
    Hpath=tuple(bgs)
    coarse=continue_branch(Hpath,lambda h,p:[z["sample"] for z in recs[h]],budget=3,min_overlap=.9)
    fine=continue_branch(Hpath,lambda h,p:[z["refined_sample"] for z in recs[h]],budget=3,min_overlap=.9)
    step=continue_branch([Hpath[0],Hpath[-1]],lambda h,p:[z["refined_sample"] for z in recs[h]],budget=2,min_overlap=.9)
    cmp=compare_path_refinement(coarse,fine);cmp2=compare_path_refinement(step,fine)
    assert cmp["status"]==cmp2["status"]=="REFINEMENT_AGREES"
    assert all(len(r["branch_ids"])==4 for r in fine["rows"])
    # Unrestricted profile-only cross comparison, distinct from frequency gates.
    cross=[]
    for l,r in zip(Hpath,Hpath[1:]):
        aa=[z["refined_sample"] for z in recs[l] if z["sample"].sector=="polar"]
        bb=[z["refined_sample"] for z in recs[r] if z["sample"].sector=="polar"]
        cross.append(dict(previous=[z.root_id for z in aa],current=[z.root_id for z in bb],
           overlaps=np.array([[profile_overlap(a.profile,b.profile) for b in bb] for a in aa])))
    result["enthalpy"]=dict(backgrounds={str(h):b.summary() for h,b in bgs.items()},roots=recs,cross_profile_overlaps=cross,coarse_profiles=coarse,
        fine_profiles=fine,coarse_step=step,quadrature_refinement=cmp,parameter_refinement=cmp2)
    # Change only susceptibility at fixed equilibrium. Hc and geometry
    # checked separately, not presumed equal from matching EOS names.
    Svals=(300.,270.75,243.);records={};base=bgs[.15];k=.005060154108940821-1.90085076516439e-15j
    for i,S in enumerate(Svals):
        b=base if i==0 else build(.15,S)
        if i:k=records[Svals[i-1]]["k"]*math.sqrt(S/Svals[i-1])
        a=local_root(b,k,"polar","frozen_composition",origin="G12 low-g candidate" if i==0 else records[Svals[i-1]]["sample"].root_id,
           tag=f"S={S:.6f}/low_g",adjoint=False)
        a["background_summary"]=b.summary()
        a["geometry_relative"]=max(abs(b.radius_km/base.radius_km-1),abs(b.mass_geom_km/base.mass_geom_km-1))
        records[S]=a
    g=continue_branch(Svals,lambda s,p:[records[s]["sample"]],budget=3)
    gf=continue_branch(Svals,lambda s,p:[records[s]["refined_sample"]],budget=3)
    gs=continue_branch([Svals[0],Svals[-1]],lambda s,p:[records[s]["refined_sample"]],budget=2)
    cmp=compare_path_refinement(g,gf);cmp2=compare_path_refinement(gs,gf)
    slope=math.log(records[Svals[-1]]["frequency_hz"]/records[Svals[0]]["frequency_hz"])/math.log(Svals[-1]/Svals[0])
    assert cmp["status"]==cmp2["status"]=="REFINEMENT_AGREES" and .3<slope<.7 and max(z["geometry_relative"] for z in records.values())<1e-10
    result["stratification"]=dict(roots=records,coarse_profiles=g,fine_profiles=gf,coarse_step=gs,quadrature_refinement=cmp,
        parameter_refinement=cmp2,log_frequency_susceptibility_slope=slope,scope="finite nonzero susceptibility path, not zero-limit proof")
    # Family evidence is independent of IDs. f/p/g proposals based on actual
    # profiles and restoring response, no ordinal label from sorted roots.
    # Preserve G12 additional higher-frequency polar candidate as a
    # single-point identity diagnostic; no continuation asserted.
    higher=local_root(base,.28499537221310595-2.5965243363405028e-11j,"polar","equilibrated",
        origin="G12 overlap candidate",tag="hc=.15/higher_polar")
    result["higher_polar_anchor"]=higher
    family=[]
    for j,a in enumerate(recs[Hpath[0]]+[higher]):
        v=a["sample"]
        if v.sector=="axial":
            ident=classify(v,anchor=dict(kind="NONROTATING_AXIAL_GR_MASTER",source="theory/fullgr/axial.md; Kokkotas-Schmidt Sec 4.2.2",
                finite_frequency=True,covariant_fluid_current_zero=True),continuity="CONTINUOUS_LOCAL_BRANCH")
        else:
            d=a["fine_profile"]["diagnostics"];n=d["radial_sign_diagnostic"]["sign_changes"]
            # Only record alternative f/p hypotheses, not theorem or frequency order.
            ident=classify(v,diagnostics=dict(barotropic_smooth=True,near_real_W=d["radial_sign_diagnostic"],
                near_real_V=d["tangential_sign_diagnostic"],compression_proxy=d["compression_proxy"],
                buoyancy_proxy=d["buoyancy_proxy"],metric_norm_proxy=d["metric_norm_proxy"],
                fluid_norm_proxy=d["fluid_norm_proxy"],candidate_character="f_like" if n==0 else "p_like" if n is not None else "mixed_or_w",
                source="KHA Sec IV.B; AK 1997 Sec 3; no source-calibrated anchor"),continuity="CONTINUOUS_LOCAL_BRANCH" if a is not higher else "SINGLE_POINT_ONLY")
        family.append(dict(root=v.root_id,identity=ident))
    v=records[Svals[0]]["sample"];family.append(dict(root=v.root_id,identity=classify(v,diagnostics=dict(stratification_response=True,
        susceptibility_slope=slope,geometry_fixed=True,core_fraction=records[Svals[0]]["fine_profile"]["diagnostics"]["core_fraction"],
        source="KHA Sec IV.A g0 convention; composition buoyancy response; no highest-g anchor"),
        continuity="CONTINUOUS_LOCAL_BRANCH")))
    prior=json.loads((A.parent/"G12"/"finite_audit.json").read_text())["close_interface"]
    interface=ModeSample("G12_close_interface_response","polar",2,2*math.pi*(2400-12j),0.,"FIXED_FREQUENCY_RESPONSE",None,1,
        {"source":"G12 finite_audit close_interface", "gap_km":prior["radius_gap_km"]})
    family.append(dict(root=interface.root_id,identity=classify(interface,diagnostics=dict(interface_response=True,
        source="G09 fixed-frequency junction; KHA Sec IV.A; no stellar interface eigenpair"))))
    result["family"]=family
    check();return result

def radial():
    case();e=KRPolytrope(100.,1.);b=solve_background(e,central_h=e.central_h_from_density(3.))
    usage["background_rhs"]+=b.nfev;p=RadialProblem(b,"equilibrated",native_kernel=rn);rad.append(p)
    prior=json.loads((A.parent/"G12"/"finite_audit.json").read_text())["radial"]
    lam=prior["lambda8"];z=p.direct_shoot(lam,rtol=2e-10,budget=cap())
    assert z["node_count"]==8 and z["match_relative"]<1e-5
    v=ModeSample("radial-n8-G12-rechecked","radial",0,math.sqrt(lam*p.scale),1e-3,"SIGNED_RADIAL_ROOT_VALIDATED",None,1,
         {"source":"G12 radial n8; actual independent G05 displacement integration"})
    q=classify(v,anchor={"kind":"SELF_ADJOINT_NODE_COUNT","source":"KR gr-qc/0011093 p.3; G12 phase+FE+direct node count","direct":z},radial_order=8)
    check();return dict(lambda8=lam,frequency_hz=v.omega.real/(2*math.pi),direct=z,identity=q)
def main():
    result=dict(schema="ns_cowling.full_gr.G13.audit.v1",scope="finite analytic fixtures and smooth-star local branch profiles; no new root count or all-family certification",
        versions=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__),
        native_hashes=dict(polar=pn.sha256,axial=an.sha256,exterior=en.sha256,matching=mn.sha256,low=ln.sha256,radial=rn.sha256),
        checks={})
    result["fixtures"]=fixtures();result["physical"]=paths();result["radial"]=radial()
    p=result["physical"];rows=[r for a in p["enthalpy"]["roots"].values() for r in a]+list(p["stratification"]["roots"].values())+[p["higher_polar_anchor"]]
    result["checks"]["AC-G13-01"]=all(abs(r["phase_scale_invariance"]-1)<1e-12 for r in rows) and          all(v["family"] is None for v in result["fixtures"]["frequency_reversal"].assignments) and          all(p[x]["quadrature_refinement"]["status"]=="REFINEMENT_AGREES" for x in ("enthalpy","stratification"))
    result["checks"]["AC-G13-02"]=result["fixtures"]["avoided_crossing"]["coarse_vs_fine"]["status"]=="AMBIGUOUS_IDENTITY" and          all(p[x]["parameter_refinement"]["status"]=="REFINEMENT_AGREES" for x in ("enthalpy","stratification"))
    result["checks"]["AC-G13-03"]=result["fixtures"]["degeneracy"]["subspace"]["status"]=="SUBSPACE_MATCH" and          result["fixtures"]["degeneracy"]["rank_collapse"]["status"]=="AMBIGUOUS_IDENTITY" and          result["fixtures"]["adjoint"]["jordan"]["status"]=="AMBIGUOUS_IDENTITY"
    result["checks"]["AC-G13-04"]=result["radial"]["identity"].overtone==8 and          all(x["identity"].overtone is None for x in p["family"]) and          sum(x["identity"].family=="w" for x in p["family"])==1 and          all(x["identity"].family is None for x in p["family"] if x["identity"].sector=="polar") and \
         p["enthalpy"]["roots"][.15][3]["fine_profile"]["diagnostics"]["radial_sign_diagnostic"]["sign_changes"]==0
    result["checks"]={k:bool(v) for k,v in result["checks"].items()}
    check();result["usage"]=dict(counts=counts(),total_counted=total(),seconds=time.monotonic()-start,
        scope="final campaign only; actual operator counters, background RHS, profile samples and fixture eigensolves/quadrature; exploratory and regressions separate")
    (A/"finite_audit.json").write_text(json.dumps(encode(result),indent=2,allow_nan=False)+"\n")
    print("FINAL",result["checks"],result["usage"],flush=True)
    assert all(result["checks"].values())
if __name__=="__main__":main()
