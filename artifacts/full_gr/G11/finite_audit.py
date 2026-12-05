"""G11 bounded numerical evidence; no continuum certification."""
import os,sys,time,json,math
from pathlib import Path
from dataclasses import asdict
import numpy as np
import scipy
from scipy.optimize import root
from scipy.integrate import solve_ivp
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel
from compose_modes.polar import PolarOperator,NativePolarKernel
from compose_modes.axial import AxialOperator,NativeAxialKernel
from compose_modes.exterior import NativeExteriorKernel,line_distance
from compose_modes.contours import SpectralWindow,Pole,Evaluator,root_count,beyn_moments,CountError
from compose_modes.spectrum import StellarMatching,NativeMatchingKernel,solve_window
from compose_modes.operators import C_KM
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"G10"))
from precision_probe import collocate_mp

A=Path(__file__).parent;start=time.monotonic()
native=NativeMatchingKernel(os.environ["G11_NATIVE_KERNEL"])
pn=NativePolarKernel(os.environ["G07_NATIVE_KERNEL"])
an=NativeAxialKernel(os.environ["G08_NATIVE_KERNEL"])
en=NativeExteriorKernel(os.environ["G10_NATIVE_KERNEL"])
ops=[];usage=dict(cases=0,background_rhs=0,fixture_determinants=0,mp_nodes=0,independent_inside_rhs=0,auxiliary=0)
def counts():
    return dict(**usage,stellar_operator_evaluations=sum(o._used() for o in ops),
        stellar_frequency_evaluations=sum(o.frequency_calls for o in ops))
def total():
    return sum(v for k,v in counts().items() if k!="cases")
def check():
    assert total()<=200000 and usage["cases"]<=64 and time.monotonic()-start<7200,counts()
def case():
    usage["cases"]+=1;check()
def encode(v):
    if isinstance(v,np.ndarray):return encode(v.tolist())
    if isinstance(v,np.generic):return encode(v.item())
    if isinstance(v,complex):return [float(v.real),float(v.imag)]
    if isinstance(v,dict):return {str(k):encode(x) for k,x in v.items()}
    if isinstance(v,(tuple,list)):return [encode(x) for x in v]
    return v
def fixture(fun):
    def f(z):
        usage["fixture_determinants"]+=1;return fun(z)
    return f
def window(center=0j,radius=1.):
    return SpectralWindow(center,radius,sheet="entire_fixture")
def op(b,win,**kw):
    x=StellarMatching(b,win,polar_native=pn,axial_native=an,exterior_native=en,
        matching_native=native,max_operator=max(1,200000-total()-1500),**kw)
    ops.append(x);return x
def fixture_suite():
    c=window();out={}
    case();a=.2;b=-.3
    f=fixture(lambda z:native.determinant(np.diag([z-a,(z-a)/(z-b)])))
    def known_double(z,t,m):
        # Exact fixture identity, not a numerical multiplicity oracle for stars.
        return dict(accepted=abs(z-a)<1e-9 and m==2,verified_algebraic_multiplicity=2,
                    source="exact factored determinant, nonzero denominator at a")
    out["double_pole"]=asdict(solve_window(f,c,seeds=[a,a],pole_registry=[Pole(b,1)],
        n=16,validator=known_double))
    case()
    # Jordan block eigenvalue has algebraic order 2, geometric dimension 1.
    def J(z):return np.array([[z-a,1.],[0.,z-a]],complex)
    f=fixture(lambda z:native.determinant(J(z)))
    out["jordan"]=asdict(solve_window(f,c,seeds=[a],n=16,validator=known_double))
    case();f=fixture(lambda z:(z-.2)*(z-.2002))
    out["near_pair"]=asdict(solve_window(f,c,seeds=[.2,.2002],subdisks=[window(.2,5e-5),window(.2002,5e-5)],n=16))
    case();out["cluster_missing"]=asdict(solve_window(f,c,seeds=[.2],subdisks=[window(.2001,.001)],n=16))
    case();out["cancelled"]=asdict(solve_window(fixture(lambda z:z+.4j),c,seeds=[-.4j],n=8))
    case();out["boundary"]=root_count(fixture(lambda z:z-1),c,n=8)
    case();out["boundary_pole"]=root_count(fixture(lambda z:1/(z-1)),c,[Pole(1,1)],n=8)
    case();out["nan"]=root_count(fixture(lambda z:float("nan")),c)
    case();out["budget"]=root_count(fixture(lambda z:z-.1),c,budget=3)
    case();out["alias"]=root_count(fixture(lambda z:z**64),c,n=4)
    case();out["missing_candidate"]=asdict(solve_window(fixture(lambda z:z-.2),c,n=8))
    case();out["unknown_registry"]=asdict(solve_window(fixture(lambda z:z-.2),c,pole_registry_complete=False))
    case();out["zero_window"]=asdict(solve_window(fixture(lambda z:z-2),c,n=8))
    case();z=beyn_moments(lambda z:np.diag([z-.2,z+.3j]),c,N=64,rank=2);usage["auxiliary"]+=64;out["beyn"]=z
    case()
    try:root_count(lambda z:abs(z-.2),c,analytic=False)
    except CountError as exc:out["nonanalytic_rejected"]=str(exc)
    try:SpectralWindow(.1-.4j,.15)
    except CountError as exc:out["branch_rejected"]=str(exc)
    out["zero_window_physical_validator"]=asdict(solve_window(lambda z:z-.2,SpectralWindow(.2,.05)))
    assert out["double_pole"]["status"]=="COUNT_MATCHED_NUMERICALLY" and out["double_pole"]["counts"]["parent"]["winding"]==1
    assert out["double_pole"]["counts"]["parent"]["pole_count"]==1 and out["double_pole"]["roots"][0]["multiplicity"]==2
    assert out["jordan"]["status"]=="COUNT_MATCHED_NUMERICALLY" and out["jordan"]["roots"][0]["multiplicity"]==2
    assert out["near_pair"]["status"]=="COUNT_MATCHED_NUMERICALLY" and len(out["near_pair"]["roots"])==2
    assert out["cancelled"]["status"]=="COUNT_MATCHED_NUMERICALLY" and out["cancelled"]["counts"]["parent"]["pole_count"]==0
    assert out["cluster_missing"]["status"]=="INCOMPLETE_WINDOW" and not out["cluster_missing"]["roots"]
    assert out["boundary"]["status"]==out["boundary_pole"]["status"]=="BOUNDARY_OR_UNRESOLVED"
    assert all(out[k]["status"]=="INCOMPLETE_WINDOW" for k in ("nan","budget","alias","missing_candidate","unknown_registry","zero_window_physical_validator"))
    assert out["zero_window"]["status"]=="COUNT_MATCHED_NUMERICALLY" and not out["zero_window"]["roots"]
    assert min(abs(z["roots"]-.2))<1e-10 and min(abs(z["roots"]+.3j))<1e-10
    assert out["nonanalytic_rejected"] and out["branch_rejected"]
    check();return out

def axial_metric_reference(o,k):
    # Independent first-order metric propagation (G08 derived identities);
    # no RW potential integration for this check.
    w=o.frequency(k*C_KM/o.background.mass_geom_km);om=k*C_KM/o.background.mass_geom_km
    x0=.0015;s=o.reconstruct(x0,om,o.axial_regular_basis(om,x0*o.R))
    y=np.array([s["h0"],s["h1"]])/o.R
    def rhs(x,y):
        usage["independent_inside_rhs"]+=1
        q=o.q(float(x),side="interior" if x==1. else None)
        F=math.exp(q.Phi-q.Lambda);gL=o.R*(q.dPhi_dr-q.dLambda_dr)
        h0,h1=y
        return [2*h0/x+1j*(math.exp(2*q.Phi)*(o.J-2)/x**2-w*w)*h1/w,
                -1j*w*h0/F**2-gL*h1]
    z=solve_ivp(rhs,(x0,1.),y,rtol=2e-10,atol=2e-18,method="DOP853",max_step=.02)
    assert z.success
    q=o.q(1.,side="interior");F=math.exp(q.Phi-q.Lambda)
    h0,h1=z.y[:,-1];Z=F*h1
    return np.array([Z,-1j*w*h0-F*Z])

def alt_count(op,report):
    # Change only exterior path, hold actual raw interior basis at each
    # sampled point fixed. All samples stored; no ratio or phase normalization.
    rows=[];agreement=[];cache={}
    def alt(k):
        k=complex(k)
        if k in cache:return cache[k]
        mat=op.matching_matrix(k).copy();old=op.cache[k]
        e=op.ext.collocation(k*op.scale,op.R,theta=op.theta,points=96,scale=op.L)
        v=e["state"].copy();v[1]*=op.R/op.M
        if op.parity=="axial":mat[:,1]=-v
        else:
            S=old["surface_master"];mat[4,2:]=S[0]*v[1]-S[1]*v[0]
        val=native.determinant(mat);cache[k]=val
        agreement.append(dict(k=k,line=line_distance(old["exterior"],v),
            norm=float(np.linalg.norm(old["exterior"]-v)/np.linalg.norm(old["exterior"])),
            condition=e["matrix_condition"],det=val))
        check();return val
    for c in [report.counts["parent"]]+report.counts["subcontours"]:
        lev=[]
        for l in c["levels"]:
            val=np.array([alt(k) for k in l["points"]]);v=val/abs(val)
            ph=np.angle(np.roll(v,-1)*v.conj())
            lev.append(dict(N=l["N"],values=val,winding=float(sum(ph)/(2*np.pi)),
                max_phase=float(max(abs(ph))),relative_min=float(min(abs(val))/max(abs(val))),
                max_relative_det_difference=float(max(abs(val-l["values"]))/max(abs(l["values"])))))
        guards=[]
        for g in c["off_grid_guards"]:
            val=alt(g["point"]);guards.append(dict(k=g["point"],value=val,
                relative_change=float(abs(val-g["value"])/max(abs(g["value"]),1e-300))))
        rows.append(dict(window=c["window"],levels=lev,guards=guards))
    return dict(contours=rows,agreement=agreement,
        max_line=max(a["line"] for a in agreement),max_normalization=max(a["norm"] for a in agreement),
        count_agreement=all(all(abs(l["winding"]-1)<1e-8 and l["max_phase"]<2.5 and l["relative_min"]>1e-9
            and l["max_relative_det_difference"]<2e-5 for l in a["levels"])
            and all(g["relative_change"]<2e-5 for g in a["guards"]) for a in rows))

def physical(b,parity,center,radius,seed_hint):
    case();win=SpectralWindow(center,radius,parity=parity)
    p=op(b,win,rtol=1e-7,mesh=16,step=.075,endpoint=100. if parity=="polar" else 70.)
    ev=Evaluator(p.determinant,80)
    count=root_count(ev,win,n=4)
    assert count["status"]=="COUNT_STABLE_NUMERICALLY" and count["zero_count"]==1,count["status"]
    mom=beyn_moments(p.matching_matrix,win,N=16,rank=1)
    seed=complex(mom["roots"][0]);needinside=win.contains(seed);assert needinside
    print("moment",parity,seed,mom["singular_values"],"used",total(),flush=True)
    def validator(k,t,m):
        # Alternate exterior and refined interior integration/cuts/match.
        s=p.residual(k);r=op(b,win,method="compactified_collocation",rtol=2e-9,
            mesh=48,step=.035,center=.0015,surface=1e-4,match=.55,collocation_points=112,
            angle=p.theta+.1,collocation_scale=p.L*1.2)
        def ff(v):
            q=r.determinant(complex(*v));return [q.real,q.imag]
        rr=root(ff,[k.real,k.imag],tol=1e-10,options={"maxfev":22})
        z=complex(*rr.x);q=r.residual(z);assert t.contains(z)
        # Residual of independently extracted regular/free-surface solution
        # (polar) or independent first-order metric propagation (axial).
        if parity=="polar":
            o=PolarOperator(b,"equilibrated",2,native=pn)
            a=o.solve_interior(z*r.scale,center_fraction=.0015,surface_fraction=1e-4,
                  rtol=2e-9,match_fraction=.55,max_step_fraction=.035,profile_points=5)
            usage["independent_inside_rhs"]+=o.operator_evaluations;v=a["master"]
        else:
            v=axial_metric_reference(r.inside,z)
        outside=q["exterior_master"]
        # Independently rebuild collocation nodes and solve in 40/70 digits;
        # interior is still binary64, not arbitrary precision stellar BVP.
        mpvals=[]
        for dps in (40,70):
            zmp=collocate_mp(2,parity,z,b.radius_km/b.mass_geom_km,r.theta,r.L,52,dps)
            usage["mp_nodes"]+=53
            vm=zmp["state"].copy();vm[1]*=b.radius_km/b.mass_geom_km
            mpvals.append(dict(dps=dps,state=vm,state_mp=zmp["state_mp"],residual=zmp["residual"],
                line=line_distance(vm,outside),normalization=float(np.linalg.norm(vm-outside)/np.linalg.norm(outside))))
        delta=abs(z-k);indep=line_distance(v,outside)
        # Exterior contamination checked on the root, not a radiative flux
        # identity for complex frequency. Compare independently selected line.
        x=p.cache[complex(k)]["exterior"];xx=p.ext.collocation(k*p.scale,p.R,theta=p.theta,points=96,scale=p.L)
        vv=xx["state"].copy();vv[1]*=p.R/p.M
        outgoing=line_distance(x,vv);norm=float(np.linalg.norm(x-vv)/np.linalg.norm(x))
        accepted=(m==1 and s["outgoing_mismatch"]<1e-6 and s["svd_relative"]<1e-7 and
             q["outgoing_mismatch"]<1e-6 and q["svd_relative"]<1e-7 and delta<2e-6 and
             indep<2e-6 and outgoing<2e-7 and norm<2e-5 and
             max(u["line"] for u in mpvals)<2e-6 and max(u["normalization"] for u in mpvals)<2e-5)
        check()
        return dict(accepted=bool(accepted),base_residual=s,refined_root=z,refined_residual=q,
            refined_controls=r.controls,refined_root_solver_success=bool(rr.success),root_delta=delta,
            delta_real=abs(z.real-k.real),delta_imag=abs(z.imag-k.imag),
            independent_interior_master=v,independent_interior_exterior_line=indep,
            root_outgoing_line_error=outgoing,root_outgoing_normalization_error=norm,mp_exterior=mpvals,
            physical_frequency_hz=k.real*p.scale/(2*math.pi),damping_time_s=-1/(k.imag*p.scale) if k.imag<0 else None)
    report=solve_window(ev,win,seeds=[seed,seed_hint],n=4,budget=80,validator=validator)
    assert report.status=="COUNT_MATCHED_NUMERICALLY",report.unresolved_tiles
    alt=alt_count(p,report)
    assert alt["count_agreement"] and alt["max_line"]<2e-7 and alt["max_normalization"]<2e-5,alt["max_line"]
    # Constant frame transformation must multiply raw determinant by det C,
    # never erase phase. Evaluate at one actual nonzero parent-contour point.
    k=complex(report.counts["parent"]["levels"][-1]["points"][3]);mat=p.matching_matrix(k)
    if parity=="polar":
        T=np.eye(5,dtype=complex);T[:2,:2]=np.array([[1.2+.3j,.1],[.2j,.8]])
    else:T=np.diag([1.2+.3j,.8-.1j])
    base=native.determinant(mat);mut=native.determinant(mat@T)
    normerr=abs(mut/base-np.linalg.det(T))
    assert normerr<1e-10
    check();print("physical",parity,report.roots[0]["z"],report.roots[0]["validation"]["root_delta"],
         report.roots[0]["validation"]["independent_interior_exterior_line"],"used",total(),flush=True)
    return dict(report=asdict(report),primary_controls=p.controls,initial_moments=mom,
        independent_exterior_counts=alt,constant_basis_factor_error=normerr,
        root_seed_provenance="windows and extra seed selected by earlier exploratory fixed-frequency search; moment seed recomputed from actual counted contour",
        frequency_scale_rad_s_per_k=p.scale)

def main():
    result=dict(schema="ns_cowling.full_gr.G11.audit.v1",scope="two small off-cut smooth-star l=2 windows and bounded exact fixtures; no global spectrum completeness",
         versions=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__),
         native_hashes=dict(matching=native.sha256,polar=pn.sha256,axial=an.sha256,exterior=en.sha256),checks={})
    result["fixtures"]=fixture_suite();result["checks"]["AC-G11-01"]=True
    case();b=solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
        completion="declared_analytic_to_zero"),central_h=.15,max_step_h=.01)
    usage["background_rhs"]+=b.nfev;result["background"]=b.summary()
    results={}
    results["polar"]=physical(b,"polar",.1715-2e-6j,.008,.17153392690126096-6.928640423164345e-8j)
    results["axial"]=physical(b,"axial",.2345-.2345j,.015,.23448674989077606-.23448915649264612j)
    result["stellar"]=results
    result["checks"]["AC-G11-02"]=all(r["report"]["counts"]["parent"]["zero_count"]==1 and
        r["independent_exterior_counts"]["count_agreement"] and
        all(c["zero_count"]==1 for c in r["report"]["counts"]["subcontours"]) for r in results.values())
    result["checks"]["AC-G11-03"]=all(r["report"]["status"]=="COUNT_MATCHED_NUMERICALLY" and
        r["report"]["counts"]["recovered_multiplicity"]==1 and
        not r["report"]["unresolved_tiles"] for r in results.values()) and result["fixtures"]["cluster_missing"]["status"]=="INCOMPLETE_WINDOW"
    result["checks"]["AC-G11-04"]=all(r["report"]["roots"][0]["validation"]["accepted"] and
        r["report"]["duplicates"] and r["constant_basis_factor_error"]<1e-10 for r in results.values())
    result["checks"]={k:bool(v) for k,v in result["checks"].items()}
    check();result["usage"]=dict(counts=counts(),total_counted=total(),seconds=time.monotonic()-start,
        scope="final campaign only: determinant fixtures, actual interior/exterior operator counters, frequency evaluations, high-precision collocation nodes and independent interior RHS; exploratory, symbolic and regression separate")
    (A/"finite_audit.json").write_text(json.dumps(encode(result),indent=2,allow_nan=False)+"\n")
    print("FINAL",result["checks"],result["usage"],flush=True)
    assert all(result["checks"].values()),result["checks"]
if __name__=="__main__":main()
