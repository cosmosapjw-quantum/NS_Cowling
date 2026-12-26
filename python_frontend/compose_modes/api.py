"""Public scoped dispatch. A missing implementation is never a Cowling solve."""
import math
from dataclasses import asdict,is_dataclass
import numpy as np
from scipy.optimize import root
from .contracts import *
from .provenance import runtime_identity,environment_identity,verify_build,BuildError
from .background import Background,BackgroundEOS,BackgroundError,solve_background,NativeKernel
from .material import MaterialModel,MaterialError
from .radial import KRPolytrope,RadialProblem,NativeRadialKernel
from .dipole import DipoleProblem,NativeDipoleKernel
from .radial_hp import HighOvertoneRadialProblem
from .polar import NativePolarKernel
from .axial import NativeAxialKernel
from .exterior import NativeExteriorKernel,line_distance
from .lowfreq import NativeLowFrequencyKernel,AllVPolarMatching
from .spectrum import StellarMatching,NativeMatchingKernel,solve_window
from .contours import SpectralWindow,root_count,Evaluator
from .zero_frequency import zero_frequency_sector
from .continuation import assign_step
from .mode_identity import ModeSample
from .operators import C_KM
from . import css_spectrum

def plain(v):
    if isinstance(v,np.ndarray):return plain(v.tolist())
    if isinstance(v,np.generic):return plain(v.item())
    if isinstance(v,complex):return quantity(v.real,v.imag,"1")
    if is_dataclass(v):return plain(asdict(v))
    if isinstance(v,dict):return {str(k):plain(x) for k,x in v.items()}
    if isinstance(v,(list,tuple)):return [plain(x) for x in v]
    if type(v) is float and not math.isfinite(v):raise ContractError("nonfinite solver output")
    return v

def fail(status,reason,backend,provenance=None,evaluations=0):
    return make_result(execution=dict(status=status,reason=str(reason),backend=backend,evaluations=evaluations),provenance=provenance or {})
def preflight(c):
    b,p,s,a=(c[k] for k in ("background","perturbation","spectral_domain","accuracy"))
    if a["precision_digits"]!=16:return "full BVP precision other than binary64 not implemented"
    if b["kind"]=="css":return css_spectrum.preflight(c)
    if b["kind"] not in ("kr_polytrope","analytic"):return "material model adapter unavailable"
    if p.get("rotation") is not None or p.get("coupling") is not None:return "rotation/coupled material not implemented"
    if p["closure"] not in ("equilibrated","frozen_composition"):return "closure unsupported"
    if b["kind"]=="kr_polytrope" and p["closure"]=="frozen_composition":return "KR model has no frozen response"
    kind=s["kind"];sector=p["sector"];ell=p["ell"]
    if kind=="interface_radial_bracket" or "conversion" in p:return "interface laws require a CSS material"
    if kind=="branch_samples":
        return None if sector in ("axial","polar") and ell>=2 and a["backend"]=="python_reference" else "branch comparison scope (profile assignment only, Python reference)"
    if kind=="dipole_bracket":
        if sector!="dipole" or ell!=1 or p["boundary"]!="COM_fixed":
            return "real dipole bracket requires the COM-fixed ell=1 dipole"
        if b["kind"]=="kr_polytrope" and b["index"]!=1.:
            return "dipole endpoint requires smooth n=1 surface law"
        if set(a) & {"method","angle","collocation_points","chart","count_n","step"}:
            return "unsupported controls for the dipole bracket"
        return None
    if kind=="radial_interval":
        return None if sector=="radial" and ell==0 and p["boundary"]=="free_surface" else "signed radial interval requires radial free surface"
    if kind=="zero_sector":
        return None if sector in ("axial","polar") and p["boundary"]=="stationary_constraint" else "stationary constraint scope"
    if not (sector in ("polar","axial") and ell>=2 and p["boundary"]=="retarded_outgoing"):return "radiative outgoing sector unsupported"
    if s["sheet"]!="retarded_right_upper_ray":return "branch sheet not implemented"
    if sector=="polar" and b["kind"]=="kr_polytrope" and b["index"]!=1.:return "polar endpoint scope n=1"
    if kind=="response_points" and (sector!="axial" or s["source"]["kind"]!="axial_master_derivative_jump"):return "only prescribed axial master jump response"
    return None

def prepare(b,a,build):
    if b["kind"]=="css":return css_spectrum.background(b,a,build)
    if b["kind"]=="kr_polytrope":
        e=KRPolytrope(b["K_km2"],b["index"]);h=e.central_h_from_density(b["rho_c_1e15"])
    else:
        e=BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=b["quartic_mev"],susceptibility_mev=b["susceptibility_mev"]),
                                      completion="declared_analytic_to_zero");h=b["central_h"]
    return solve_background(e,central_h=h,rtol=b.get("rtol",1e-10),max_step_h=b.get("max_step_h",.003),
                            max_evaluations=a["operator_budget"],native_kernel=NativeKernel(build["path"]) if build else None)
def matcher(b,p,a,win,build,cap,*,alternate=False):
    kw=dict(closure=p["closure"],rtol=a["rtol"],mesh=a["mesh"],center=a.get("center",.0015),surface=a.get("surface",1e-4),
            match=a.get("match",.45),step=a.get("step",.05),method=a.get("method","compactified_collocation"),
            collocation_points=a.get("collocation_points",64),angle=a.get("angle",None),max_operator=max(1,cap))
    if alternate:
        kw["method"]="complex_contour" if kw["method"]=="compactified_collocation" else "compactified_collocation"
    if build:
        path=build["path"];kw.update(polar_native=NativePolarKernel(path),axial_native=NativeAxialKernel(path),
            exterior_native=NativeExteriorKernel(path),matching_native=NativeMatchingKernel(path))
    cls=AllVPolarMatching if p["sector"]=="polar" and a.get("chart","LD")=="allV" else StellarMatching
    if cls is AllVPolarMatching and build:kw["low_native"]=NativeLowFrequencyKernel(build["path"])
    return cls(b,win,**kw)

def execute_case(c,build=None):
    validate_case(c)
    b,p,s,a=(c[k] for k in ("background","perturbation","spectral_domain","accuracy"))
    backend=a["backend"];prov=dict(source=runtime_identity(),environment=environment_identity(),request_sha256=digest_obj(c),
        physical_request_sha256=digest_obj(dict(background=b,perturbation=p)),domain_sha256=digest_obj(s),
        requested_backend=backend,build=None if build is None else {k:build[k] for k in ("key","sha256","identity")},
        convention="exp(-i omega t); infinity normalized; spherical harmonics; no implicit m expansion",
        distribution="LOCAL_RESEARCH_NOT_CERTIFIED; redistribution BLOCKED_LICENSE_CLEARANCE")
    reason=preflight(c)
    if reason:return fail("UNSUPPORTED_MODEL",reason,backend,prov)
    if (backend=="fortran_native")!=(build is not None):return fail("BLOCKED_ENV","explicit requested backend unavailable",backend,prov)
    if build:
        try:verify_build(build)
        except (ValueError,OSError) as e:return fail("BLOCKED_ENV",e,backend,prov)
    used=0;ops=[];extra=0
    def count():
        return used+extra+sum(o._used() if isinstance(o,StellarMatching) else o.evaluations for o in ops)
    def cap():return max(1,a["operator_budget"]-count())
    def completed(**kw):
        need(count()<=a["operator_budget"],"RESOURCE_LIMIT completed case count")
        return make_result(execution=dict(status="COMPLETED",reason=None,backend=backend,evaluations=count()),provenance=prov,**kw)
    try:
        if s["kind"]=="branch_samples":
            def group(k):
                return [ModeSample(x["id"],p["sector"],p["ell"],complex_of(x["omega"],"rad/s"),x["error"],
                   x["root_status"],np.array([complex_of(q,"1") for q in x["profile"]]),x["multiplicity"],
                   dict(comparison_space=x["comparison_space"],local_rank_one_indicator=x.get("local_rank_one_indicator",False))) for x in s[k]]
            z=assign_step(group("previous"),group("current"))
            return completed(response=[dict(kind="BRANCH_ASSIGNMENT",status="AMBIGUOUS_IDENTITY" if z.ambiguities else "CONTINUOUS_LOCAL_BRANCH",evidence=plain(z),scope="supplied finite profiles; not fresh eigenvalue solves")])
        star=prepare(b,a,build);used=star.nfev;prov["background"]=plain(star.summary())
        need(used<a["operator_budget"],"RESOURCE_LIMIT background")
        sector=p["sector"];ell=p["ell"];m=p["m"]
        if b["kind"]=="css":
            budget=css_spectrum.OperatorBudget(cap(),a["frequency_budget"])
            ops.append(budget)
            data=css_spectrum.solve(star,p,s,a,build,budget,plain)
            return completed(**data)
        if s["kind"]=="zero_sector":
            z=zero_frequency_sector(star,"frozen" if p["closure"]=="frozen_composition" else "equilibrated",mesh=min(64,a["mesh"]))
            extra+=min(64,a["mesh"])
            zero = plain(z)
            if (sector == "polar" and ell >= 2 and b["kind"] == "kr_polytrope"
                    and b["index"] == 1 and p["closure"] == "equilibrated"):
                from .stationary_currents import current_graph
                size = min(64, a["mesh"])
                need(cap() >= size, "RESOURCE_LIMIT stationary profiles")
                zero["global_current_graph"] = current_graph(star, ell, (np.arange(size)+.5)/size)
                extra += size
            return completed(zero_subspaces=[zero])
        if s["kind"]=="dipole_bracket":
            native=NativeDipoleKernel(build["path"]) if build else None
            obj=DipoleProblem(star,"frozen" if p["closure"]=="frozen_composition" else "equilibrated",native=native)
            ops.append(obj)
            mode=obj.solve((s["lower"],s["upper"]),profile_points=min(a["mesh"],129),
                           center_fraction=a.get("center",.002),surface_fraction=a.get("surface",1e-5),
                           match_fraction=a.get("match",.45),rtol=a["rtol"],max_evaluations=cap(),
                           max_frequency_evaluations=a["frequency_budget"])
            evidence=plain(mode)
            evidence.update(frequency_evaluations=obj.frequency_evaluations,
                            operator_evaluations=obj.evaluations)
            row=make_mode("com-internal",sector,ell,m,quantity(mode.omega,0.,"rad/s"),
                          root_status="LOCAL_ROOT_VALIDATED",identity_status="IDENTIFIED_SCOPED",
                          family="COM_FIXED_INTERNAL_POLAR",rate_status="ABSENT_BY_MODEL",
                          imag_error=0.,evidence=evidence)
            return completed(modes=[row],regions=[dict(id="bracket",status="INCOMPLETE_WINDOW",
                count=None,recovered=1,reason="one real sign-bracket root; multiplicity and total count unmeasured",domain=s)])
        if s["kind"]=="radial_interval":
            native=NativeRadialKernel(build["path"]) if build else None
            problem_class = HighOvertoneRadialProblem if s["n_max"] >= 8 else RadialProblem
            obj=problem_class(star,"frozen" if p["closure"]=="frozen_composition" else "equilibrated",native_kernel=native)
            ops.append(obj)
            # Match HighOvertoneRadialProblem.matrix, including odd meshes and P1 fallback.
            p2=s["n_max"]>=8 and a["mesh"]//2>=max(12,s["n_max"]+3)
            samples=8*(a["mesh"]//2) if p2 else 4*a["mesh"]
            need(count()+samples<a["operator_budget"],"RESOURCE_LIMIT FE")
            extra+=samples
            modes=obj.solve_radial((s["lower"],s["upper"]),s["n_max"],mesh=a["mesh"],rtol=a["rtol"],
                n_min=s.get("n_min",0),frequency_budget=a["frequency_budget"],center_fraction=a.get("center",.001),
                surface_fraction=a.get("surface",1e-5),budget=cap())
            rows=[]
            for v in modes:
                signed=quantity(v.omega2,None,"rad2/s2")
                root_status="SIGNED_RADIAL_ROOT_VALIDATED";rate="ABSENT_BY_MODEL";err=0.
                if v.stability=="NEUTRAL_UNRESOLVED":
                    q=quantity(None,None,"rad/s");root_status="NEUTRAL_UNRESOLVED";rate="NEUTRAL_UNRESOLVED";err=None
                elif v.stability=="STABLE":q=quantity(math.sqrt(v.omega2),0.,"rad/s")
                else:
                    g=math.sqrt(-v.omega2);q=quantity(0.,g,"rad/s")
                    err=max(g-math.sqrt(max(0.,-v.omega2-v.omega2_uncertainty)),math.sqrt(-v.omega2+v.omega2_uncertainty)-g)
                    rate="GROWTH_RESOLVED_EMPIRICAL" if err>0 and g>5*err else "DAMPING_UNRESOLVED"
                rows.append(make_mode("radial-"+str(v.node_count),sector,ell,m,q,root_status=root_status,
                    identity_status="IDENTIFIED_SCOPED",family="radial",overtone=v.node_count,rate_status=rate,imag_error=err,
                    signed_omega2=signed,multiplicity=1,
                    evidence={**plain(v),"radial_label":"F" if v.node_count==0 else f"H{v.node_count}"}))
            return completed(modes=rows,regions=[dict(id="radial",status="ORDERED_RADIAL_SUBSET",count=None,recovered=len(rows),
                 reason=f"ordered n={s.get('n_min',0)}..{s['n_max']}; finite requested subset",domain=s)])
        if s["kind"]=="response_points":
            rows=[]
            for q in s["frequencies"]:
                k=complex_of(q,"Momega");win=SpectralWindow(k,min(.001,.1*k.real),ell,sector,s["sheet"])
                o=matcher(star,p,a,win,build,cap());ops.append(o)
                A=o.matching_matrix(k);J=complex_of(s["source"]["jump"],"1")
                scale=np.linalg.norm(A,axis=0);B=A/scale
                cond=float(np.linalg.cond(B))
                if not math.isfinite(cond) or cond>1e10:
                    rows.append(dict(kind="FORCED_AXIAL_MASTER",status="RESPONSE_UNRESOLVED",k=q,surface_master=None,reason="singular matching pencil"));continue
                ab=np.linalg.solve(B,np.array([0.,-J],complex))/scale
                left=A[:,0]*ab[0];right=-A[:,1]*ab[1]
                defect=right-left-np.array([0.,J])
                rows.append(dict(kind="FORCED_AXIAL_MASTER",status="RESPONSE_COMPUTED_SCOPED",k=q,
                     omega=quantity((k*o.scale).real,(k*o.scale).imag,"rad/s"),surface_master=quantity(float(left[0].real),float(left[0].imag),"1"),
                     left=plain(left),right=plain(right),jump=s["source"]["jump"],residual=float(np.linalg.norm(defect)),condition=cond,
                     scope="prescribed jump in derivative wrt r*/R; master Green response, not matter surface stress"))
            return completed(response=rows,continua=[dict(kind="RETARDED_BRANCH_CUT",status="NOT_EVALUATED",reason="on-cut lateral prescription unavailable")])
        k=complex_of(s["center"],"Momega")
        win=SpectralWindow(k,s["radius"],ell,sector,s["sheet"]);o=matcher(star,p,a,win,build,cap());ops.append(o)
        def validator(z,t,mul):
            # Actual second outgoing path, same root; no global root accuracy claim.
            r=o.residual(z);v=matcher(star,p,a,win,build,cap(),alternate=True);ops.append(v);q=v.residual(z)
            ok=mul==1 and max(r["svd_relative"],q["svd_relative"])<1e-7 and max(r["outgoing_mismatch"],q["outgoing_mismatch"])<2e-6
            return dict(accepted=bool(ok),primary=plain(r),alternate=plain(q),alternate_controls=plain(v.controls),
                        scope="same-frequency two outgoing paths; not independently polished root")
        report=solve_window(o.determinant,win,seeds=[complex_of(q,"Momega") for q in s["seeds"]],
            n=a.get("count_n",4),budget=a["frequency_budget"],validator=validator)
        # Empty matched region requires alternate count, not merely no seeds.
        status=report.status;parent=report.counts["parent"];num=parent.get("zero_count")
        alt=None
        if status=="COUNT_MATCHED_NUMERICALLY" and num==0:
            v=matcher(star,p,a,win,build,cap(),alternate=True);ops.append(v)
            alt=root_count(v.determinant,win,n=a.get("count_n",4),budget=a["frequency_budget"])
            if alt.get("status")!="COUNT_STABLE_NUMERICALLY" or alt.get("zero_count")!=0:status="INCOMPLETE_WINDOW"
        rows=[]
        for i,v in enumerate(report.roots):
            om=complex(v["z"])*o.scale
            rows.append(make_mode("root-"+str(i),sector,ell,m,quantity(om.real,om.imag,"rad/s"),
              root_status="COUNT_MATCHED_NUMERICALLY" if status=="COUNT_MATCHED_NUMERICALLY" else "LOCAL_ROOT_VALIDATED",
              multiplicity=v["multiplicity"],evidence=plain(v)))
        prov["operator_controls"]=plain(o.controls)
        return completed(modes=rows,regions=[dict(id="disk",status=status,count=num,recovered=sum(v["multiplicity"] for v in rows),
            reason="finite contour count; no global completeness" if status=="COUNT_MATCHED_NUMERICALLY" else "unrecovered or unresolved contour",
            domain=s,evidence=dict(report=plain(report),alternate_empty_count=plain(alt)))],
            continua=[dict(kind="RETARDED_BRANCH_CUT",status="NOT_EVALUATED",reason="excluded from finite off-cut disk")])
    except (BackgroundError,MaterialError) as e:
        code=getattr(e,"code","");return fail("NUMERICALLY_UNRESOLVED" if "RESOURCE_LIMIT" in str(e) or "UNRESOLVED" in str(e) else "REJECTED_INPUT",e,backend,prov,count())
    except (ValueError,ArithmeticError,np.linalg.LinAlgError) as e:
        return fail("REJECTED_INPUT" if "BRANCH_OR_ZERO_EXCLUSION" in str(e) or "EXCLUDED_POINT" in str(e) or "frequency outside" in str(e) else "NUMERICALLY_UNRESOLVED",e,backend,prov,count())
    except OSError as e:return fail("BLOCKED_ENV",e,backend,prov,count())

def solve_spectrum(background,perturbation,spectral_domain,accuracy,*,build=None):
    return execute_case(dict(case_id="direct",operation="spectrum",background=background,perturbation=perturbation,spectral_domain=spectral_domain,accuracy=accuracy),build)
def compute_response(background,source,boundary,frequency_domain):
    """boundary carries explicit perturbation and accuracy; source is a typed jump."""
    fields(boundary,("perturbation","accuracy"),("build",))
    return execute_case(dict(case_id="direct",operation="response",background=background,perturbation=boundary["perturbation"],
        spectral_domain=dict(frequency_domain,source=source),accuracy=boundary["accuracy"]),boundary.get("build"))
def track_branch(background,perturbation,samples,accuracy,*,build=None):
    return execute_case(dict(case_id="direct",operation="track",background=background,perturbation=perturbation,spectral_domain=samples,accuracy=accuracy),build)
