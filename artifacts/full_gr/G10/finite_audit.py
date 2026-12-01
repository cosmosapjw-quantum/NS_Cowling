"""Bounded G10 validation: independent radiation boundary and chart poles."""
import math,os,sys,json,time
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import root
from compose_modes.exterior import *
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel
from compose_modes.polar import PolarOperator,NativePolarKernel
from compose_modes.axial import AxialOperator,NativeAxialKernel
from compose_modes.interfaces import LayeredPolar,InterfaceLaw,NativeJunctionKernel
from precision_probe import collocate_mp

A=Path(__file__).parent;start=time.monotonic()
native=NativeExteriorKernel(os.environ["G10_NATIVE_KERNEL"])
ops=[];usage=dict(cases=0,background_rhs=0,interior_columns=0,mp_collocation_nodes=0,auxiliary=0)
def counts():return dict(**usage,exterior_evaluations=sum(p.evaluations for p in ops))
def total():return sum(v for k,v in counts().items() if k!="cases")
def check():assert total()<=200000 and usage["cases"]<=64 and time.monotonic()-start<7200,counts()
def case():usage["cases"]+=1;check()
def op(ell,pty,mass=1.):
    p=ExteriorProblem(mass,ell,pty,native=native);ops.append(p);return p
def encode(v):
    if isinstance(v,np.ndarray):return encode(v.tolist())
    if isinstance(v,np.generic):return encode(v.item())
    if isinstance(v,complex):return [float(v.real),float(v.imag)]
    if isinstance(v,dict):return {str(k):encode(x) for k,x in v.items()}
    if isinstance(v,(tuple,list)):return [encode(x) for x in v]
    return v
def rel(a,b):return float(np.linalg.norm(np.asarray(a)-np.asarray(b))/max(np.linalg.norm(a),1e-300))
def ratioerr(a,b):
    ca=projective_chart(a);cb=projective_chart(b)
    if ca["dtn_M"] is None or cb["dtn_M"] is None:return float(abs(a[0]/a[1]-b[0]/b[1]))
    return float(abs(ca["dtn_M"]-cb["dtn_M"])/max(1.,abs(ca["dtn_M"])))
def reject(f):
    try:f()
    except ExteriorError as e:return str(e)
    raise AssertionError("incorrectly accepted exterior input")
def wave_probe(p,k,x,y):
    # Reconstruct actual unscaled wave using local real Cauchy propagation.
    # Five-point derivatives test the second-order equation and state P.
    h=3e-4;vals=[]
    for i in (-2,-1,0,1,2):
        z=x+i*h;a=p.real_propagate(k*C_KM/p.M,x*p.M,z*p.M,y,rtol=1e-12)
        vals.append(np.exp(1j*k*(p.tortoise(z)-p.tortoise(x)))*a[0])
    z=np.array(vals);D=(z[0]-8*z[1]+8*z[3]-z[4])/(12*h)
    D2=(-z[0]+16*z[1]-30*z[2]+16*z[3]-z[4])/(12*h*h)
    f=1-2/x;v=potential(x,p.ell,p.parity)
    a=f*f*D2;b=f*2/x**2*D;c=(k*k-v)*z[2]
    return dict(wave_relative=float(abs(a+b+c)/max(abs(a),abs(b),abs(c),1e-300)),
       derivative_relative=float(abs(f*D-y[1])/max(abs(y[1]),1e-300)))
def main():
    result=dict(schema="ns_cowling.full_gr.G10.audit.v1",scope="fixed off-cut probes, Schwarzschild exterior only, no stellar QNM roots",
        versions=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__),
        native_sha256=native.sha256,checks={},probes=[])
    configs=[(2,pty,k,5.) for pty in ("axial","polar") for k in
             (.3,.18-.001j,.25-.35j,.35-.84j,.0002-.4j,.1j)]
    configs.extend((l,pty,.25-.35j,8.) for l in (3,4) for pty in ("axial","polar"))
    ps={};probes=[]
    for l,pty,k,x in configs:
        case();p=op(l,pty);z=p.exterior_dtn(k*C_KM,x)
        assert z["status"]=="AGREE_SCOPED",z
        ps[l,pty,k,x]=(p,z)
        probes.append(dict(ell=l,parity=pty,k=k,x=x,result=z))
        print("probe",l,pty,k,z["comparison_error"],z["normalization_error"],"count",total(),flush=True)
        check()
    result["probes"]=probes
    maxerr=max(z["result"]["comparison_error"] for z in probes)
    maxnorm=max(z["result"]["normalization_error"] for z in probes)
    maxratio=max(z["result"]["dtn_relative_error"] for z in probes)
    result["checks"]["AC-G10-02"]=maxerr<2e-6 and maxnorm<2e-5 and maxratio<2e-5
    # Unit, sign, vacuum equation, conserved Wronskian, bad real-axis selection.
    signs=[];wave=[];darboux=[]
    for pty in ("axial","polar"):
        case();p,z=ps[2,pty,.3,5.];k=.3;y=z["state"]
        fplus=float(np.imag(np.conj(y[0])*y[1]));fminus=float(np.imag(y[0]*np.conj(y[1])))
        a=p.real_propagate(k*C_KM,5.,8.,y)
        flux2=float(np.imag(np.conj(a[0])*a[1]))
        y2=np.array([.2+.01j,.1-.3j]);b=p.real_propagate(k*C_KM,5.,8.,y2)
        W0=np.linalg.det(np.column_stack([y,y2]))*np.exp(2j*k*p.tortoise(5.))
        W1=np.linalg.det(np.column_stack([a,b]))*np.exp(2j*k*p.tortoise(8.))
        signs.append(dict(parity=pty,outgoing_flux=fplus,incoming_flux=fminus,
            flux_relative=abs(flux2/k-1),wronskian_relative=abs(W1/W0-1),
            wrong_sign_line_distance=line_distance(y,y.conj())))
        for k in (.3,.35-.84j):
            p,z=ps[2,pty,k,5.];v=wave_probe(p,k,5.,z["state"])
            wave.append(dict(parity=pty,k=k,**v));usage["auxiliary"]+=1
        check()
    # Compare an independently derived axial->polar Darboux transform.
    for k in (.3,.25-.35j,.35-.84j,.0002-.4j):
        case();pa,za=ps[2,"axial",k,5.];pp,zp=ps[2,"polar",k,5.]
        x=5.;n=2.;f=1-2/x;W0=n*(n+1)/3;W=W0+3*f/(x*(n*x+3))
        Wp=f*3*((2/x**2)*x*(n*x+3)-f*(2*n*x+3))/(x*(n*x+3))**2
        Z,P=za["state"];v=np.array([P+W*Z,(potential(x,2,"axial")-k*k+Wp)*Z+W*P])/(1j*k+W0)
        darboux.append(dict(k=k,line_error=line_distance(v,zp["state"]),normalization_error=rel(v,zp["state"])))
    case();p,z=ps[2,"axial",.35-.84j,5.];k=.35-.84j
    far=55.;wrong=p.real_propagate(k*C_KM,far,5.,np.array([1.,1j*k]),rtol=1e-9)
    bad=dict(real_axis_plane_wave_backprop_line_error=line_distance(z["state"],wrong),
        log_outgoing_growth=float((-k.imag)*(p.tortoise(far)-p.tortoise(5.)).real),
        real_axis_state=wrong)
    result.update(signs=signs,wave_equation=wave,darboux=darboux,contamination=bad)
    result["checks"]["AC-G10-01"]=(all(abs(v["outgoing_flux"]/.3-1)<2e-7 and
        abs(v["incoming_flux"]/.3+1)<2e-7 and v["flux_relative"]<2e-7 and
        v["wronskian_relative"]<2e-7 and v["wrong_sign_line_distance"]>.01 for v in signs) and
        max(v["wave_relative"] for v in wave)<2e-5 and bad["log_outgoing_growth"]>30 and
        bad["real_axis_plane_wave_backprop_line_error"]>.01 and max(v["line_error"] for v in darboux)<1e-7)
    # Single-variable refinements on strong damping and near-cut probes.
    refs=[]
    for pty,k in (("polar",.35-.84j),("axial",.0002-.4j)):
        p,z=ps[2,pty,k,5.];a=z["contour"];base=a["state"];om=k*C_KM
        for name,kw in [
            ("angle_low",dict(theta=a["theta"]-.2)),("angle_high",dict(theta=a["theta"]+.2)),
            ("endpoint",dict(endpoint=a["endpoint"]*1.5)),("series_order",dict(order=22)),
            ("tight",dict(rtol=2e-12))]:
            case();b=p.contour(om,5.,**kw);refs.append(dict(parity=pty,k=k,variant=name,
               line=line_distance(base,b["state"]),norm=rel(base,b["state"]),dtn=ratioerr(base,b["state"]),result=b));check()
        case();b=p.collocation(om,5.,points=120,theta=a["theta"]-.15,scale=z["collocation"]["scale"]*1.3)
        refs.append(dict(parity=pty,k=k,variant="collocation_refined",line=line_distance(base,b["state"]),
            norm=rel(base,b["state"]),dtn=ratioerr(base,b["state"]),result=b));check()
        case();q=p.contour(om,7.,rtol=2e-12);v=p.real_propagate(om,5.,7.,base)
        refs.append(dict(parity=pty,k=k,variant="match_radius",line=line_distance(v,q["state"]),
            norm=rel(v,q["state"]),dtn=ratioerr(v,q["state"]),result=q));check()
    result["refinements"]=refs
    # Arbitrary-precision independent mesh assembly from exact decimal inputs.
    precision=[]
    p,z=ps[2,"polar",.35-.84j,5.];k=.35-.84j
    for N,dps in ((36,40),(36,70),(52,70)):
        case();b=collocate_mp(2,"polar",k,5.,z["contour"]["theta"],3.,N,dps);usage["mp_collocation_nodes"]+=N+1
        precision.append(dict(**b,line=line_distance(z["state"],b["state"]),norm=rel(z["state"],b["state"]),
             dtn=ratioerr(z["state"],b["state"])));check()
    result["precision"]=precision
    # Near-zero numerical conditioning: preserve actual failed default.
    low=[]
    for pty in ("axial","polar"):
        case();p=op(4,pty);k=.015-.0001j;om=k*C_KM
        a=p.exterior_dtn(om,5.)
        b=p.exterior_dtn(om,5.,collocation_options=dict(points=128,scale=20.))
        low.append(dict(parity=pty,k=k,default=a,refined=b));check()
    result["low_frequency"]=low
    # True exterior Dirichlet zero (not a stellar QNM): independent root of
    # A(x_match), using exact phase-stripped A and no interior matching.
    case();p=op(2,"axial");x=8.
    def pole_fn(a):
        k=complex(*a);y=p.contour(k*C_KM,x,rtol=2e-12,order=20)["state"]
        check();return [y[0].real,y[0].imag]
    rr=root(pole_fn,[math.sqrt(3)/(2*x),-1.5/x],tol=1e-10)
    k=complex(*rr.x);assert rr.success,rr
    q=p.exterior_dtn(k*C_KM,x,contour_options=dict(rtol=2e-12,order=20),collocation_options=dict(points=112))
    assert q["status"]=="AGREE_SCOPED" and q["chart"]["kind"]=="DTN_CHART_POLE",q
    # Refined angle and collocation evaluate the inverse chart instead.
    a=p.contour(k*C_KM,x,theta=q["contour"]["theta"]+.1,endpoint=q["contour"]["endpoint"]*1.3,rtol=5e-13,order=24)
    inv=abs(a["state"][0]/a["state"][1])
    result["pole"]=dict(k=k,x=x,root_calls=rr.nfev,result=q,refined_inverse=inv,
        registry=p.exterior_residual_and_poles(),classification="EXTERIOR_DIRICHLET_ZERO_NUMERICALLY_LOCATED_NOT_STELLAR_QNM")
    result["checks"]["AC-G10-03"]=(max(v["line"] for v in refs)<2e-6 and max(v["dtn"] for v in refs)<2e-5 and
       max(v["norm"] for v in refs)<2e-5 and max(v["line"] for v in precision)<2e-6 and
       inv<1e-8 and all(z["default"]["status"]=="UNRESOLVED_OUTGOING" for z in low))
    # True G03 surfaces and actual G07–G09 master lines, no eigenvalue search.
    nld=NativePolarKernel(os.environ["G07_NATIVE_KERNEL"])
    nax=NativeAxialKernel(os.environ["G08_NATIVE_KERNEL"])
    nj=NativeJunctionKernel(os.environ["G09_NATIVE_KERNEL"])
    case();b=solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
              completion="declared_analytic_to_zero"),central_h=.15,max_step_h=.01)
    usage["background_rhs"]+=b.nfev
    case();s=solve_background(BackgroundEOS.piecewise_css(),central_h=.15)
    usage["background_rhs"]+=s.nfev
    hand=[]
    for kind,star,pty in (("G07",b,"polar"),("G08",b,"axial"),("G09",s,"polar")):
        case();om=2*math.pi*(2400-12j)
        p=ExteriorProblem.from_background(star,2,pty,native=native);ops.append(p)
        if kind=="G07":
            inside=PolarOperator(star,"equilibrated",2,native=nld)
            u=inside.solve_interior(om);v=u["master"];usage["interior_columns"]+=inside.operator_evaluations
        elif kind=="G08":
            inside=AxialOperator(star,2,native=nax)
            u=inside.propagate_regular(om);v=u["surface_state"];usage["interior_columns"]+=inside.evaluations
        else:
            inside=LayeredPolar(star,"equilibrated",2,native=nld,junction_native=nj)
            u=inside.solve_layered(om,[InterfaceLaw.from_background(star,i,"rapid") for i in range(len(star.crossings))])
            v=u["master"];usage["interior_columns"]+=inside.operator_evaluations
        z=p.exterior_dtn(om,star.radius_km)
        assert z["status"]=="AGREE_SCOPED",z
        w=p.surface_line_R(star,z)
        hand.append(dict(source=kind,background_identity=star.identity,R=star.radius_km,M=p.M,
             omega=om,interior_master=v,outgoing_master_R=w,normalized_mismatch=line_distance(v,w),
             result=z,root_status="NOT_RUN"))
        check()
    result["surface_handoff"]=hand
    case();tr=solve_background(BackgroundEOS.piecewise_css(),central_h=.07,surface_policy="truncated",surface_h=.01)
    usage["background_rhs"]+=tr.nfev
    p=op(2,"polar");z=p.exterior_dtn(.3*C_KM,5.)
    invalid=dict(cut=reject(lambda:p.outgoing_subspace(-.4j*C_KM,5.)),
        zero=reject(lambda:p.outgoing_subspace(0.,5.)),
        wrong_angle=reject(lambda:p.contour((.35-.84j)*C_KM,5.,theta=0.)),
        log_branch=reject(lambda:p.tortoise(1.)),
        missing_c=reject(lambda:p.outgoing_subspace(.3,5.)),
        ell=reject(lambda:ExteriorProblem(1.,1,"axial")),
        truncated=reject(lambda:ExteriorProblem.from_background(tr,2,"polar")),
        wrong_time=reject(lambda:ExteriorProblem(1.,2,"polar",time_convention=TimePhase.PLUS_I)),
        inside=reject(lambda:p.outgoing_subspace(.3*C_KM,1.9)))
    # A different log sheet multiplies physical wave amplitude while leaving
    # its line unchanged: normalization check, not projective pole.
    phase=complex(z["contour"]["log_phase"]);wrong_log=phase-4*math.pi*.3
    log_test=abs(np.exp(wrong_log-phase)-1)
    flat=series_coefficients(.3-.1j,2,"axial",8,mu=0.)
    flat_error=float(np.max(abs(flat-np.array([1.,3j/(.3-.1j),-3/(.3-.1j)**2]+[0.]*6))))
    result.update(invalid=invalid,log_sheet_amplitude_mutation=log_test,flat_series_error=flat_error)
    result["checks"]["AC-G10-04"]=(all(invalid.values()) and "BLOCKED_INPUT" in invalid["truncated"] and
       p.plane_wave(.3*C_KM,5.)["status"]=="FINITE_RADIUS_APPROXIMATION_NOT_OUTGOING" and log_test>.1 and
       flat_error<1e-12 and all(v["root_status"]=="NOT_RUN" for v in hand))
    result["checks"]={k:bool(v) for k,v in result["checks"].items()}
    result["summary"]=dict(max_line_error=maxerr,max_normalization_error=maxnorm,max_dtn_error=maxratio,
         max_refinement_line=max(v["line"] for v in refs),max_refinement_dtn=max(v["dtn"] for v in refs),
         max_wave_residual=max(v["wave_relative"] for v in wave),max_flux_error=max(v["flux_relative"] for v in signs),
         max_wronskian_error=max(v["wronskian_relative"] for v in signs),max_darboux_line=max(v["line_error"] for v in darboux),
         pole_inverse=inv)
    check();result["usage"]=dict(counts=counts(),total_counted=total(),seconds=time.monotonic()-start,
        scope="RHS and collocation nodes, actual background RHS and interior columns, mp collocation nodes; exploratory/symbolic/regression runs separate")
    (A/"finite_audit.json").write_text(json.dumps(encode(result),indent=2,allow_nan=False)+"\n")
    print("FINAL",result["checks"],result["summary"],result["usage"],flush=True)
    assert all(result["checks"].values()),result["checks"]
if __name__=="__main__":main()
