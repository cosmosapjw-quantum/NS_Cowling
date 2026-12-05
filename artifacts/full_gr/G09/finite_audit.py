"""Bounded G09 independent interface and layered spectral campaign."""
import json,os,time,math,sys
from pathlib import Path
from dataclasses import replace
import numpy as np
import scipy
from compose_modes.interfaces import *
from compose_modes.background import BackgroundEOS,solve_background
from compose_modes.material import MaterialModel
from compose_modes.polar import PolarOperator,NativePolarKernel
from embedding_probe import numerical_trace

A=Path(__file__).parent;start=time.monotonic()
native=NativeJunctionKernel(os.environ["G09_NATIVE_KERNEL"])
ld=NativePolarKernel(os.environ["G07_NATIVE_KERNEL"])
usage=dict(cases=0,background_rhs=0,geometry_probes=0,junction_probes=0)
ops=[];radials=[]
def counts():return dict(**usage,ld_columns=sum(o.operator_evaluations for o in ops),radial_columns=sum(o.evaluations for o in radials))
def total():return sum(v for k,v in counts().items() if k!="cases")
def check():
    assert total()<=200000 and usage["cases"]<=64 and time.monotonic()-start<7200,counts()
def case():usage["cases"]+=1;check()
def encode(v):
    if isinstance(v,np.ndarray):return encode(v.tolist())
    if isinstance(v,np.generic):return encode(v.item())
    if isinstance(v,complex):return [v.real,v.imag]
    if isinstance(v,dict):return {str(k):encode(x) for k,x in v.items()}
    if isinstance(v,(tuple,list)):return [encode(x) for x in v]
    return v
def dist(a,b):
    a=np.array(a,complex,copy=True);b=np.array(b,complex,copy=True);a/=np.linalg.norm(a);b/=np.linalg.norm(b)
    return float(np.linalg.norm(np.outer(a,a.conj())-np.outer(b,b.conj())))
def make(h=.35,trans=(.1,.2),jumps=(60.,90.),speeds=(.3,.6,.8),**kw):
    case();b=solve_background(BackgroundEOS.piecewise_css(transition_h=trans,energy_jumps=jumps,sound_speeds=speeds),central_h=h,**kw)
    usage["background_rhs"]+=b.nfev;check();return b
def laws(b,k):
    return [InterfaceLaw.from_background(b,i,k if isinstance(k,str) else k[i]) for i in range(len(b.crossings))]
def op(b,l=2):
    p=LayeredPolar(b,"equilibrated",l,native=ld,junction_native=native);ops.append(p);return p
def polar(b,k,l=2,**kw):
    case();p=op(b,l);z=p.solve_layered(2*math.pi*(2400-12j),laws(b,k),max_evaluations=max(1,200000-total()-5000),**kw);check();return z
def radial(b,k,br,**kw):
    case();p=LayeredRadial(b,"equilibrated",laws(b,k),native_junction=native);radials.append(p)
    z=p.solve(br,budget=max(1,200000-total()-5000),**kw);check()
    print("radial",k,b.identity[:8],z["signed_lambda"],z["frequency_khz"],z["transfer_residual"],"count",total(),flush=True)
    return z
def reject(f):
    try:f()
    except JunctionError as e:return str(e)
    raise AssertionError("incorrectly accepted input")
def main():
    b=make();small=make(jumps=(20.,30.));stiff=make(speeds=(.3,.5,.6))
    zero=make(trans=(),jumps=(),speeds=(.3,))
    weak=make(jumps=(.1,.1),speeds=(.3,.3,.3))
    tiny=make(jumps=(.001,.001),speeds=(.3,.3,.3))
    close=make(h=.15,trans=(.1,.1001));three=make(trans=(.06,.12,.2),jumps=(20.,30.,40.),speeds=(.3,.4,.6,.8))
    single=make(h=.15,trans=(.1,),jumps=(60.,),speeds=(.3,.6))
    ref=make(max_step_h=.0017,rtol=3e-11,atol=3e-13)
    result=dict(schema="ns_cowling.full_gr.G09.audit.v1",scope="sheet-free ideal slow/rapid; finite-density vacuum surface; signed radial roots in explicit brackets, fixed-frequency polar responses not QNM",
      versions=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__),native_sha256=native.sha256,g07_native_sha256=ld.sha256,
      backgrounds={name:v.summary() for name,v in zip(("two","smaller","stiffness","zero","weak","tiny","close","three","single","refined"),(b,small,stiff,zero,weak,tiny,close,three,single,ref))},
      checks={})
    # Local source-algebra parity and geometry pullback: 2 multipoles,
    # both laws and 2 actual one-sided jumps. Deliberate incorrect maps.
    local=[];mut=[];om=2*math.pi*(2400-12j);y=np.array([.02+.003j,.03,.014,.04j])
    for l in (2,3):
        p=op(b,l);case()
        for k in ("slow","rapid"):
            for law in laws(b,k):
                T=junction_matrix(om,p,law);z=T@y
                a=junction_residual(p,om,law,y,z)
                ni=numerical_trace(p,law.inner,om,y,a["eta"],step=1e-4)
                no=numerical_trace(p,law.outer,om,z,a["eta"],step=1e-4)
                embed=float(np.linalg.norm(ni["numerical"]-no["numerical"])/max(np.linalg.norm(ni["numerical"]),1e-15))
                usage["geometry_probes"]+=2;usage["junction_probes"]+=1
                local.append(dict(ell=l,kind=k,index=law.index,matrix=T,analytic=a,embedding_inner=ni,embedding_outer=no,embedding_jump=embed))
                if k=="rapid":
                    wrong=z.copy();wrong[2]=y[2]
                    j=junction_residual(p,om,law,y,wrong)
                    flipped=y.copy();flipped[2]-=T[2,3]*y[3]
                    f=junction_residual(p,om,law,y,flipped)
                    mut.append(dict(ell=l,index=law.index,wrong_no_shear=j,wrong_shear_sign=f))
                check()
    result["local"]=local;result["mutations"]=mut
    # All layered responses use separate phase-local IVPs and explicit eta.
    pol={}
    for name,star,k,l in [
      ("two_slow",b,"slow",2),("two_rapid",b,"rapid",2),("two_mixed",b,("slow","rapid"),3),
      ("single",single,"rapid",2),("close",close,("slow","rapid"),2),("three",three,("rapid","slow","rapid"),2),
      ("zero",zero,"slow",2),("weak_slow",weak,"slow",2),("weak_rapid",weak,"rapid",2),
      ("tiny_slow",tiny,"slow",2),("tiny_rapid",tiny,"rapid",2)]:
        pol[name]=polar(star,k,l)
        print("polar",name,pol[name]["match_relative"],pol[name]["surface"]["geometry_relative"],"count",total(),flush=True)
    result["polar"]=pol
    maxgeom=max(v["geometry_relative"] for z in pol.values() for v in z["interfaces"])
    maxfluid=max(v["fluid_relative"] for z in pol.values() for v in z["interfaces"])
    maxsurface=max(z["surface"]["geometry_relative"] for z in pol.values())
    maxmatch=max(z["match_relative"] for z in pol.values())
    result["checks"]["AC-G09-01"]=all(
       max(v["analytic"]["fluid_relative"],v["analytic"]["geometry_relative"],v["analytic"]["flux_relative"])<1e-10
       and max(v["embedding_inner"]["relative"],v["embedding_outer"]["relative"],v["embedding_jump"])<1e-7
       and (v["kind"]!="rapid" or abs(v["analytic"]["V"][1]-v["analytic"]["V"][0])<1e-10) for v in local
       ) and max(maxgeom,maxfluid,maxsurface,maxmatch)<1e-8 and all(
         m["wrong_no_shear"]["fluid_relative"]>1e-5 and m["wrong_shear_sign"]["fluid_relative"]>1e-5 for m in mut)
    # Signed radial BVP, no mode labels or completeness. Brackets obtained
    # from prior exploratory finite scans; each checked by brentq and transfer.
    roots={}
    configs=[
        ("two_slow",b,"slow",(.75,1.25)),("two_rapid",b,"rapid",(.25,.5)),
        ("smaller_slow",small,"slow",(.75,1.)),("smaller_rapid",small,"rapid",(.5,.75)),
        ("stiff_slow",stiff,"slow",(.5,.75)),("stiff_rapid",stiff,"rapid",(.25,.5)),
        ("zero",zero,"slow",(0.,.25)),("weak_slow",weak,"slow",(0.,.25)),("weak_rapid",weak,"rapid",(0.,.25)),
        ("tiny_slow",tiny,"slow",(0.,.25)),("tiny_rapid",tiny,"rapid",(0.,.25))]
    for name,star,k,br in configs:roots[name]=radial(star,k,br,rtol=1e-7,step=.05)
    # Joint actual refined TOV, center cut and step; independent estimates
    # for numerical uncertainty, not a certified continuum error bound.
    for k,br in (("slow",(.75,1.25)),("rapid",(.25,.5))):
        roots["refined_"+k]=radial(ref,k,br,center_fraction=.001,rtol=5e-9,step=.02)
    result["radial"]=roots
    zero_delta={}
    for k in ("slow","rapid"):
        zero_delta[k]=dict(polar_weak=dist(pol["zero"]["surface_state"],pol["weak_"+k]["surface_state"]),
            polar_tiny=dist(pol["zero"]["surface_state"],pol["tiny_"+k]["surface_state"]),
            radial_weak=abs(roots["weak_"+k]["signed_lambda"]-roots["zero"]["signed_lambda"]),
            radial_tiny=abs(roots["tiny_"+k]["signed_lambda"]-roots["zero"]["signed_lambda"]))
    # Direct G07 smooth vanishing-density path is also preserved.
    case();smooth=solve_background(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
            completion="declared_analytic_to_zero"),central_h=.15,max_step_h=.01)
    usage["background_rhs"]+=smooth.nfev
    case();p=op(smooth);a=p.solve_layered(2*math.pi*(1800-10j),[],center_fraction=.002)
    q=PolarOperator(smooth,"equilibrated",2,native=ld);ops.append(q)
    z=q.solve_interior(2*math.pi*(1800-10j),center_fraction=.002,surface_fraction=2e-4,rtol=1e-8)
    smooth_delta=dist(a["surface_state"],z["surface_state"]);check()
    close_gap=close.interface_states()[1]["inner"]["r_km"]-close.interface_states()[0]["inner"]["r_km"]
    result["zero_jump"]=dict(comparison=zero_delta,g07_smooth_distance=smooth_delta,close_gap_km=close_gap)
    result["checks"]["AC-G09-02"]=all(v["polar_tiny"]<max(1e-7,v["polar_weak"]/20) and
          v["radial_tiny"]<max(1e-6,v["radial_weak"]/20) for v in zero_delta.values()) and smooth_delta<1e-7 and 0<close_gap<.02 and all(
          all(a["law"]["radius_km"]<v["law"]["radius_km"] for a,v in zip(z["interfaces"],z["interfaces"][1:])) for z in pol.values())
    # Explicit input/negative controls; invalid laws never guessed.
    law=laws(b,"rapid")[0]
    invalid=dict(finite_rate=reject(lambda:InterfaceLaw.from_background(b,0,"finite_rate")),
       shell=reject(lambda:InterfaceLaw.from_background(b,0,"slow",{"surface_stress":1.})),
       flipped=reject(lambda:replace(law,inner=law.outer,outer=law.inner).validate(b)),
       wrong_pprime=reject(lambda:replace(law,outer=replace(law.outer,dP_dr=law.inner.dP_dr)).validate(b)),
       pressure=reject(lambda:replace(law,outer=replace(law.outer,pressure=law.outer.pressure*1.01)).validate(b)),
       duplicate=reject(lambda:validate_laws(b,[law,law])))
    case();tr=solve_background(BackgroundEOS.piecewise_css(),central_h=.15,surface_policy="truncated",surface_h=.01)
    usage["background_rhs"]+=tr.nfev
    invalid["cutoff"]=reject(lambda:LayeredPolar(tr,"equilibrated",2))
    result["invalid"]=invalid
    result["checks"]["AC-G09-03"]=all("BLOCKED_INPUT" in invalid[k] for k in ("finite_rate","shell","cutoff")) and all(invalid.values())
    locerr=max(abs(a["inner"]["r_km"]-v["inner"]["r_km"]) for a,v in zip(b.interface_states(),ref.interface_states()))
    pderr=max(abs(a["inner"]["dP_dr"]/v["inner"]["dP_dr"]-1) for a,v in zip(b.interface_states(),ref.interface_states()))
    re={k:abs(roots["two_"+k]["signed_lambda"]-roots["refined_"+k]["signed_lambda"]) for k in ("slow","rapid")}
    radialmax=max((max(v["relative"],v["moving_mass_relative"],v["moving_pressure_relative"]) for z in roots.values() for v in z["interfaces"]),default=0.)
    transfermax=max(z["transfer_residual"] for z in roots.values())
    result["uncertainty"]=dict(location_delta_km=locerr,pressure_derivative_relative=pderr,root_lambda_delta=re,
        interpretation="empirical comparison of refined TOV and IVP/cut; not bound")
    result["checks"]["AC-G09-04"]=max(re.values())<2e-5 and radialmax<1e-6 and transfermax<1e-5 and all(
        abs(roots["two_"+k]["signed_lambda"]-roots[n+"_"+k]["signed_lambda"])>1e-3 for k in ("slow","rapid") for n in ("smaller","stiff")) and abs(roots["two_slow"]["signed_lambda"]-roots["two_rapid"]["signed_lambda"])>.1 and "BLOCKED_INPUT" in invalid["finite_rate"]
    result["summary"]=dict(max_geometry_relative=maxgeom,max_fluid_relative=maxfluid,max_surface_relative=maxsurface,max_block_match=maxmatch,
         max_independent_geometry=max(max(z["embedding_jump"],z["embedding_inner"]["relative"],z["embedding_outer"]["relative"]) for z in local),
         max_radial_junction=radialmax,max_radial_transfer=transfermax)
    check();result["checks"]={k:bool(v) for k,v in result["checks"].items()}
    result["usage"]=dict(counts=counts(),total_counted=total(),seconds=time.monotonic()-start,
      scope="final campaign RHS columns, background RHS and counted geometry/junction probes; separate exploratory and regression runs excluded")
    (A/"finite_audit.json").write_text(json.dumps(encode(result),indent=2,allow_nan=False)+"\n")
    print("FINAL",result["checks"],result["summary"],result["usage"],result["zero_jump"],result["uncertainty"],flush=True)
    assert all(result["checks"].values()),result["checks"]
if __name__=="__main__":main()
