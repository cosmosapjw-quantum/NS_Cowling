"""Bounded axial operator campaign, no QNM root search."""
import math,os,sys,json,time
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.special import hyp2f1
from numpy.polynomial.legendre import Legendre,leggauss
import mpmath as mp
from compose_modes.axial import AxialOperator,NativeAxialKernel,AxialError,C_KM
from compose_modes.operators import NativeOperator,vacuum_axial_potential
from compose_modes.background import BackgroundEOS,solve_background,FAC
from compose_modes.material import MaterialModel
from compose_modes.conventions import convert,G_SI,C_SI
from tensor_probe import probe,stationary_probe,jump

A=Path(__file__).parent; start=time.monotonic()
native=NativeAxialKernel(os.environ["G08_NATIVE_KERNEL"])
tensor=NativeOperator(os.environ["G04_NATIVE_KERNEL"])
ops=[];usage=dict(cases=0,background_rhs=0,metric_rhs=0,high_precision_rhs=0,tensor_probes=0,other_probes=0)
def counts():
    return dict(**usage,axial_rhs=sum(o.evaluations for o in ops),
       background_samples=sum(o.background_samples for o in ops))
def total():
    return sum(v for k,v in counts().items() if k!="cases")
def check():
    assert total()<=200000 and usage["cases"]<=64 and time.monotonic()-start<7200,counts()
def case():
    usage["cases"]+=1;check()
def op(b,l,use_native=True):
    o=AxialOperator(b,l,native=native if use_native else None);ops.append(o);return o
def build(eos,h):
    case();b=solve_background(eos,central_h=h,max_step_h=.01)
    usage["background_rhs"]+=b.nfev;check();return b
def ordinary(h):
    return build(BackgroundEOS.from_material(MaterialModel.analytic(quartic_mev=0.),
        completion="declared_analytic_to_zero"),h)
def uniform(C):
    R=12.;e=3*C/(4*math.pi*R**2);a=math.sqrt(1-2*C);pc=e*(1-a)/(3*a-1)
    return build(BackgroundEOS.from_material(MaterialModel.geometry_only(e/FAC,2*pc/FAC)),math.log1p(pc/e))
def run(o,w,**kw):
    case()
    y=o.propagate_regular(w,max_evaluations=max(1,(200000-total()-4000)//3),**kw)
    check();return y
def dist(a,b):
    u=np.array(a,complex,copy=True);v=np.array(b,complex,copy=True);u/=np.linalg.norm(u);v/=np.linalg.norm(v)
    return float(np.linalg.norm(np.outer(u,u.conj())-np.outer(v,v.conj())))
def serial(z):
    if isinstance(z,np.ndarray):return serial(z.tolist())
    if isinstance(z,np.generic):return serial(z.item())
    if isinstance(z,complex):return [float(z.real),float(z.imag)]
    if isinstance(z,dict):return {str(k):serial(v) for k,v in z.items()}
    if isinstance(z,(tuple,list)):return [serial(v) for v in z]
    return z

def metric_reference(o,omega,x0):
    """Independently evolve two first-order metric functions, no V potential."""
    w=o.frequency(omega);s=o.reconstruct(x0,omega,o.axial_regular_basis(omega,x0*o.R))
    y=np.array([s["h0"],s["h1"]])/o.R
    for lo,hi in o._pieces(x0,1.):
        def rhs(x,y):
            usage["metric_rhs"]+=1
            x=min(hi,max(lo,float(x)));q=o.q(x,side=o._side(x,lo,hi))
            F=math.exp(q.Phi-q.Lambda);gL=o.R*(q.dPhi_dr-q.dLambda_dr)
            h0,h1=y
            return [2*h0/x+1j*(math.exp(2*q.Phi)*(o.J-2)/x**2-w*w)*h1/w,
                    -1j*w*h0/F**2-gL*h1]
        z=solve_ivp(rhs,(lo,hi),y,rtol=2e-11,atol=2e-18,method="DOP853",max_step=.01)
        assert z.success;y=z.y[:,-1]
    q=o.q(1.,side="interior");F=math.exp(q.Phi-q.Lambda)
    z=F*y[1];return np.array([z,-1j*w*y[0]-F*z])

def mp_uniform(C,l,w,x0,steps,dps):
    """Real high-precision RK4 propagation on analytic incompressible geometry.
    No binary64 TOV coefficients are imported, same O(x^2) center series.
    Evolve in log x to control the Frobenius stiffness.
    """
    with mp.workdps(dps):
        C=mp.mpf(str(C));x0=mp.mpf(str(x0));w=mp.mpc(str(w.real),str(w.imag))
        e=3*C/(4*mp.pi);a=mp.sqrt(1-2*C);phi0=(3*a-1)/2
        pc=e*(1-a)/(3*a-1);J=l*(l+1);k=l+1
        ac=(4*mp.pi*((2*J-6)*e/3+e-pc)-w*w/phi0**2-k*4*mp.pi*(pc-e/3))/(2*(2*k+1))
        y=mp.matrix([1+ac*x0*x0,2*ac*x0*x0]);s=mp.log(x0);ds=-s/steps
        def rhs(s,y):
            usage["high_precision_rhs"]+=1
            x=mp.exp(s);f=1-2*C*x*x;v=mp.sqrt(f);B=1/f
            p=e*(v-a)/(3*a-v);F=(3*a-v)*v/2
            gL=4*mp.pi*B*x*(p-e/3)
            reg=B*((2*J-6)*C+4*mp.pi*(e-p))
            return mp.matrix([y[1],-(2*k-1+x*gL)*y[1]+(x*x*(reg-w*w/F**2)-k*x*gL)*y[0]])
        for i in range(steps):
            k1=rhs(s,y);k2=rhs(s+ds/2,y+ds*k1/2);k3=rhs(s+ds/2,y+ds*k2/2);k4=rhs(s+ds,y+ds*k3)
            y+=ds*(k1+2*k2+2*k3+k4)/6;s+=ds
        u=y[0];v=(1-2*C)*(k*y[0]+y[1])
        return dict(steps=steps,dps=dps,state=[complex(u),complex(v)],
             ratio=mp.nstr(v/u,dps-5))

def main():
    b=ordinary(.15); b2=ordinary(.25); sharp=build(BackgroundEOS.piecewise_css(),.15)
    u=uniform(.42); u2=uniform(.32)
    result=dict(schema="ns_cowling.full_gr.G08.audit.v1",
       scope="finite-frequency nonzero axial master operator, stationary source solution, no outgoing spectrum",
       versions=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__),
       native_sha256=native.sha256,g04_native_sha256=tensor.sha256,
       backgrounds=[v.summary() for v in (b,b2,sharp,u,u2)],checks={},waves=[])
    vac=[];units=[];tort=[]
    for l in (2,3,4):
        o=op(b,l);p=op(b,l,False)
        for x in (.2,.55,.85,1.4,2.):
            q=o.q(x);v=o.axial_potential(x*o.R)
            r=q.r_km*1000
            mass=convert(float(q.m_geom_km),"gravitational_mass","geom_km","kg")
            E=convert(float(q.epsilon),"energy_density","geom_km^-2","J/m^3")
            P=convert(float(q.pressure),"pressure","geom_km^-2","Pa")
            vi=math.exp(2*q.Phi)*(l*(l+1)/r**2-6*G_SI*mass/(C_SI**2*r**3)+4*math.pi*G_SI*(E-P)/C_SI**4)
            units.append(dict(l=l,x=x,V_km_2=v,V_m_2=vi,relative=abs(v/1e6-vi)/abs(vi),
                 native_relative=float(np.linalg.norm(o.coeff(x)-p.coeff(x))/np.linalg.norm(p.coeff(x)))))
            if x>1:
                vv=vacuum_axial_potential(q,l);vac.append(dict(l=l,x=x,relative=abs(v/vv-1)))
        for x in (.45,1.4):
            r=x*o.R;dr=1e-4*o.R
            q=o.q(x);a=o.tortoise(r-dr);c=o.tortoise(r+dr)
            rate=math.exp(q.Lambda-q.Phi)
            tort.append(dict(l=l,x=x,relative=abs((c-a)/(2*dr)/rate-1),
               native_relative=abs(o.tortoise(r)/p.tortoise(r)-1)))
        check()
    result.update(unit_checks=units,vacuum_checks=vac,tortoise=tort)
    result["checks"]["AC-G08-01"]=max(v["relative"] for v in units+vac)<1e-12 and max(v["native_relative"] for v in units)<1e-12 and max(v["relative"] for v in tort)<1e-6
    waves=[]
    for star,l,f in [(b,2,5000-50j),(b2,3,7200-300j),(b,4,10500-20j),(sharp,2,6100-40j),(u,2,3200-50j)]:
        o=op(star,l);omega=2*math.pi*f
        z=run(o,omega,profile_points=33)
        ref=metric_reference(o,omega,.002)
        local=[]
        xs=[.25,.55,.85]
        for j in z["joins"]:
            x=j["x"]
            if x!=1:xs.extend([x-.01,x+.01])
        xs=sorted(set(x for x in xs if .015<x<.985))
        for x in xs:
            q=o.propagate_master(omega,z["profile"][0]["state"],.002*o.R,x*o.R,mesh=64,
                         max_evaluations=max(1,(200000-total()-4000)//3))
            rr=probe(o,omega,x,q["state"],tensor,step=4e-4);usage["tensor_probes"]+=1
            local.append(dict(x=x,**rr));check()
        for x in (1.06,1.4):
            q=o.propagate_master(omega,z["surface_state"],o.R,x*o.R,mesh=64)
            rr=probe(o,omega,x,q["state"],tensor);usage["tensor_probes"]+=1
            local.append(dict(x=x,**rr));check()
        joins=[jump(o,omega,j) for j in z["joins"]]
        a=o.axial_regular_basis(omega,.002*o.R);c=o.axial_regular_basis(omega,.004*o.R)
        exponent=math.log(abs(c[0]/a[0]))/math.log(2)
        assert np.array_equal(z["surface_state"],z["profile"][-1]["state"])
        assert np.array_equal(z["surface_state"],z["joins"][-1]["inner"])
        waves.append(dict(ell=l,frequency_hz=f,background=star.identity,response=z,
              metric_reference=ref,metric_line_error=dist(z["surface_state"],ref),tensor=local,joins=joins,center_exponent=exponent))
        print("wave",l,f,"metric",waves[-1]["metric_line_error"],"tensor",max(v["relative"] for v in local),"count",total(),flush=True)
    result["waves"]=waves
    max_tensor=max(p["relative"] for v in waves for p in v["tensor"])
    max_metric=max(v["metric_line_error"] for v in waves)
    max_jump=max(p["metric_jump"] for v in waves for p in v["joins"])
    # Real-frequency current conservation across a genuine interface and vacuum.
    fluxes=[]
    for star,l in ((b,2),(sharp,3),(u,2)):
        o=op(star,l);case();om=2*math.pi*7000;state=np.array([.05+.01j,.02+.11j])
        base=o.flux(om,state)
        z=o.propagate_master(om,state,.25*o.R,1.5*o.R,rtol=1e-10,mesh=96)
        j=[o.flux(om,a["state"]) for a in z["trace"]]
        fluxes.append(dict(background=star.identity,ell=l,currents=j,relative=max(abs(v/base-1) for v in j)))
        check()
    result["fluxes"]=fluxes
    # One-variable refinement and phase-invariant surface line comparison.
    o=op(b,2);om=2*math.pi*(5000-50j)
    base=run(o,om,rtol=3e-11,mesh=256,r0_fraction=.001)["surface_state"]
    refs={}
    for key,kw in [("coarse",dict(mesh=32,rtol=1e-7)),("fine",dict(mesh=128,rtol=1e-10)),
         ("center_0",dict(r0_fraction=.004,center_order=0)),("center_2",dict(r0_fraction=.004,center_order=2)),
         ("center_small",dict(r0_fraction=.001)),("interp33",dict(interpolation_points=33)),("interp129",dict(interpolation_points=129)),
         ("interp513",dict(interpolation_points=513)),("python",{})]:
        o=op(b,2,use_native=key!="python");z=run(o,om,**kw)
        refs[key]=dict(line_error=dist(base,z["surface_state"]),state=z["surface_state"],controls=z["controls"])
        print("ref",key,refs[key]["line_error"],"count",total(),flush=True)
    result["refinement"]=refs
    # Analytic uniform background, true arbitrary precision RK4 with mesh ladder.
    o=op(u,2);w=1.7-.03j;om=w*C_KM/o.R
    rr=run(o,om,mesh=256,rtol=2e-11,r0_fraction=.002)
    mpvals=[]
    for steps,dps in ((256,40),(256,80),(512,80),(1024,80)):
        case();a=mp_uniform(.42,2,w,.002,steps,dps);a["line_error"]=dist(rr["surface_state"],a["state"]);mpvals.append(a);check()
    result["precision"]=mpvals
    print("precision",[(p["steps"],p["dps"],p["line_error"]) for p in mpvals],"count",total(),flush=True)
    o=op(b,2);q=probe(o,om,.55,[.02+.001j,.04j],tensor);usage["tensor_probes"]+=1
    mutations={}
    for name in ("EPSILON_PRESSURE_SWAP","MASS_FACTOR","TORTOISE_INVERSE","ZERO_CONTRAVARIANT"):
        v=probe(o,om,.55,[.02+.001j,.04j],tensor,mutation=name);usage["tensor_probes"]+=1;mutations[name]=v
    result["negative_controls"]=dict(normal=q,mutations=mutations)
    result["checks"]["AC-G08-02"]=(max_tensor<2e-5 and max_metric<2e-6 and max_jump<1e-10
         and all(abs(v["center_exponent"]-(v["ell"]+1))<.003 for v in waves)
         and max(v["relative"] for v in fluxes)<2e-7
         and refs["interp513"]["line_error"]<max(refs["interp33"]["line_error"]/4,1e-8)
         and refs["fine"]["line_error"]<2e-7 and refs["python"]["line_error"]<2e-7
         and mpvals[-1]["line_error"]<2e-6 and mpvals[-1]["line_error"]<mpvals[1]["line_error"]
         and all(v["relative"]>.01 for v in mutations.values()))
    # Potential wells are only diagnostics. Include R>3M but R<r_peak for ell=2.
    wells=[]
    for star,name in ((b,"ordinary"),(u,"ultracompact"),(u2,"near_peak")):
        for l in (2,3,4):
            case();o=op(star,l);v=o.barrier_diagnostic(mesh=257);wells.append(dict(fixture=name,ell=l,**v));check()
    result["barrier_diagnostics"]=wells
    result["checks"]["AC-G08-03"]=(all(v["kind"]=="ORDINARY_BARRIER_DIAGNOSTIC" and not v["diagnostic_only"] for v in wells if v["fixture"]=="ordinary")
          and all(v["kind"]=="POTENTIAL_WELL_DIAGNOSTIC" and v["diagnostic_only"] and v["well_depth"]>0 for v in wells if v["fixture"]=="ultracompact")
          and all(v["root_status"]=="NOT_RUN" for v in wells)
          and waves[0]["response"]["kind"]=="REGULAR_AXIAL_RESPONSE_NOT_QNM"
          and u2.compactness<1/3 and next(v for v in wells if v["fixture"]=="near_peak" and v["ell"]==2)["exterior_peak_r_over_R"]>1)
    # Stationary toroidal currents: closure identity, physical nonzero multipole,
    # actual Einstein residual and independent decaying exterior.
    currents=[]
    nodes,weights=leggauss(48)
    for l in (2,3,4):
        o=op(b,l)
        for cl in ("equilibrated","frozen_composition"):
            case();a=o.stationary_axial_current([1e-5,3e-6],closure=cl,mesh=48,max_evaluations=max(1,(200000-total()-4000)//3))
            local=[]
            for row in a["profile"][12:-1:12]:
                local.append(stationary_probe(o,row,tensor));usage["tensor_probes"]+=1
            # Independent angular integral of total J charge (ell>=2).
            angular=float(np.dot(weights,(1-nodes**2)*Legendre.basis(l).deriv()(nodes)))
            # Reconstruct actual static decaying exterior and check full tensor.
            k=l-1;n=l+2;c=2*l+2;coef=a["exterior_current_multipole"]
            for x in (1.02,1.5):
                z=2*o.C/x;H=hyp2f1(k,n,c,z)
                H1=k*n/c*hyp2f1(k+1,n+1,c+1,z)
                H2=k*n*(k+1)*(n+1)/(c*(c+1))*hyp2f1(k+2,n+2,c+2,z)
                f=coef*x**(-n)*H
                fp=coef*x**(-n-1)*(-n*H-z*H1)
                fpp=coef*x**(-n-2)*(n*(n+1)*H+2*(n+1)*z*H1+z*z*H2)
                local.append(stationary_probe(o,dict(x=x,drag=f,drag_x=fp,drag_xx=fpp,Omega=0.),tensor));usage["tensor_probes"]+=1
            currents.append(dict(ell=l,solution=a,angular_projection=angular,tensor=local));check()
    result["stationary"]=currents
    # Separate registry rejects zero frequency, unlike stationary source.
    rejected=False
    try:op(b,2).axial_regular_basis(0.,.002*b.radius_km)
    except AxialError:rejected=True
    result["checks"]["AC-G08-04"]=rejected and all(
       v["solution"]["kind"]=="STATIONARY_AXIAL_CURRENT" and v["solution"]["omega"]==0 and
       v["solution"]["exterior_current_multipole"]!=0 and v["solution"]["angular_momentum_geom_km2"]==0
       and abs(v["angular_projection"])<1e-12 and abs(v["solution"]["surface_residual"])<1e-10 and
       not v["solution"]["finite_frequency_root"] and v["solution"]["physical_degeneracy"]=="UNRESOLVED_NULLSPACE"
       and max(p["relative"] for p in v["tensor"])<1e-6 for v in currents) and all(
       currents[i]["solution"]["closure_identity"]!=currents[i+1]["solution"]["closure_identity"] and
       currents[i]["solution"]["exterior_current_multipole"]==currents[i+1]["solution"]["exterior_current_multipole"] for i in (0,2,4))
    result["checks"]={k:bool(v) for k,v in result["checks"].items()}
    result["summary"]=dict(max_tensor=max_tensor,max_metric_line_error=max_metric,max_metric_jump=max_jump,
        max_flux_error=max(v["relative"] for v in fluxes),max_unit_error=max(v["relative"] for v in units),
        max_vacuum_error=max(v["relative"] for v in vac),max_stationary_tensor=max(p["relative"] for v in currents for p in v["tensor"]))
    check();result["usage"]=dict(counts=counts(),total_counted=total(),seconds=time.monotonic()-start,
        scope="final campaign; counts background RHS, axial/metric/high-precision RHS, exact geometry samples and tensor/other probes")
    (A/"finite_audit.json").write_text(json.dumps(serial(result),indent=2,allow_nan=False)+"\n")
    print("FINAL",result["checks"],result["summary"],result["usage"],flush=True)
    assert all(result["checks"].values()),result["checks"]
if __name__=="__main__":main()
