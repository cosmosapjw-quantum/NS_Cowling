"""G03 finite numerical campaign: independent radial integrations and exact geometry.

The radial oracles do not call production h-RHS, center coefficients,
background state or material EOS interpolation. For actual locked sources
a separate historical Python piece-law enthalpy solver is a compatibility
diagnostic (not independent microphysics).
"""
from pathlib import Path
import sys,json,math,os,hashlib
import numpy as np
import scipy
from scipy.integrate import solve_ivp
import sympy as s
from compose_modes.background import BackgroundEOS,NativeKernel,solve_background,surface_reconstruction,FAC
from compose_modes.material import MaterialModel
from compose_modes.conventions import convert
from test_material import source_bytes
from compose_eos.stellar_sharp import SharpContractEnthalpyEOS,solve_sharp_background
A=Path(sys.argv[1]);A.mkdir(parents=True,exist_ok=True)
kernel=NativeKernel(os.environ["G03_NATIVE_KERNEL"])
# Separate unit conversion from SI constants.
fac=6.67430e-11*1.602176634e32*1e6/299792458.**4
assert abs(fac/FAC-1)<5e-15
pi=math.pi
calls=[];oracle_calls=[]
test_record=Path(os.environ["G03_TEST_COUNTS"]) if "G03_TEST_COUNTS" in os.environ else None
test_counts=json.loads(test_record.read_text()) if test_record else {"successful_solves":0,"successful_rhs_evaluations":0,"negative_budget_control_attempts_at_most":0}
def used():
    return sum(x["nfev"] for x in calls)+sum(x["nfev"] for x in oracle_calls)+test_counts["successful_rhs_evaluations"]+test_counts["negative_budget_control_attempts_at_most"]
def run(label,eos,hc=None,**kw):
    remaining=200000-used()
    assert remaining>0,"G03 campaign evaluation budget exhausted"
    cfg=dict(rtol=2e-11,atol=2e-13,max_step_h=.002,native_kernel=kernel,max_evaluations=remaining)|kw
    b=solve_background(eos,central_h=hc,**cfg)
    calls.append(dict(label=label,nfev=b.nfev,summary=b.summary()))
    return b
def diff(a,b,floor=1e-300):return abs(a-b)/max(abs(b),floor)
def pair(b,ref):
    return dict(radius_rel=diff(b.radius_km,ref["R"]),mass_rel=diff(b.mass_geom_km,ref["M"]))
def profile_error(b,ref):
    # Independent radial reference sampled at actual common coordinate.
    es=[]
    for f in (.01,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,.95,.99):
        r=min(b.radius_km,ref["R"])*f
        a=b.state_at_radius(r);q=ref["at"](a.r_km)
        es.append(dict(r=a.r_km,m=diff(a.m_geom_km,q["m"]),lapse=diff(math.exp(a.Phi),math.exp(q["phi"])),
                       radial_metric=diff(math.exp(-2*a.Lambda),1-2*q["m"]/a.r_km)))
    return es
def polyeos(Q=0.):
    m=MaterialModel.analytic(quartic_mev=Q)
    return BackgroundEOS.from_material(m,completion="declared_analytic_to_zero")
def radial_poly(hc,Q=0.,rtol=2e-13):
    # Independently integrate n/n_ref, m and integral Phi', radial coordinate.
    from scipy.optimize import brentq
    n0=.16;m0=939.;K=80.
    u0=brentq(lambda u:math.log1p((2*K*u+5*Q*u**4)/m0)-hc,0.,5.,xtol=1e-14)
    def state(u):
        return fac*n0*u*(m0+K*u+Q*u**4),fac*n0*u*u*(K+4*Q*u**3)
    ec,pc=state(u0);a=4*pi*(ec/3+pc);r0=.0001
    mu=m0+2*K*u0+5*Q*u0**4
    u=u0-a*r0*r0*mu/(2*(2*K+20*Q*u0**3))
    def rhs(r,z):
        m,u,ph=z;e,p=state(u)
        g=(m+4*pi*r**3*p)/(r*(r-2*m))
        return [4*pi*r*r*e,-(m0+2*K*u+5*Q*u**4)*g/(2*K+20*Q*u**3),g]
    def end(r,z):return z[1]
    end.terminal=True;end.direction=-1
    sol=solve_ivp(rhs,(r0,2000.),[4*pi*ec*r0**3/3,u,a*r0*r0/2],
        method="DOP853",events=end,dense_output=True,rtol=rtol,atol=[1e-14,1e-14,1e-14],max_step=.04)
    assert sol.success and len(sol.t_events[0])==1
    R=float(sol.t_events[0][0]);M,_,phs=map(float,sol.y_events[0][0]);phi=.5*math.log1p(-2*M/R)-phs
    oracle_calls.append(dict(kind="radial_poly",hc=hc,Q=Q,nfev=sol.nfev))
    def at(r):
        m,u,ph=map(float,sol.sol(r))
        return dict(m=m,phi=phi+ph)
    return dict(R=R,M=M,at=at,nfev=sol.nfev)
def radial_css(hc):
    # Independent pressure-based radial IVP, analytic EOS branch coefficients.
    hs=(0.,.1,.2);cs=(.3,.6,.8);jumps=(60.,90.)
    p0=0.;e0=200.;rows=[]
    for i in range(3):
        rows.append((p0,e0,cs[i]))
        if i<2:
            p1=((e0+p0)*math.exp((1+1/cs[i])*(hs[i+1]-hs[i]))-(e0-p0/cs[i]))/(1+1/cs[i])
            e0=e0+(p1-p0)/cs[i]+jumps[i];p0=p1
    phase=sum(hc>h for h in hs[1:])
    pb,eb,k=rows[phase]
    pc=((eb+pb)*math.exp((1+1/k)*(hc-hs[phase]))-(eb-pb/k))/(1+1/k)
    ec=(eb+(pc-pb)/k)*fac;pg=pc*fac;a=4*pi*(ec/3+pg)
    r0=min(.0001,math.sqrt(.001*(hc-hs[phase])/a))
    y=[4*pi*ec*r0**3/3,pc-(ec+pg)*a*r0**2/(2*fac),a*r0**2/2]
    r=r0;segments=[];events=[]
    for i in range(phase,-1,-1):
        p0,e0,k=rows[i]
        def fun(r,z):
            m,p,ph=z;e=(e0+(p-p0)/k)*fac;pp=p*fac
            g=(m+4*pi*r**3*pp)/(r*(r-2*m))
            return [4*pi*r*r*e,-(e+pp)*g/fac,g]
        def end(r,z):return z[1]-p0
        end.terminal=True;end.direction=-1
        sol=solve_ivp(fun,(r,2000.),y,events=end,dense_output=True,
             rtol=2e-13,atol=[1e-14,1e-12,1e-14],method="DOP853",max_step=.025)
        assert sol.success and len(sol.t_events[0])==1
        r=float(sol.t_events[0][0]);y=list(map(float,sol.y_events[0][0]));y[1]=p0
        segments.append(sol)
        oracle_calls.append(dict(kind="radial_css",hc=hc,phase=i,nfev=sol.nfev))
        if i:events.append(dict(r=r,m=y[0],p=p0*fac,phase=i))
    R=r;M=y[0];offset=.5*math.log1p(-2*M/R)-y[2]
    def at(r):
        sol=next(s for s in segments if s.t[0]<=r<=s.t[-1])
        m,p,ph=map(float,sol.sol(r));return dict(m=m,phi=offset+ph)
    return dict(R=R,M=M,at=at,events=events)
# Symbolic coefficient and matching check independently via series.
r,m3,m5,g1,g3,ec,pc,p2,e2=s.symbols("r m3 m5 g1 g3 ec pc p2 e2",real=True)
m=m3*r**3+m5*r**5;p=pc+p2*r*r
g=(m+4*s.pi*r**3*p)/(r*(r-2*m))
assert s.simplify(s.series(g,r,0,4).removeO()-(m3+4*s.pi*pc)*r-(m5+4*s.pi*p2+2*m3*(m3+4*s.pi*pc))*r**3)==0
assert s.expand(s.diff(m,r)-4*s.pi*r*r*(ec+e2*r*r)).subs({m3:4*s.pi*ec/3,m5:4*s.pi*e2/5}).expand()==0
# K_tt = -exp(2Phi-Lambda) Phi'; K_theta theta = r exp(-Lambda)
M,R,Phi,Lam,P=s.symbols("M R Phi Lambda P",positive=True)
gi=(M+4*s.pi*R**3*P)/(R*(R-2*M))
ge=M/(R*(R-2*M))
assert s.simplify((gi-ge).subs(P,0))==0

geometry=[]
for C in (.10,.20,.36):
    R0=12.;e=3*C/(4*pi*R0**2);a=math.sqrt(1-2*C);pc=e*(1-a)/(3*a-1)
    mat=MaterialModel.geometry_only(e/fac,2*pc/fac)
    eos=BackgroundEOS.from_material(mat)
    b=run("geometry_"+str(C),eos,math.log1p(pc/e))
    errors=[]
    for t in np.linspace(0,1,33):
        z=b.state_at_radius(float(t*b.radius_km),side="interior" if t==1 else None)
        r=z.r_km;k=math.sqrt(1-2*C*(r/R0)**2)
        errors.append(dict(r=r,lapse=diff(math.exp(z.Phi),(3*a-k)/2),metric=diff(math.exp(-2*z.Lambda),k*k),
             mass=diff(z.m_geom_km,4*pi*e*r**3/3,1e-20)))
    row=dict(C=C,comparison=pair(b,dict(R=R0,M=C*R0)),profile_errors=errors,surface=b.surface_map())
    assert max(row["comparison"].values())<1e-6
    assert max(v for q in errors for k,v in q.items() if k!="r")<1e-6
    geometry.append(row)
    (A/("geometry_"+str(C)+".json")).write_text(json.dumps(dict(summary=b.summary(),profile=b.profile(129)),allow_nan=False,indent=2)+"\n")
polys=[];poly_cases={}
for hc,Q in ((.15,0.),(.3,0.),(.3,.05)):
    eos=polyeos(Q);b=run("poly_"+str(hc)+"_"+str(Q),eos,hc);ref=radial_poly(hc,Q)
    row=dict(hc=hc,Q=Q,R=b.radius_km,M=b.mass_geom_km,M_sun=b.mass_msun,
        independent_R=ref["R"],independent_M=ref["M"],comparison=pair(b,ref),metric_errors=profile_error(b,ref))
    assert max(row["comparison"].values())<1e-6
    assert max(v for q in row["metric_errors"] for k,v in q.items() if k!="r")<1e-6
    polys.append(row);poly_cases[(hc,Q)]=(b,ref)
    (A/("poly_"+str(hc)+"_"+str(Q)+".json")).write_text(json.dumps(dict(summary=b.summary(),profile=b.profile(129)),allow_nan=False,indent=2)+"\n")
css=[]
for hc in (.07,.15,.35,.2000001):
    b=run("css_"+str(hc),BackgroundEOS.piecewise_css(),hc);ref=radial_css(hc)
    row=dict(hc=hc,R=b.radius_km,M=b.mass_geom_km,M_sun=b.mass_msun,comparison=pair(b,ref),
             metric_errors=profile_error(b,ref),interfaces=b.interface_states(),reference_interfaces=ref["events"])
    assert max(row["comparison"].values())<1e-6
    assert max(v for q in row["metric_errors"] for k,v in q.items() if k!="r")<1e-6
    for q,v in zip(b.interface_states(),ref["events"]):
        # Tiny core has small absolute radius/mass; separate strict absolute
        # tolerances from relative total M,R target.
        a=q["inner"];assert abs(a["r_km"]-v["r"])<=max(1e-7,1e-6*v["r"])
        assert abs(a["m_geom_km"]-v["m"])<=max(1e-10,1e-6*abs(v["m"]))
    css.append(row)
    (A/("css_"+str(hc)+".json")).write_text(json.dumps(dict(summary=b.summary(),profile=b.profile(129)),allow_nan=False,indent=2)+"\n")
# Independent dense-output differential residual: finite difference of actual
# m,P,Phi,Lambda along the integrated radial profile, not algebraic RHS copies.
b,ref=poly_cases[(.3,0.)];res=[]
for frac in (.03,.08,.15,.25,.4,.55,.7,.85,.95,.99):
    q=b.state_at_radius(b.radius_km*frac)
    for delta in (1e-4,5e-5,2.5e-5):
        dr=b.radius_km*delta
        lo=b.state_at_radius(q.r_km-dr);hi=b.state_at_radius(q.r_km+dr)
        row=dict(r=q.r_km,delta=delta)
        for f,df in (("m_geom_km","dm_dr"),("pressure","dP_dr"),("Phi","dPhi_dr"),("Lambda","dLambda_dr")):
            fd=(getattr(hi,f)-getattr(lo,f))/(hi.r_km-lo.r_km)
            row[f]=diff(fd,getattr(q,df),1e-12)
        res.append(row)
assert max(v for q in res if q["delta"]==2.5e-5 for k,v in q.items() if k not in ("r","delta"))<1e-6
# Center-order/start and integrator/max step separated.
base,ref=poly_cases[(.3,0.)]
refinement=[]
for order in (2,4):
    for r0 in (.2,.05,.01):
        v=run(f"center_{order}_{r0}",base.eos,.3,center_order=order,r0_km=r0)
        refinement.append(dict(axis="center",order=order,r0=r0,comparison=pair(v,ref)))
for method in ("DOP853","RK45"):
    for step in (.02,.005,.001):
        v=run(f"integrator_{method}_{step}",base.eos,.3,method=method,max_step_h=step)
        refinement.append(dict(axis="integrator_grid",method=method,max_step_h=step,comparison=pair(v,ref)))
surface=[]
for name,b in (("smooth_poly",base),("selfbound",run("surface_css",BackgroundEOS.piecewise_css(),.35))):
    for order in (1,2):
        for h in (1e-3,5e-4,2.5e-4,1.25e-4):
            surface.append(dict(case=name,**surface_reconstruction(b,h,order)))
# EOS interpolation errors at same central density; explicit lower analytic completion.
analytic=MaterialModel.analytic();eos=BackgroundEOS.from_material(analytic,completion="declared_analytic_to_zero")
n=.53
b=run("table_reference",eos,eos.enthalpy_at_density(n))
tables=[]
for N in (9,17,33,65):
    raw=analytic.sampled_table_bytes(N);digest=hashlib.sha256(raw).hexdigest()
    tab=MaterialModel.tabulated(raw,digest);te=BackgroundEOS.from_material(tab,completion=analytic)
    v=run("table_"+str(N),te,te.enthalpy_at_density(n))
    tables.append(dict(nodes=N,source_sha256=digest,R=v.radius_km,M=v.mass_geom_km,
         comparison=pair(v,dict(R=b.radius_km,M=b.mass_geom_km))))
    (A/("table_"+str(N)+".json")).write_bytes(raw)
assert max(tables[-1]["comparison"].values())<max(tables[0]["comparison"].values())
# Actual locked EOS: full source has its own surface law. New exact EOS
# RHS is compared with historical independent Python piece-law evaluator.
sources=[]
for name,n in (("smooth",.54),("M2",.30385128926615257),("M3",.192510767556007)):
    mat=MaterialModel.from_locked_representation(*source_bytes(name));e=BackgroundEOS.from_material(mat)
    b=run("locked_"+name,e,None,central_density_fm3=n,rtol=3e-10,atol=1e-12)
    old=solve_sharp_background(SharpContractEnthalpyEOS(mat._native.barotrope),n,r0_km=.001,
            rtol=3e-11,atol=3e-12,surface_h=0.,max_step_h=.0008)
    # Old reference uses radius/mass enthalpy coordinates and independent EOS
    # piece evaluator, but the same physical source contract.
    c=pair(b,dict(R=old.radius_km,M=old.mass_geom_km))
    oracle_calls.append(dict(kind="legacy_python_piece",name=name,nfev=old.solution.nfev))
    assert max(c.values())<1e-6,(name,c)
    tr=run("truncated_"+name,e,None,central_density_fm3=n,surface_policy="truncated",surface_h=3e-8,
           rtol=3e-10,atol=1e-12)
    sources.append(dict(name=name,source_sha256=mat.source_sha256,central_density=n,R=b.radius_km,M=b.mass_geom_km,
        M_sun=b.mass_msun,reference_R=old.radius_km,reference_M=old.mass_geom_km,comparison=c,
        cutoff_R=tr.radius_km,cutoff_M=tr.mass_geom_km,cutoff_pressure=tr.surface_map()["interior"]["pressure"],
        cutoff_vacuum_matched=tr.vacuum_matched,interfaces=b.interface_states(),surface=b.surface_map()))
    (A/("locked_"+name+".json")).write_text(json.dumps(dict(summary=b.summary(),profile=b.profile(257)),allow_nan=False,indent=2)+"\n")
nfev=sum(x["nfev"] for x in calls);refs=sum(x["nfev"] for x in oracle_calls)
assert used()<=200000,("campaign evaluations",used())
assert len(calls)+test_counts["successful_solves"]<=64,("campaign solves",len(calls),test_counts)
out=dict(schema="ns_cowling.full_gr.g03.background_audit.v1",geometry=geometry,polytropes=polys,css=css,
         dense_residual=res,refinement=refinement,surface_reconstruction=surface,table_refinement=tables,
         actual_locked_sources=sources,solver_calls=calls,reference_calls=oracle_calls,
         production_solves=len(calls),production_rhs_evaluations=nfev,reference_rhs_evaluations=refs,
         focused_test_work=test_counts,campaign_counted_evaluations=used(),
         campaign_production_solve_count=len(calls)+test_counts["successful_solves"],
         symbolic_center_and_vacuum=True,scope="finite actual background cases and sampled metrics; stellar perturbation spectrum NOT_RUN",
         native_kernel_sha256=kernel.sha256,versions={"numpy":np.__version__,"scipy":scipy.__version__,"sympy":s.__version__})
(A/"background_audit.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print("G03_BACKGROUND",len(calls),nfev,refs)
print("GEOMETRY",[(q["C"],q["comparison"]) for q in geometry])
print("POLYTROPES",[(q["hc"],q["Q"],q["R"],q["M_sun"],q["comparison"]) for q in polys])
print("CSS",[(q["hc"],q["R"],q["M_sun"],q["comparison"],[j["inner"]["r_km"] for j in q["interfaces"]]) for q in css])
print("SOURCES",[(q["name"],q["R"],q["M_sun"],q["comparison"],q["R"]-q["cutoff_R"]) for q in sources])
print("RESIDUAL",max(v for q in res if q["delta"]==2.5e-5 for k,v in q.items() if k not in ("r","delta")))
print("TABLE",[(q["nodes"],q["comparison"]) for q in tables])
