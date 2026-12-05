"""N02 bounded conformance, independent analytic oracle and native consumer tests."""
import ctypes as ct
import hashlib, io, json, math, time, zipfile
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mpctx
import mpmath as mp
import numpy as np
import pytest
from compose_eos import stellar_cowling_native as native
from compose_eos import stellar_sharp_native as sharp
from compose_eos.stellar_background import ContractEnthalpyEOS
from compose_eos.stellar_sharp import SharpContractEnthalpyEOS
from compose_eos.stellar_cowling import CowlingSettings
from compose_eos.stellar_cowling_tov_native import solve_background_native
from compose_eos.whole_crust import WholeCrustBarotrope
from compose_eos.native_source_state import NativeSourceEOS, NativeSourceError, phase_grid
ROOT=Path('/home/cosmosapjw/ns_cowling_wt/integration_main_20261205')
LOCK=json.loads((ROOT/"specs/production/source_baseline_lock.json").read_text())["archive"]
KEYS=("n","p","epsilon","mu","cs2_over_c2")
NCS={"M2":.30385128926615257,"M3":.192510767556007}
def load(name):
    if name=="smooth":
        raw=(ROOT/"data/core_support_20261117/primary_v1/REPRESENTATION.json").read_bytes()
        return ContractEnthalpyEOS(WholeCrustBarotrope.from_contract(json.loads(raw))),hashlib.sha256(raw).hexdigest()
    raw=(ROOT/LOCK["path"]).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==LOCK["sha256"]
    spec=LOCK["contracts"][0 if name=="M2" else 1]
    with zipfile.ZipFile(io.BytesIO(raw)) as outer,zipfile.ZipFile(io.BytesIO(outer.read(LOCK["nested_member"]))) as inner:
        content=inner.read(spec["member"])
    assert hashlib.sha256(content).hexdigest()==spec["sha256"]
    return SharpContractEnthalpyEOS(WholeCrustBarotrope.from_contract(json.loads(content))),spec["sha256"]

@pytest.fixture(scope="module",params=["M2","M3","smooth"])
def source(request):
    e,d=load(request.param)
    return request.param,e,NativeSourceEOS(e),d

def errors(a,b):
    mask=b!=0
    assert np.all(a[~mask]==0)
    return np.max(np.where(mask,abs(a-b)/np.where(mask,abs(b),1),0),axis=1)

def oracle(e,n,h,side="high"):
    """60-digit analytic arithmetic at the declared binary64 query coordinate.

    Phase selection is the archived contract's deterministic binary64
    search convention; independent high precision uses the same chosen piece,
    rather than comparing opposite derivatives at a rounded knot.
    """
    mp.mp.dps=60
    M=lambda x:mp.mpf(float(x))
    b=e.barotrope; a=M(e.a); g=M(b.surface.gamma); hh=M(h)
    # Surface is defined directly in h and needs expm1, not rounded mu-a.
    if h<=e.h_surface_anchor:
        n0,p0=M(b.surface.n0),M(b.surface.p0)
        rho=min(n0,n0*mp.power(a*mp.expm1(hh)*(g-1)/g/(p0/n0),1/(g-1)))
        P=p0*mp.power(rho/n0,g);q=p0/n0*mp.power(rho/n0,g-1)
        mu=a+g*q/(g-1);eps=a*rho+P/(g-1);chi=g*q/mu
        return np.array(list(map(float,(rho,P,eps,mu,chi))))
    mu64=float(e.a*math.exp(h))
    if h<=e.h_outer_end:
        i=int(np.clip(np.searchsorted(b.outer.mu,mu64,side="right")-1,0,len(b.outer.gamma)-1))
        g=M(b.outer.gamma[i]);P0=M(b.outer.p[i]);n0=M(b.outer.nb[i]);q=P0/n0
        mu=M(mu64);delta=mu-M(b.outer.mu[i])
        x=delta/q if abs(g-1)<mp.mpf("1e-10") else mp.log1p(delta*(g-1)/(g*q))/(g-1)
        rho=n0*mp.exp(x);P=P0*mp.exp(g*x);eps=mu*rho-P;chi=g*P/(mu*rho)
    else:
        trans=getattr(e,"_transition",lambda h:None)(h)
        if trans is not None:
            i=trans["index"];row=i if side=="low" else i+1
            inter=b.upper_intervals[i-1 if side=="low" else i+1]
            endpoint=1 if side=="low" else 0
        elif h<=e.h_bridge_end:
            inter=b.bridge;endpoint=None
        else:
            arr=getattr(e,"_mu_search",b.upper_mu)
            i=int(np.clip(np.searchsorted(arr,mu64,side="right")-1,0,len(b.upper_intervals)-1))
            inter=b.upper_intervals[i];endpoint=None
        l,r=M(inter.mu_left),M(inter.mu_right)
        mu=l if endpoint==0 else r if endpoint==1 else M(np.clip(mu64,inter.mu_left,inter.mu_right))
        w=r-l;t=(mu-l)/w;nL,nR=M(inter.n_left),M(inter.n_right);pL,pR=M(inter.p_left),M(inter.p_right)
        if hasattr(inter,"kappa"):
            k=M(inter.kappa);yl=nL/l;dy=nR/r-yl
            if k==0:phi=t;dphi=1;f0=t*t/2;f1=t**3/3
            else:
                den=mp.expm1(k);phi=mp.expm1(k*t)/den;dphi=k*mp.exp(k*t)/den
                f0=(mp.expm1(k*t)/k-t)/den
                f1=((mp.exp(k*t)*(k*t-1)+1)/k**2-t*t/2)/den
            rho=mu*(yl+dy*phi);d=yl+dy*phi+mu*dy*dphi/w
            P=pL+w*(yl*(l*t+w*t*t/2)+dy*(l*f0+w*f1))
            if t==0:rho,P=nL,pL
            if t==1:rho,P=nR,pR
        else:
            a1=w*nL;dp=pR-pL;a2=3*dp-2*a1-w*nR;a3=-2*dp+a1+w*nR
            P=pL+t*(a1+t*(a2+t*a3))
            rho=(a1+t*(2*a2+3*a3*t))/w
            d=(2*a2+6*a3*t)/w**2
        eps=mu*rho-P
        if trans is not None:
            P=M(b.upper_p[i]);eps=M(b.upper_epsilon[row]);rho0=M(b.upper_n[row]);mu=(eps+P)/rho0
            chi=rho/(mu*d);rho=rho0
        else:chi=rho/(mu*d)
    return np.array(list(map(float,(rho,P,eps,mu,chi))))

def conformance(source):
    name,e,n,digest=source
    cuts=e.break_h
    rng=np.random.default_rng(4202)
    h=np.unique(np.r_[cuts,np.nextafter(cuts,0),np.nextafter(cuts,np.inf),
                     .5*(cuts[:-1]+cuts[1:]),rng.uniform(0,e.h_max,257),
                     np.geomspace(1e-20,e.h_surface_anchor,50)])
    # h=nextafter(0,+inf) underflows P,n in binary64, explicitly rejected.
    h=h[(h==0)|((h>=1e-20)&(h<=e.h_max))]
    start=time.perf_counter();got,reg=n.evaluate_many(h);nt=time.perf_counter()-start
    start=time.perf_counter()
    ref=np.array([[e.state_at_enthalpy(float(q))[key] for key in KEYS] for q in h]).T
    pt=time.perf_counter()-start
    mx=errors(got,ref)
    assert np.max(mx)<=2e-10,(name,mx)
    # Independent high precision: every piece midpoint plus surface
    # series, representative seeded points and all exact joins.
    hp=np.unique(np.r_[.5*(cuts[:-1]+cuts[1:]),cuts[::max(1,len(cuts)//32)],
         e.h_max,e.h_surface_anchor,e.h_outer_end,e.h_bridge_end,
         np.geomspace(1e-20,e.h_surface_anchor,20),rng.uniform(0,e.h_max,32)])
    hp=hp[(hp>=1e-20)&(hp<=e.h_max)]
    high,_=n.evaluate_many(hp)
    truth=np.array([oracle(e,n,float(q)) for q in hp]).T
    hm=errors(high,truth)
    assert np.max(hm)<=2e-10,(name,hm)
    H=got[1]+got[2];euler=np.max(abs(H-got[0]*got[3])/np.where(H>0,H,1))
    assert euler<=2e-10
    assert np.all(got[[0,1,2,4],1:]>0)
    assert np.max(got[4])<=1+1e-10
    assert set(reg)=={1,2,3,4}
    for t in getattr(e,"transitions",[]):
        ht=t["h"];lo=n.state_at_enthalpy(ht,"low");hi=n.state_at_enthalpy(ht,"high")
        assert lo["p"]==hi["p"] and hi["n"]>lo["n"] and hi["epsilon"]>lo["epsilon"]
        assert abs((hi["epsilon"]-lo["epsilon"])/(lo["mu"]*(hi["n"]-lo["n"]))-1)<2e-10
        for side,v in (("low",lo),("high",hi)):
            expected=oracle(e,n,ht,side)
            assert np.max(errors(np.array([[v[k]] for k in KEYS]),expected[:,None]))<=2e-10
    center=n.enthalpy_at_density(NCS.get(name,.54))
    surface=3e-8 if name!="smooth" else 1e-4
    ends=[center]+[t["h"] for t in n.transitions if surface<t["h"]<center]+[surface]
    refinement=[]
    for count in (1025,2049):
        phase_rows=[]
        for begin,end in zip(ends,ends[1:]):
            grid,hh,vals=n.phase_samples(center,surface,begin,end,count,extras=(end==surface))
            assert hh[0]==begin and hh[-1]==end
            assert np.all(np.diff(grid)>0) and np.all(np.diff(hh)<=0)
            assert np.all(np.isfinite(vals))
            phase_rows.append(dict(points=len(grid),max_s_gap=float(np.max(np.diff(grid)))))
        refinement.append(dict(requested=count,phases=phase_rows))
    for a,b in zip(refinement[0]["phases"],refinement[1]["phases"]):
        assert b["max_s_gap"]<=a["max_s_gap"]*(1+1e-10)
    return dict(source=name,sha256=digest,source_knots=len(cuts),queries=len(h),grid_refinement=refinement,
        high_precision_queries=len(hp),max_relative_python=dict(zip(KEYS,map(float,mx))),
        max_relative_60digit=dict(zip(KEYS,map(float,hm))),max_euler_relative=float(euler),
        chi_range=[float(np.min(got[4,1:])),float(np.max(got[4]))],
        native_batch_seconds=nt,python_scalar_seconds=pt)
def test_conformance(source):
    print("N02_CONFORMANCE",json.dumps(conformance(source),allow_nan=False),flush=True)

@pytest.mark.parametrize("kind",["duplicate","descending","nonfinite","negative","acausal","undeclared_jump","second_jump"])
def test_native_rejection(kind):
    e,_=load("M2");n=NativeSourceEOS(e)
    no,o,nu,u,s,b,bk,j=n._wire
    o=o.copy(order="F");u=u.copy(order="F");s=s.copy();b=b.copy()
    if kind=="duplicate":o[0,1]=o[0,0]
    if kind=="descending":o[1,1]=o[1,0]/2
    if kind=="nonfinite":u[2,1]=np.nan
    if kind=="negative":u[2,1]=-1
    if kind=="acausal":o[3,0]=1e12
    if kind=="undeclared_jump":j=0
    if kind=="second_jump":u[1,5]=u[1,4];u[3,5]=u[3,4]
    status=ct.c_int(-1)
    native._native_library().source_validate(no,o,nu,u,s,b,bk,j,ct.byref(status))
    assert status.value!=0
def test_query_and_reload():
    a,_=load("M2");b,_=load("M3");x,y=NativeSourceEOS(a),NativeSourceEOS(b)
    h=np.array([.01,0,.005,.01]);v,_=x.evaluate_many(h)
    y.evaluate_many(h)
    np.testing.assert_array_equal(x.evaluate_many(h)[0],v)
    for bad in ([],[-1],[float("nan")],[a.h_max+.01],[np.nextafter(0.,1.)]):
        with pytest.raises(NativeSourceError):x.evaluate_many(bad)
    with pytest.raises(NativeSourceError):x.evaluate_many(h,"invented")
    t=a.transitions[0]
    with pytest.raises(NativeSourceError):x.enthalpy_at_density((t["n_low"]+t["n_high"])/2)
    with pytest.raises(NativeSourceError):x.phase_samples(a.h_max,1e-7,a.h_max,1e-7,129)
    for knots in ([.02,.02],[.02,.01],[float("nan")]):
        with pytest.raises(NativeSourceError):phase_grid(.1,1e-7,.1,1e-7,knots,129)
def test_explicit_native_does_not_accept_generic_python_source():
    class Generic:
        def enthalpy_at_density(self,*args):
            raise AssertionError("unexpected fallback")
    with pytest.raises(NativeSourceError,match="INVALID_SOURCE"):
        solve_background_native(Generic(),.1,source_backend="fortran_state")

def test_multiple_declared_jumps_rejected():
    e,_=load("M2")
    e.barotrope.sharp_interfaces=set(e.barotrope.sharp_interfaces)|{5}
    with pytest.raises(NativeSourceError,match="UNSUPPORTED_TOPOLOGY"):NativeSourceEOS(e)

def run_star(name):
    e,d=load(name)
    if name=="smooth":
        star=solve_background_native(e,.54,surface_h=1e-4,native_samples=2049)
        sol=native.NativeCowlingDVODE(star,CowlingSettings(surface_h=1e-4),samples=2049)
        f=sol.matching_residual(2400.)
        return dict(M=star.mass_msun,R=star.radius_km,det=f)
    star=sharp.solve_sharp_background_native(e,NCS[name],surface_h=3e-8,native_samples=2049,
                                           rtol=3e-10,atol=3e-11,max_step_h=.004)
    sol=sharp.NativeSharpCowlingDVODE(star,CowlingSettings(surface_h=3e-8,rtol=1e-9,atol=1e-12),
        samples=4097,coefficient_backend="native_source_cs2",source_restart_relative_jump=.01)
    law="rapid" if name=="M2" else "slow"
    brackets,scan=sol.scan_source_brackets_native(np.ascontiguousarray([1500.,1600.,1800.,1900.,3700.,3800.,5100.,5200.]),conversion=law)
    return dict(M=star.mass_msun,R=star.radius_km,brackets=brackets,scan=scan)

def test_native_only_sharp_smooth_and_no_core(monkeypatch):
    a,_=load("M2");b,_=load("M3");c,_=load("smooth")
    def blocked(*args,**kwargs):raise AssertionError("Python numeric source/grid was called")
    for cls in (ContractEnthalpyEOS,SharpContractEnthalpyEOS):
        monkeypatch.setattr(cls,"state_at_enthalpy",blocked)
        monkeypatch.setattr(cls,"enthalpy_at_density",blocked)
    monkeypatch.setattr(sharp,"_one_phase_grid",blocked)
    for name,e in (("M2",a),("M3",b)):
        star=sharp.solve_sharp_background_native(e,NCS[name],surface_h=3e-8,native_samples=2049,
            rtol=3e-10,atol=3e-11,max_step_h=.004)
        assert star.config["source_state_backend"]=="fortran_state"
        sol=sharp.NativeSharpCowlingDVODE(star,CowlingSettings(surface_h=3e-8,rtol=1e-9,atol=1e-12),
             samples=4097,coefficient_backend="native_source_cs2")
        br=(1800.,1850.) if name=="M2" else (1550.,1600.)
        mode=sol.solve_mode(br,conversion="rapid" if name=="M2" else "slow",
                            profile_points=360,root_backend="fortran_source_exact")
        assert mode["source_callback_rhs_calls"]==0
        assert abs(mode["frequency_hz"]-(1842.3116593617328 if name=="M2" else 1564.2448940763072))<=.005
        no=sharp.solve_sharp_background_native(e,.9*e.transitions[0]["n_low"],surface_h=3e-8,native_samples=2049)
        assert no.interfaces==[] and len(no.solution.segments)==1
        cow=native.NativeCowlingDVODE(no,CowlingSettings(surface_h=3e-8),samples=2049)
        assert math.isfinite(cow.matching_residual(1000.))
    sm=solve_background_native(c,.54,surface_h=1e-4,native_samples=2049)
    assert sm.config["source_state_backend"]=="fortran_state"
    cow=native.NativeCowlingDVODE(sm,CowlingSettings(surface_h=1e-4),samples=2049)
    assert math.isfinite(cow.matching_residual(2400.))
def test_process_isolation():
    # Compile before spawn: concurrent cache publication remains N10.
    native._native_library()
    serial=[run_star(n) for n in ("M2","M3","M2")]
    with ProcessPoolExecutor(max_workers=2,mp_context=mpctx.get_context("spawn")) as pool:
        parallel=list(pool.map(run_star,("M2","M3","M2")))
    assert serial==parallel and serial[0]==serial[2]
    print("N02_PROCESS_ISOLATION",json.dumps({"jobs":3,"workers":2,"payload_equal":True}),flush=True)


@pytest.mark.parametrize("name,h",[
    ("M2",0.43850250151112147),
    ("M3",0.3369624850378134),
    ("smooth",0.2888365786194799),
])
def test_reference_coordinate_ignores_numpy_exp_rounding(name,h,monkeypatch):
    """One-ULP SIMD-exp drift must not select an adjacent source derivative."""
    e,_=load(name)
    n=NativeSourceEOS(e)
    got,_=n.evaluate_many([h])
    original_exp=np.exp
    def lower_rounded_exp(x,*args,**kwargs):
        return np.nextafter(original_exp(x,*args,**kwargs),0.)
    monkeypatch.setattr(np,"exp",lower_rounded_exp)
    ref=np.array([[e.state_at_enthalpy(h)[key]] for key in KEYS])
    mx=errors(got,ref)
    assert np.max(mx)<=2e-10,(name,h,mx)
    truth=oracle(e,n,h)[:,None]
    assert np.max(errors(got,truth))<=2e-10
