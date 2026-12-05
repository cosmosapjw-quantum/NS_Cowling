"""N03: independent SI, analytic and radial TOV reference, typed boundaries."""
import ctypes as ct
from dataclasses import asdict
import json, math, os, subprocess
from pathlib import Path
import numpy as np
import pytest
from scipy.integrate import solve_ivp
from compose_eos import stellar_cowling_tov_native as tov
from compose_eos import stellar_cowling_native as native
from compose_eos import stellar_sharp_native as sharp
from compose_eos.stellar_background import C_SI,G_SI,GM_SUN_NOMINAL,MEV_FM3_TO_PA,MEV_FM3_TO_GEOM_KM2,MSUN_GEOM_KM
from compose_eos.native_source_state import NativeSourceEOS
from test_native_source_state import load,NCS
ROOT=Path(__file__).resolve().parents[3]
BM=json.loads((ROOT/"specs/production/benchmark_matrix.json").read_text())
CASES={c["id"]:c for c in BM["cases"]}
GEOM=MEV_FM3_TO_GEOM_KM2
KG_TO_KM=G_SI/(1000*C_SI**2)
PA_TO_KM2=1e6*G_SI/C_SI**4
OUTPUT=os.environ.get("N03_EVIDENCE_DIR")
def record(name,value):
    if OUTPUT:
        p=Path(OUTPUT)/(name+".json")
        p.write_text(json.dumps(value,indent=2,allow_nan=False)+"\n")
def rel(a,b):
    return abs(a-b)/abs(b)
def measures(star):
    return dict(M_msun=float(star.mass_msun),R_km=float(star.radius_km),C=float(star.mass_geom_km/star.radius_km),
                nfev=int(star.nfev if hasattr(star,"nfev") else star.solution.nfev))

class ConstantEnergy:
    """B01: mathematical background oracle, never a production EOS."""
    def __init__(self):
        spec=CASES["B01"]["parameters"]
        self.e=3*spec["compactness"]/(4*math.pi*(spec["R_m"]/1000)**2)
        self.hc=-math.log((3-1/math.sqrt(1-2*spec["compactness"]))/2)
    def enthalpy_at_density(self,n):return float(n)
    def state_at_enthalpy(self,h):
        return dict(p=self.e*math.expm1(h)/GEOM,epsilon=self.e/GEOM,cs2_over_c2=1e100)
    def r_m(self,h):
        u=lambda x:3-2*math.exp(-x)
        r=math.sqrt((1-(u(h)/u(self.hc))**2)/(8*math.pi*self.e/3))
        return r,4*math.pi*self.e*r**3/3

class RestMass:
    """B05/B06 P=K rho0^2, eps=rho0 c^2+P, with analytic h."""
    def __init__(self,case):
        self.spec=CASES[case]["parameters"]
        self.K=self.spec["K_SI"]; self.rho=self.spec["rho0_c_kg_m3"]
        self.hc=math.log1p(2*self.K*self.rho/C_SI**2)
    def enthalpy_at_density(self,n):return float(n)
    def state_at_enthalpy(self,h):
        rho=C_SI**2/(2*self.K)*math.expm1(h)
        p=self.K*rho*rho;e=rho*C_SI**2+p
        return dict(p=p/MEV_FM3_TO_PA,epsilon=e/MEV_FM3_TO_PA,
                    cs2_over_c2=0. if h==0 else 2*p/(e+p))

@pytest.fixture(scope="module")
def si_lib(tmp_path_factory):
    d=tmp_path_factory.mktemp("n03_si")
    s=ROOT/"oscillation_source/support/src"; sol=ROOT/"oscillation_source/solutions/src"
    files=[s/f"{x}.f90" for x in ("ns_precision","ns_status","ns_physical_constants","ns_numerics_types","ns_dopri_stages","ns_background_records","ns_surface_events")]
    files += [sol/x for x in ("eos/ns_eos_types.f90","numerics/ns_adaptive_rk.f90","structure/ns_tov.f90")]
    # ns_surface_events uses ns_safe_math (compile before it).
    files.insert(3,s/"ns_safe_math.f90")
    files += [Path(__file__).with_name("n03_si_probe.f90")]
    cmd=["gfortran","-O2","-fcheck=all","-fPIC","-shared","-J",str(d),"-I",str(d),*map(str,files),"-o",str(d/"si.so")]
    subprocess.run(cmd,cwd=d,check=True,capture_output=True,text=True,timeout=90)
    lib=ct.CDLL(str(d/"si.so"))
    lib.n03_si_star.argtypes=[ct.c_int]+[ct.c_double]*5+[ct.c_int,np.ctypeslib.ndpointer(dtype=np.float64,flags="F_CONTIGUOUS"),ct.POINTER(ct.c_int),ct.POINTER(ct.c_int)]
    lib.n03_si_star.restype=None
    return lib
def run_si(lib,eos,hs):
    st=ct.c_int(-1); count=ct.c_int();cap=50001
    a=np.zeros((5,cap),order="F")
    e=eos.state_at_enthalpy(eos.hc)
    pcut=eos.state_at_enthalpy(hs)["p"]*MEV_FM3_TO_PA
    lib.n03_si_star(1 if isinstance(eos,ConstantEnergy) else 2,
        e["epsilon"]*MEV_FM3_TO_PA,e["p"]*MEV_FM3_TO_PA,pcut,1.,1e-11,cap,a,ct.byref(count),ct.byref(st))
    assert st.value==0 and count.value>2, (st.value,count.value)
    return a[:,:count.value].copy()
def radial(eos,hs):
    # Independent coordinate and adaptive method, no native interpolation.
    # Test-only vacuum-clamped RHS is used solely for locating the
    # positive cutoff event, not to admit a production exterior EOS.
    r0=1e-4
    st=eos.state_at_enthalpy(eos.hc);p=st["p"]*GEOM;e=st["epsilon"]*GEOM
    init=[4*math.pi*e*r0**3/3,eos.hc-2*math.pi*(e/3+p)*r0*r0]
    def rhs(r,y):
        m,h=y
        s=eos.state_at_enthalpy(max(float(h),0.))
        p,e=s["p"]*GEOM,s["epsilon"]*GEOM
        g=(m+4*math.pi*r**3*p)/(r*(r-2*m))
        return [4*math.pi*r*r*e,-g]
    def event(r,y):return y[1]-hs
    event.terminal=True;event.direction=-1
    a=solve_ivp(rhs,(r0,200.),init,events=event,method="DOP853",
                atol=[1e-15,1e-14],rtol=3e-13,max_step=.025,dense_output=True)
    assert a.success and len(a.t_events[0])==1
    R=float(a.t_events[0][0]);M=float(a.y_events[0][0,0])
    return R,M,a.sol

@pytest.mark.parametrize("case",["B01","B05","B06"])
def test_units_full_si_vs_geom(si_lib,case):
    eos=ConstantEnergy() if case=="B01" else RestMass(case)
    hs=1e-4
    bg=tov.solve_background_native(eos,eos.hc,surface_h=hs,source_backend="python_reference",
            rtol=1e-11,atol=1e-13,max_step_h=.001,native_samples=8193)
    si=run_si(si_lib,eos,hs)
    R=si[0,-1]/1000;M=si[1,-1]*KG_TO_KM
    d=dict(R_relative=rel(bg.radius_km,R),M_relative=rel(bg.mass_geom_km,M),
           C_relative=rel(bg.mass_geom_km/bg.radius_km,M/R))
    assert max(d.values())<=1e-6,d
    # Actual SI profile at pressure/enthalpy-matched interior points.
    ps=si[2]
    h=np.log1p(ps/(eos.e/PA_TO_KM2)) if case=="B01" else np.log1p(2*eos.K*np.sqrt(ps/eos.K)/C_SI**2)
    ix=np.where((h>hs+.1*(eos.hc-hs))&(h<hs+.9*(eos.hc-hs)))[0][::max(1,len(h)//80)]
    assert len(ix)>5
    max_profile={k:0. for k in ("r_over_R","m_over_M","Phi_abs","pressure_relative")}
    for i in ix:
        s=bg.state_at_enthalpy(float(h[i]))
        max_profile["r_over_R"]=max(max_profile["r_over_R"],abs(s["r_km"]-si[0,i]/1000)/R)
        max_profile["m_over_M"]=max(max_profile["m_over_M"],abs(s["m_geom_km"]-si[1,i]*KG_TO_KM)/M)
        max_profile["Phi_abs"]=max(max_profile["Phi_abs"],abs(s["Phi"]-si[3,i]))
        max_profile["pressure_relative"]=max(max_profile["pressure_relative"],rel(s["p"]*MEV_FM3_TO_PA,si[2,i]))
    assert max(max_profile.values())<=2e-6,max_profile
    extra={}
    if case=="B01":
        r,m=eos.r_m(hs)
        extra=dict(analytic_R_relative=rel(bg.radius_km,r),analytic_M_relative=rel(bg.mass_geom_km,m))
        assert max(extra.values())<=1e-6
    record("units_"+case,dict(case=case,native=measures(bg),legacy_si={"R_km":R,"m_geom_km":M,"M_msun":M/MSUN_GEOM_KM,"accepted_points":si.shape[1]},
          differences=d,profile_error=max_profile,analytic=extra,finite_surface_h=hs))
@pytest.mark.parametrize("case",["B01","B05","B06"])
def test_center_and_refinement(case):
    eos=ConstantEnergy() if case=="B01" else RestMass(case)
    hs=1e-4
    R,M,sol=radial(eos,hs)
    if case=="B01":
        a,b=eos.r_m(hs);assert rel(R,a)<1e-9 and rel(M,b)<1e-9
    base=dict(surface_h=hs,rtol=1e-11,atol=1e-13,max_step_h=.001,native_samples=8193,r0_km=.001)
    axes={"center_radius_km":[.01,.003,.001],"tolerance":[1e-8,1e-10,1e-11],
          "source_geometry_samples":[2049,4097,8193]}
    rows={}
    # Center and ODE convergence are not inferred from the correlated grid axis.
    for axis,vals in axes.items():
        rows[axis]=[]
        for v in vals:
            kw=base.copy()
            if axis=="center_radius_km":kw["r0_km"]=v
            elif axis=="tolerance":kw.update(rtol=v,atol=v*.01)
            else:kw["native_samples"]=v
            st=tov.solve_background_native(eos,eos.hc,source_backend="python_reference",**kw)
            d=dict(M_relative=rel(st.mass_geom_km,M),R_relative=rel(st.radius_km,R))
            interior=[]
            for frac in (.15,.4,.7,.9):
                r=R*frac;mr,h=map(float,sol(r));s=st.state_at_enthalpy(h)
                interior.append(dict(r_fraction=frac,r_over_R=abs(s["r_km"]-r)/R,
                    m_over_M=abs(s["m_geom_km"]-mr)/M,
                    Phi_abs=abs(s["Phi"]-(.5*math.log1p(-2*M/R)-h+hs))))
            if axis=="center_radius_km":
                assert max(d.values())<=1e-6,(case,axis,v,d)
                assert max(max(q[k] for k in ("r_over_R","m_over_M","Phi_abs")) for q in interior)<=2e-6
            rows[axis].append(dict(control=v,observables=measures(st),errors=d,interior=interior))
    # Tightest tuple is the actual release-relevant analytic accuracy check.
    for axis in rows:
        assert max(rows[axis][-1]["errors"].values())<=1e-6
    record("refinement_"+case,dict(case=case,reference={"R_km":R,"m_geom_km":M,"M_msun":M/MSUN_GEOM_KM},axes=rows,
        note="finite sampled differences to radial DOP853; no rigorous error bound or inferred order"))

@pytest.fixture(scope="module",params=["M2","M3"])
def locked(request):
    e,d=load(request.param)
    return request.param,NativeSourceEOS(e),d
def test_surface_pressure_and_enthalpy(locked):
    name,e,digest=locked
    nc=NCS[name];hcut=3e-8
    pcut=e.state_at_enthalpy(hcut)["p"]*MEV_FM3_TO_PA
    a=tov.solve_tov_contract(e,nc,surface_h=hcut,native_samples=2049)
    b=tov.solve_tov_contract(e,nc,p_cut_pa=pcut,native_samples=2049)
    for x in (a,b):
        st=tov.tov_state_at_enthalpy(x,x.surface_h)
        assert st.valid and st.p_geom_km2>0 and st.surface_definition["vacuum_matching"] is False
        assert abs(st.Phi-.5*math.log1p(-2*x.mass_geom_km/x.radius_km))<=2e-15
        assert st.surface_definition["actual_pressure_pa"]==pytest.approx(pcut,rel=2e-10)
    assert a.config["surface_definition"]["policy"]=="finite_enthalpy_cutoff"
    assert b.config["surface_definition"]["policy"]=="finite_pressure_cutoff"
    assert rel(a.mass_geom_km,b.mass_geom_km)<=2e-7 and rel(a.radius_km,b.radius_km)<=2e-7
    rows=[]
    for h in (3e-7,3e-8,3e-9):
        try:
            x=tov.solve_tov_contract(e,nc,surface_h=h,native_samples=2049)
        except (ValueError,RuntimeError) as exc:
            rows.append(dict(h=h,status="BLOCKED_OR_NUMERICAL_FAILURE",reason=str(exc)));continue
        st=tov.tov_state_at_enthalpy(x,h)
        rows.append(dict(h=h,status="ACCEPTED",Pcut_pa=st.surface_definition["actual_pressure_pa"],**measures(x)))
    assert rows[1]["status"]=="ACCEPTED"
    record("surface_"+name,dict(model=name,source_sha256=digest,cutoff_levels=rows,pressure_cutoff_pa=pcut,
        same_cutoff_M_relative=rel(a.mass_geom_km,b.mass_geom_km),same_cutoff_R_relative=rel(a.radius_km,b.radius_km),
        note="different cutoff changes model, not pure ODE refinement"))
def test_phase_event_and_no_crossing(locked):
    name,e,digest=locked; nc=NCS[name];hs=3e-8
    star=tov.solve_tov_contract(e,nc,surface_h=hs,native_samples=2049)
    assert len(star.interfaces)==1 and len(star.solution.segments)==2
    t=e.transitions[0];ht=t["h"]
    with pytest.raises(tov.TOVContractError,match="PHASE_SIDE_REQUIRED"):
        tov.tov_state_at_enthalpy(star,ht)
    lo=tov.tov_state_at_enthalpy(star,ht,side="low");hi=tov.tov_state_at_enthalpy(star,ht,side="high")
    assert lo.phase_side=="low" and hi.phase_side=="high"
    for k in ("r_km","m_geom_km","Phi","Lambda","p_geom_km2","dPhi_dr_km"):
        assert getattr(lo,k)==pytest.approx(getattr(hi,k),rel=2e-12,abs=2e-13),(name,k)
    assert hi.epsilon_geom_km2>lo.epsilon_geom_km2
    assert hi.dm_dr>lo.dm_dr>0 and hi.dP_dr_km3<lo.dP_dr_km3<0
    for side,st in (("low",lo),("high",hi)):
        truth=e.state_at_enthalpy(ht,side)
        assert st.epsilon_geom_km2==pytest.approx(truth["epsilon"]*GEOM,rel=2e-10)
        assert st.dm_dr==pytest.approx(4*math.pi*st.r_km**2*st.epsilon_geom_km2,rel=2e-13)
    # Actual one-sided finite differences of independently queried EOS states.
    # Probe strictly inside each phase and away from other source knots.
    derivatives={}
    for side,direction,st in (("low",-1,lo),("high",1,hi)):
        dist=min(abs(x-ht) for x in e.break_h if abs(x-ht)>1e-12)
        dh=min(1e-8,dist/100)
        hq=ht+direction*dh
        a=tov.tov_state_at_enthalpy(star,hq)
        assert a.phase_side==side
        ratio=(a.p_geom_km2-st.p_geom_km2)/(a.epsilon_geom_km2-st.epsilon_geom_km2)
        assert ratio==pytest.approx(st.chi,rel=2e-3),(name,side,ratio,st.chi)
        derivatives[side]={"h_step":dh,"chi":st.chi,"finite_difference":ratio}
    below=tov.solve_tov_contract(e,.9*t["n_low"],surface_h=hs,native_samples=2049)
    assert not below.interfaces and len(below.solution.segments)==1
    st=tov.tov_state_at_enthalpy(below,below.h_start)
    assert st.phase_side=="low"
    record("phase_"+name,dict(model=name,source_sha256=digest,low=asdict(lo),high=asdict(hi),
          derivative_checks=derivatives,no_core=measures(below),source_jump_count=1,crossed_jump_count=0))
def test_invalid_domains_and_horizon(locked):
    name,e,digest=locked;nc=NCS[name]
    star=tov.solve_tov_contract(e,nc,surface_h=3e-8,native_samples=2049)
    for h in (np.nan,np.inf,np.nextafter(star.surface_h,0),np.nextafter(star.h_start,np.inf)):
        with pytest.raises(tov.TOVContractError):tov.tov_state_at_enthalpy(star,h)
    with pytest.raises(tov.TOVContractError):tov.tov_state_at_enthalpy(star,e.transitions[0]["h"],side="invalid")
    for kwargs in ({},{"surface_h":0.},{"surface_h":-1.},{"surface_h":star.h_c},{"surface_h":3e-8,"p_cut_pa":1e20},
                   {"p_cut_pa":-1.},{"surface_h":e.transitions[0]["h"]},{"surface_h":3e-8,"r0_km":1e-15}):
        with pytest.raises(tov.TOVContractError):tov.solve_tov_contract(e,nc,**kwargs)
    with pytest.raises(tov.TOVContractError):tov.solve_tov_contract(e,2*e.density_domain[1],surface_h=3e-8)
    t=e.transitions[0]
    with pytest.raises(tov.TOVContractError):tov.solve_tov_contract(e,(t["n_low"]+t["n_high"])/2,surface_h=3e-8)
    # Native geometry rejects zero mass, horizon, and unresolved denominator.
    dll=native._native_library()
    for m,r in ((0.,10.),(5.,10.),(np.nextafter(5.,0),10.)):
        out=np.ones((5,1),order="F");st=ct.c_int(-1)
        dll.tov_native_geometry(1,np.array([.1]),.01,m,r,np.asfortranarray([[r],[m]]),
           np.array([.001]),np.array([.5]),out,ct.byref(st))
        assert st.value!=0 and np.all(out==0)
def test_invalid_native_phase_near_boundary():
    # Existing C20 helper accepted a one-ulp excursion via the s tolerance.
    x=sharp._NativePhase(.2,.2,.11,np.array([0.,.1,.2,.3]),
                         np.array([[1.,.1],[2.,.2],[3.,.3],[4.,.4]]),0)
    with pytest.raises(RuntimeError):x.sol(np.nextafter(.11,0))

def test_units_weak_field_log1p():
    dll=native._native_library();r=10.;m=1e-18
    vals=np.empty((5,1),order="F");status=ct.c_int(-1)
    dll.tov_native_geometry(1,np.array([.01]),.01,m,r,np.asfortranarray([[r],[m]]),
                          np.array([1e-20]),np.array([.5]),vals,ct.byref(status))
    assert status.value==0
    assert vals[2,0]==pytest.approx(-.5*math.log1p(-2*m/r),rel=1e-14,abs=0)
    assert vals[2,0]>0

def test_surface_smooth_declared_contract():
    e,d=load("smooth");e=NativeSourceEOS(e)
    a=tov.solve_tov_contract(e,.54,surface_h=1e-4,native_samples=4097)
    assert a.config["source_jump_count"]==a.config["crossed_jump_count"]==0
    assert a.config["source_state_backend"]=="fortran_state"
    for h in (a.surface_h,.5*a.h_start,a.h_start):
        s=tov.tov_state_at_enthalpy(a,h)
        assert s.valid and s.phase_side=="regular"
        assert s.dm_dr>0 and s.dP_dr_km3<0
        assert s.Phi==pytest.approx(.5*math.log1p(-2*a.mass_geom_km/a.radius_km)-h+a.surface_h,rel=2e-13,abs=1e-14)
    with pytest.raises(tov.TOVContractError):tov.tov_state_at_enthalpy(a,.5*a.h_start,side="low")
    c=a.config["center_expansion"]
    assert abs((a.h_c-a.h_start)-c["a"]*c["r0_km"]**2/2)<2e-16
    assert c["omitted_m5_km"]<0
    record("smooth_declared",dict(source_sha256=d,observables=measures(a),surface=a.config["surface_definition"],
                                  center=c,backend=a.config["source_state_backend"]))

def test_invalid_generic_production_and_native_profile():
    with pytest.raises(tov.TOVContractError,match="BLOCKED_INPUT"):
        tov.solve_tov_contract(ConstantEnergy(),.1,surface_h=1e-4)
    s=np.ascontiguousarray([0.,.1,.2,.3]);p=np.array([.001,.0008,.0005,.0001])
    e=np.array([.002,.0018,.0015,.0011]);ds=np.full(4,-.001)
    out=np.ones((2,4),order="F");st=ct.c_int();n=ct.c_int()
    # r0-2m0 too small to resolve; must return failure with no profile.
    native._native_library().tov_native_profile(4,s,p,e,ds,ds,1.,np.nextafter(.5,0.),
                                               1e-9,1e-11,1e-15,.001,10,out,ct.byref(n),ct.byref(st))
    assert st.value!=0 and np.all(out==0) and n.value==0

def test_invalid_smooth_grid_near_boundary():
    eos=ConstantEnergy()
    x=tov.solve_background_native(eos,eos.hc,surface_h=1e-4,source_backend="python_reference",native_samples=1025)
    with pytest.raises(ValueError):x.coefficients_on_s(np.nextafter(x.s[-1],np.inf))
