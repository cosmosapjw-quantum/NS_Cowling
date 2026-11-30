"""N06 finite-window coverage and raw native diagnostic contract."""
import math,ctypes as ct
import numpy as np
import pytest
from compose_eos import stellar_cowling_native as native
from compose_eos.stellar_sharp_native import NativeSharpCowlingDVODE
from compose_eos.stellar_cowling_tov_native import solve_tov_contract
from compose_eos.stellar_cowling import CowlingSettings
from test_native_source_state import load,NCS
from test_maxwell_interface_contract import wire

@pytest.fixture(scope="module")
def sharp_solver():
    e,d=load("M2")
    b=solve_tov_contract(e,NCS["M2"],surface_h=3e-8,native_samples=2049)
    return NativeSharpCowlingDVODE(b,CowlingSettings(surface_h=3e-8,rtol=1e-9,atol=1e-12,max_step_h=.002),samples=4097,coefficient_backend="native_source_cs2")

def test_native_singleton_shot_for_conditioning(sharp_solver):
    s=sharp_solver;hi,lo=s._phases
    f=np.array([1842.]);det=np.zeros(1);n=np.zeros(1,np.int32);st=np.full(1,-1,np.int32)
    cuts,status=ct.c_int(),ct.c_int(-1)
    with native._LOCK:
        dll=native._native_library();s._native_exact_eos_setup(dll)
        dll.cowling_native_sharp_source_scan(1,f,2,1e-9,1e-12,
           min(s._smax/200,.002/(2*s._smax)),10,len(hi["s"]),hi["s"],hi["vals"],hi["slopes"],
           len(lo["s"]),lo["s"],lo["vals"],lo["slopes"],s.background.h_start,.5*hi["s"][-1],wire(s.background),
           2,.01,det,n,st,ct.byref(cuts),ct.byref(status))
        native._ACTIVE=None
    assert status.value==0 and st[0]==0 and n[0]>0 and cuts.value>0
    _,rows=s.scan_source_brackets_native([1842.,1843.],conversion="rapid")
    assert det[0]==rows[0]["determinant"]

def test_native_polish_retains_failure_trial(sharp_solver):
    # New diagnostic entry must expose actual last bracket and evaluation
    # count even on rejection, without altering legacy accepted results.
    lib=native._native_library()
    assert hasattr(lib,"cowling_native_sharp_source_brent_diagnostic")

from compose_eos.root_conditioning import (scan_window, classify_samples, derivative_diagnostics,
    reference_polish, sharp_batch, sharp_polish, search_sharp_window, independent_join, RootContractError)

def batch(fn):
    def run(f):
        rows=[]
        for x in f:
            try:y=float(fn(float(x)))
            except (ValueError,ZeroDivisionError):y=math.nan
            rows.append(dict(frequency_hz=float(x),status=0 if math.isfinite(y) else 7,determinant=y if math.isfinite(y) else None))
        return rows
    return run

def test_known_roots_and_close_pair():
    fn=batch(lambda f:(f-1.41)*(f-1.47))
    r=scan_window(fn,(1.,2.),frequency_unit="Hz",initial_step_hz=.2,refinement_levels=3)
    assert r["levels"][0]["brackets_hz"]==[]
    assert len(r["brackets_hz"])==2 and r["unique_scan_points"]==41
    assert r["completeness"]=="NOT_CERTIFIED"
    actual=[reference_polish(fn,b,1e-10)["frequency_hz"] for b in r["brackets_hz"]]
    np.testing.assert_allclose(actual,[1.41,1.47],atol=1e-9,rtol=0)

def test_sampled_zero_duplicate_and_plateau():
    r=scan_window(batch(lambda f:f-1.5),(1.,2.),frequency_unit="Hz",initial_step_hz=.5,refinement_levels=2)
    assert r["brackets_hz"]==[] and len(r["exact_zero_candidates"])==1
    assert r["exact_zero_candidates"][0]["interval_hz"]==[1.5,1.5]
    assert len({x["frequency_hz"] for x in r["samples"]})==r["unique_scan_points"]
    z=scan_window(batch(lambda f:0. if 1.4<=f<=1.6 else f-1.5),(1.,2.),frequency_unit="Hz",initial_step_hz=.1,refinement_levels=1)
    assert z["exact_zero_candidates"][0]["status"]=="NUMERICALLY_UNRESOLVED_ZERO_PLATEAU"
    # Underflow-safe sign, not multiply negative tiny residuals.
    c=classify_samples([dict(frequency_hz=1.,determinant=1e-300,status=0),dict(frequency_hz=2.,determinant=-1e-300,status=0)])
    assert c["brackets_hz"]==[[1.,2.]]

def test_same_sign_near_root_and_flat_derivative():
    z=scan_window(batch(lambda f:(f-1.413)**2+1e-9),(1.,2.),frequency_unit="Hz",initial_step_hz=.1,refinement_levels=3)
    assert not z["brackets_hz"] and z["same_sign_valleys"]
    for fn in (lambda f:(f-1.5)**2,lambda f:1e-20*(f-1.5)):
        d=derivative_diagnostics(batch(fn),1.5,(1.,2.),steps=(.002,.01,.05))
        assert not d["valid"] and d["slope_per_hz"] is None

def test_pole_and_nan_do_not_admit():
    fn=batch(lambda f:1/(f-1.437))
    r=scan_window(fn,(1.,2.),frequency_unit="Hz",initial_step_hz=.2,refinement_levels=2)
    assert len(r["brackets_hz"])==1
    p=reference_polish(fn,r["brackets_hz"][0])
    assert p["status"]!=0 and p["frequency_hz"] is None
    nan=scan_window(batch(lambda f:math.nan if 1.4<=f<=1.6 else f-1.5),(1.,2.),frequency_unit="Hz",initial_step_hz=.1,refinement_levels=2)
    assert nan["brackets_hz"]==[] and any(x["status"]=="FAILED_SAMPLE_INTERVAL" for x in nan["intervals"])
    assert nan["coverage_status"]=="NUMERICALLY_UNRESOLVED"

def test_budget_and_wrong_unit():
    with pytest.raises(RootContractError,match="Hz"):scan_window(batch(lambda x:x),(1.,2.),frequency_unit="rad/s")
    with pytest.raises(RootContractError):scan_window(batch(lambda x:x),(1.,2.),frequency_unit="Hz",max_points=2049)
    with pytest.raises(RootContractError):scan_window(batch(lambda x:x),(2.,1.),frequency_unit="Hz")
    z=scan_window(batch(lambda x:x-1.25),(1.,2.),frequency_unit="Hz",initial_step_hz=.25,refinement_levels=3,max_points=6)
    assert z["budget_exhausted"] and z["unique_scan_points"]==5 and z["coverage_status"]=="NUMERICALLY_UNRESOLVED"
    assert reference_polish(batch(lambda x:x+1),(1.,2.))["frequency_hz"] is None

def test_sensitivity_simple_root():
    d=derivative_diagnostics(batch(lambda f:2*(f-1.5)),1.5,(1.,2.),steps=(.002,.01,.05))
    assert d["valid"] and d["slope_per_hz"]==pytest.approx(2.)
    for perturbation in (-1e-3,1e-6,1e-3):
        p=reference_polish(batch(lambda f:2*(f-1.5)+perturbation),(1.,2.),1e-10)
        assert p["frequency_hz"]-1.5==pytest.approx(-perturbation/d["slope_per_hz"],abs=1e-10)

def test_native_diagnostic_actual_bracket_and_failure(sharp_solver):
    s=sharp_solver
    p=sharp_polish(s,(1800.,1850.),"rapid")
    legacy=s._native_source_exact_root((1800.,1850.),conversion="rapid")
    assert p["status"]==0 and p["frequency_hz"]==legacy[0]
    assert p["determinant_evaluations"]>=2 and p["native_rhs_evaluations"]==legacy[2]
    assert p["last_bracket_hz"][0]<=p["frequency_hz"]<=p["last_bracket_hz"][1]
    assert p["last_bracket_hz"][1]-p["last_bracket_hz"][0]<=2e-5
    q=sharp_polish(s,(1800.,1801.),"rapid")
    assert q["status"]==3 and q["frequency_hz"] is None and q["trial_frequency_hz"] is not None
    assert q["determinant_evaluations"]==2
    assert q["native_rhs_evaluations"] is None

def test_native_actual_finite_window_and_scaling(sharp_solver):
    s=sharp_solver
    r=search_sharp_window(s,(1750.,1900.),conversion="rapid",frequency_unit="Hz",initial_step_hz=50.,refinement_levels=2,max_points=256)
    assert r["completeness"]=="NOT_CERTIFIED" and r["determinant_shots"]<=256
    c=r["candidates"][0]
    assert c["status"]=="LOCAL_ROOT_DIAGNOSTIC_ADMITTED" and c["frequency_hz"]>1800
    assert c["mode_identity"]=="NOT_EVALUATED_N07" and c["uncertainty_hz"]>=0
    for amp in ((2.,.5),(-2.,.5)):
        z=independent_join(s,c["frequency_hz"],"rapid",amplitudes=amp)
        assert abs(z["residual"])<=1e-5 and z["join"]<=1e-5
    for mf in (.35,.65):
        p=sharp_polish(s,(1800.,1850.),"rapid",match_fraction=mf)
        assert p["status"]==0 and abs(p["frequency_hz"]-c["frequency_hz"])<=.005
        z=independent_join(s,p["frequency_hz"],"rapid",match_fraction=mf)
        assert z["join"]<=1e-5

from compose_eos.root_conditioning import search_smooth_window
def test_smooth_native_window_and_diagnostic():
    from compose_eos.stellar_cowling_native import NativeCowlingDVODE
    e,_=load("smooth");b=solve_tov_contract(e,.54,surface_h=1e-4,native_samples=4097,rtol=1e-10,atol=1e-12)
    s=NativeCowlingDVODE(b,CowlingSettings(surface_h=1e-4,rtol=1e-9,atol=1e-12,max_step_h=.002),samples=4097)
    r=search_smooth_window(s,(2200.,2600.),frequency_unit="Hz",initial_step_hz=50.,refinement_levels=2,max_points=256)
    assert r["determinant_shots"]<=256 and r["completeness"]=="NOT_CERTIFIED"
    c=r["candidates"][0]
    assert c["status"]=="LOCAL_ROOT_DIAGNOSTIC_ADMITTED" and c["frequency_hz"]>2200.
    legacy=s.solve_mode((2200.,2600.),profile_points=360)
    assert abs(c["frequency_hz"]-legacy["frequency_hz"])<.005
    p=s.root_polish_diagnostics((2200.,2201.))
    assert p["frequency_hz"] is None and p["status"]==3 and p["determinant_evaluations"]==2

def test_low_frequency_transfer_is_unresolved_not_zero(sharp_solver):
    z=scan_window(sharp_batch(sharp_solver,"slow"),(.001,.002),frequency_unit="Hz",initial_step_hz=.0005,refinement_levels=0)
    assert all(x["status"]==-3 and x["determinant"] is None for x in z["samples"])
    assert z["coverage_status"]=="NUMERICALLY_UNRESOLVED" and not z["brackets_hz"]

def test_m3_amplitude_repolish_actual_native_shots():
    from compose_eos.root_conditioning import sharp_amplitude_repolish
    e,_=load("M3");bg=solve_tov_contract(e,NCS["M3"],surface_h=3e-8)
    solver=NativeSharpCowlingDVODE(bg,CowlingSettings(surface_h=3e-8,rtol=1e-9,atol=1e-12,max_step_h=.002),
                                  samples=4097,coefficient_backend="native_source_cs2")
    br=(3700.,3750.);p=sharp_polish(solver,br,"slow")
    assert p["status"]==0
    for amp in ((2.,.5),(-2.,.5)):
        q=sharp_amplitude_repolish(solver,br,"slow",amp)
        assert q["status"]=="LOCAL_ROOT_DIAGNOSTIC_ADMITTED"
        assert abs(q["frequency_hz"]-p["frequency_hz"])<=.005
        assert q["independent"]["join"]<=1e-5
        assert q["polish"]["determinant_evaluations"]>=2
