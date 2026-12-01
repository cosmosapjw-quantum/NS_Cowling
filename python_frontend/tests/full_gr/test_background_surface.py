"""G03 physical surface and phase-aware background tests."""
import pytest

def test_constant_density_vacuum_geometry():
    from compose_modes.background import BackgroundEOS
    from compose_modes.material import MaterialModel
    import math
    R=12.; C=.1
    e=3*C/(4*math.pi*R**2)
    from compose_modes.conventions import convert
    a=math.sqrt(1-2*C)
    pc=e*(1-a)/(3*a-1)
    model=MaterialModel.geometry_only(convert(e,"energy_density","geom_km^-2","MeV/fm^3"),convert(2*pc,"pressure","geom_km^-2","MeV/fm^3"))
    b=solve_background(BackgroundEOS.from_material(model),central_h=math.log1p(pc/e))
    assert b.radius_km==pytest.approx(R,rel=1e-6)
    assert b.mass_geom_km==pytest.approx(C*R,rel=1e-6)
    assert b.surface_map()["vacuum_matched"] is True

import math,json,hashlib,os
from pathlib import Path
import numpy as np
from compose_modes.background import (BackgroundEOS,BackgroundError,NativeKernel,solve_background as _solve_background,
    surface_reconstruction,rhs_h,FAC)
from compose_modes.material import MaterialModel
from compose_modes.conventions import convert
from test_material import source_bytes
ROOT=Path(__file__).resolve().parents[3]
_SOLVES=[]
def solve_background(*args,**kw):
    b=_solve_background(*args,**kw)
    _SOLVES.append(dict(nfev=b.nfev,radius=b.radius_km,mass=b.mass_geom_km,kind=b.eos.kind))
    return b

@pytest.fixture(scope="module",autouse=True)
def record_actual_test_work():
    yield
    dest=os.environ.get("G03_TEST_COUNTS")
    if dest:
        Path(dest).write_text(json.dumps(dict(successful_solves=len(_SOLVES),
             successful_rhs_evaluations=sum(x["nfev"] for x in _SOLVES),
             negative_budget_control_attempts_at_most=2,cases=_SOLVES),indent=2)+"\n")

def constant(C):
    R=12.;e=3*C/(4*math.pi*R**2);a=math.sqrt(1-2*C)
    pc=e*(1-a)/(3*a-1)
    m=MaterialModel.geometry_only(e/FAC,2*pc/FAC)
    return BackgroundEOS.from_material(m),math.log1p(pc/e),e

@pytest.fixture(scope="module")
def kernel():
    return NativeKernel(os.environ["G03_NATIVE_KERNEL"])

@pytest.mark.parametrize("C",[.10,.20,.36])
def test_exact_geometry_and_center(C,kernel):
    eos,hc,e=constant(C);b=solve_background(eos,central_h=hc,native_kernel=kernel)
    R=12.;M=C*R;a=math.sqrt(1-2*C)
    assert b.radius_km==pytest.approx(R,rel=1e-6)
    assert b.mass_geom_km==pytest.approx(M,rel=1e-6)
    for t in (0.,.00001,.01,.1,.5,.9,1.):
        # compare at returned coordinate, not a mismatched interpolation point
        z=b.state_at_radius(b.radius_km*t,side="interior" if t==1 else None)
        r=z.r_km;s=math.sqrt(1-2*C*(r/R)**2)
        assert z.m_geom_km==pytest.approx(4*math.pi*e*r**3/3,rel=1e-6,abs=1e-16)
        assert math.exp(z.Phi)==pytest.approx((3*a-s)/2,rel=1e-6)
        assert math.exp(-2*z.Lambda)==pytest.approx(s*s,rel=1e-6)
        assert z.pressure==pytest.approx(e*(s-a)/(3*a-s),rel=1e-6,abs=1e-11)
    z=b.state_at_radius(0.)
    assert z.m_geom_km==z.Lambda==z.dPhi_dr==z.dP_dr==0
    assert z.d2Phi_dr2>0 and z.chi_eq is None
    q=b.surface_map();assert q["vacuum_matched"] and q["interior"]["pressure"]==0
    assert max(abs(v) for v in q["residuals"].values())<2e-12

def poly(Q=0.,completion=True):
    m=MaterialModel.analytic(quartic_mev=Q)
    return BackgroundEOS.from_material(m,completion="declared_analytic_to_zero" if completion else None)
def test_polytrope_exact_surface_and_truncated(kernel):
    e=poly();h=e.enthalpy_at_density(.32)
    b=solve_background(e,central_h=h,native_kernel=kernel)
    s=b.surface_map()
    assert s["surface_type"]=="vanishing_density" and s["interior"]["epsilon"]==s["interior"]["pressure"]==0
    assert s["interior"]["chi_eq"]==0 and s["interior"]["de_dr"]<0
    assert s["exterior"]["de_dr"]==0
    assert b.state_at_radius(b.radius_km+1).Phi<0
    tr=solve_background(e,central_h=h,surface_policy="truncated",surface_h=.0001,native_kernel=kernel)
    assert tr.surface_map()["interior"]["pressure"]>0
    assert not tr.vacuum_matched and tr.surface_map()["exterior"] is None
    with pytest.raises(BackgroundError,match="SURFACE_MODEL_INCOMPLETE"):tr.state_at_radius(tr.radius_km+1)
    with pytest.raises(BackgroundError,match="INVALID_SURFACE"):kernel.surface(tr.radius_km,tr.mass_geom_km,tr.surface_map()["interior"]["pressure"],True)
    with pytest.raises(BackgroundError):b.state_at_radius(b.radius_km)

@pytest.mark.parametrize("hc,crossings",[(.07,0),(.15,1),(.35,2),(.2000001,2)])
def test_css_phase_maps(hc,crossings,kernel):
    e=BackgroundEOS.piecewise_css()
    b=solve_background(e,central_h=hc,native_kernel=kernel)
    j=b.interface_states();assert len(j)==crossings
    assert all(a["inner"]["r_km"]<c["inner"]["r_km"] for a,c in zip(j,j[1:]))
    for q in j:
        a,c=q["inner"],q["outer"]
        assert a["phase"]==c["phase"]+1 and q["density_jump"]>0
        assert a["dm_dr"]>c["dm_dr"] and a["dLambda_dr"]>c["dLambda_dr"]
        assert max(abs(v) for v in q["matching"].values())<2e-12
        assert abs(q["mu_jump"])<1e-9 and abs(q["normal_curvature_jump"])<1e-12
        r=a["r_km"]
        with pytest.raises(BackgroundError,match="INTERFACE_REQUIRED"):b.state_at_radius(r)
        assert b.state_at_radius(r,side="high").epsilon==a["epsilon"]
        assert b.state_at_radius(r,side="low").epsilon==c["epsilon"]
    s=b.surface_map();assert s["surface_type"]=="self_bound"
    assert s["interior"]["epsilon"]>0 and s["exterior"]["epsilon"]==0
    assert s["interior"]["dm_dr"]>0 and s["exterior"]["dm_dr"]==0
    assert max(abs(v) for v in s["residuals"].values())<2e-12
    if hc==.2000001:assert j[0]["inner"]["r_km"]>0
    rows=b.profile(17)
    assert len(rows)==crossings+1 and all(len(x)==17 for x in rows)

def test_missing_crust_and_invalid_controls():
    e=poly(completion=False);hc=e.enthalpy_at_density(.32)
    with pytest.raises(BackgroundError,match="SURFACE_MODEL_INCOMPLETE"):solve_background(e,central_h=hc)
    b=solve_background(e,central_h=hc,surface_policy="truncated",surface_h=e.h_min)
    assert not b.vacuum_matched and b.surface_map()["interior"]["pressure"]>0
    m=MaterialModel.analytic();raw=m.sampled_table_bytes(17)
    tab=MaterialModel.tabulated(raw,hashlib.sha256(raw).hexdigest())
    e=BackgroundEOS.from_material(tab)
    with pytest.raises(BackgroundError,match="SURFACE_MODEL_INCOMPLETE"):solve_background(e,central_h=e.enthalpy_at_density(.32))
    with pytest.raises(BackgroundError):BackgroundEOS.piecewise_css(transition_h=(.1,.1))
    with pytest.raises(BackgroundError):BackgroundEOS.piecewise_css(sound_speeds=(.3,.6,1.1))
    with pytest.raises(BackgroundError,match="zero-radius core"):solve_background(BackgroundEOS.piecewise_css(),central_h=.2)
    for h in (-1.,0.,float("nan"),3.):
        with pytest.raises(BackgroundError):solve_background(poly(),central_h=h)
    with pytest.raises(BackgroundError,match="RESOURCE_LIMIT"):solve_background(poly(),central_h=.2,max_evaluations=1)
    with pytest.raises(BackgroundError):solve_background(poly(),central_h=.2,surface_policy="vacuum",surface_h=1e-9)

@pytest.mark.parametrize("name,n",[("smooth",.54),("M2",.30385128926615257),("M3",.192510767556007)])
def test_actual_source_vacuum(name,n,kernel):
    m=MaterialModel.from_locked_representation(*source_bytes(name))
    e=BackgroundEOS.from_material(m)
    b=solve_background(e,central_density_fm3=n,native_kernel=kernel,rtol=3e-10,atol=1e-12)
    assert b.vacuum_matched and b.surface_map()["interior"]["pressure"]==0
    assert b.surface_map()["surface_type"]=="vanishing_density"
    assert b.mass_msun>0 and b.radius_km>0
    assert b.state_at_enthalpy(.5*b.central_h).chi_frozen is None
    assert len(b.crossings)==(0 if name=="smooth" else 1)
    assert max(abs(v) for v in b.surface_map()["residuals"].values())<2e-12

def test_native_rhs_and_surface_explicit_parity(kernel):
    for x,y in ((1e-6,1e-8),(12.,.02),(100.,.2)):
        assert kernel.rhs(x,y,1e-4,1e-3)==pytest.approx(rhs_h(x,y,1e-4,1e-3),rel=3e-15)
    with pytest.raises(BackgroundError):kernel.rhs(1.,.5,1e-4,1e-3)
    assert kernel.surface(10.,1.,0.,True)[-1]
    assert not kernel.surface(10.,1.,1e-6,False)[-1]

def test_surface_reconstruction_converges():
    b=solve_background(poly(),central_h=.2)
    errs=[surface_reconstruction(b,h,2) for h in (1e-3,5e-4,2.5e-4)]
    assert errs[-1]["radius_relative_error"]<errs[0]["radius_relative_error"]
    assert errs[-1]["mass_relative_error"]<errs[0]["mass_relative_error"]
    assert errs[-1]["radius_relative_error"]<surface_reconstruction(b,2.5e-4,1)["radius_relative_error"]

def test_table_completion_is_explicit_and_matched():
    m=MaterialModel.analytic();raw=m.sampled_table_bytes(17)
    t=MaterialModel.tabulated(raw,hashlib.sha256(raw).hexdigest())
    with pytest.raises((BackgroundError,ValueError)):BackgroundEOS.from_material(t,completion=MaterialModel.analytic(k_mev=90.))
    e=BackgroundEOS.from_material(t,completion=m)
    b=solve_background(e,central_density_fm3=.32,rtol=1e-9)
    assert b.vacuum_matched and b.surface_map()["interior"]["epsilon"]==0

def test_ordinary_locked_knots_do_not_force_every_restart(kernel):
    mat=MaterialModel.from_locked_representation(*source_bytes("M3"))
    e=BackgroundEOS.from_material(mat)
    b=solve_background(e,central_density_fm3=.192510767556007,native_kernel=kernel)
    assert len(b.segments)<20 and len(e.breaks)>100
    assert b.controls["source_knot_policy"]=="major_boundaries_and_adaptive_rhs"
    assert len(b.interface_states())==1

def test_background_eos_exact_jump_needs_explicit_phase():
    e=BackgroundEOS.piecewise_css()
    with pytest.raises(BackgroundError,match="INTERFACE_REQUIRED"):e.point(.1)
    a=e.point(.1,0);b=e.point(.1,1)
    assert a.pressure==b.pressure and b.epsilon>a.epsilon

def test_wrong_surface_side_and_center_side():
    b=solve_background(poly(),central_h=.15)
    with pytest.raises(BackgroundError):b.state_at_radius(0.,side="high")
    t=solve_background(poly(),central_h=.15,surface_policy="truncated",surface_h=1e-4)
    with pytest.raises(BackgroundError):t.state_at_radius(t.radius_km,side="low")
