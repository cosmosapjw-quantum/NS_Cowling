"""Independent thermodynamic and TOV checks for the isentropic SFHo star."""
import json
import math

import numpy as np
import pytest
from scipy.optimize import brentq

from compose_eos.artifact import digest
from compose_eos.rkte_lagrangian_star import MSKM, star
from compose_eos.rkte_multilepton import BaryonFit
from compose_modes.muon_star import _constrained, _inputs, prepare_npemu


@pytest.fixture(scope="module")
def model():
    beta,raw,_,_ = _inputs(129)
    return BaryonFit(beta,raw), *prepare_npemu(.55)


def test_source_identity_and_shells(model):
    _,bg,rows,meta = model
    assert meta["response_sha256"]==digest(rows)
    assert len(meta["inputs_sha256"])==3
    assert rows[0]["n"]==.22 and rows[0]["yprime"]==[0.,0.]
    assert rows[-1]["h"]==bg.h_c
    assert all(np.linalg.eigvalsh(r["H"])[0]>0 for r in rows)
    assert all(r["yprime"]==r["beta_slope"] for r in rows if r["n"]>=.25)
    assert np.all(np.diff([r["h"] for r in rows])>0)
    assert bg.mass_geom_km==pytest.approx(2.22388508,rel=1e-7)
    assert bg.radius_km==pytest.approx(11.8026755,rel=1e-7)
    json.dumps([rows,meta],allow_nan=False)


def test_pressure_radius_reference(model):
    # Original radial DOP853 with P^(1/4) as a dependent variable, to P=0.
    _,bg,_,_ = model
    ref = star(bg.eos.base,.55,lambda _: .08,nprofile=3,rtol=3e-10,max_step=.025)
    assert ref["R"]==pytest.approx(bg.radius_km,abs=3e-6)
    assert ref["M"]*MSKM==pytest.approx(bg.mass_geom_km,rel=1e-7)


def test_thermodynamic_inversion_and_sound_speed(model):
    eos = model[1].eos
    for n in (1e-8,1e-5,.001,.05,.084,.102,.157,.159,.178,.25,.42,.55,.92):
        state = eos.state_at_enthalpy(eos.enthalpy_at_density(n))
        assert state["n"]==pytest.approx(n,rel=1e-10,abs=0.)
        def reference(dx):
            N = n*math.exp(dx)
            E,P,*_ = eos.base.scalar(N,.08)
            return np.array([N*E,P])
        de,dp = reference(1e-6)-reference(-1e-6)
        np.testing.assert_allclose(reference(0),[state["epsilon"],state["p"]],rtol=1e-9)
        assert dp/de==pytest.approx(state["cs2_over_c2"],rel=1e-6,abs=0.)
    for h in (0.,-1.,np.nan,eos.knots[-1]*1.001):
        with pytest.raises(ValueError):
            eos.sound_speed2_grid([h])


@pytest.mark.parametrize("i",[0,8,12,36,-1])
def test_independent_entropy_constraint(model,i):
    # Re-solve the entropy condition at displaced compositions. This uses
    # neither the susceptibilities nor the local thermal correction formula.
    fit,_,rows,_ = model
    r = rows[i]
    n,T = r["n"],r["T"]
    y = np.array([r["Ye"],r["Ymu"]])
    def gradient(v):
        t = brentq(lambda t:fit.matter(n,t,*v)["s"]-.08,T-.25,T+.25,xtol=1e-12)
        q = fit.matter(n,t,*v)
        return np.array([q["mu_e"],q["mu_mu"]])
    h = 2.e-6
    H = np.array([(gradient(y+h*u)-gradient(y-h*u))/(2*h) for u in np.eye(2)]).T
    np.testing.assert_allclose(H,r["H"],rtol=1e-8)
    dx = 1e-4
    l,u = [fit.isentrope(n*math.exp(d),.08) for d in (-dx,dx)]
    slope = [(u[k]-l[k])/(2*dx) for k in ("Ye","Ymu")]
    np.testing.assert_allclose(slope,r["beta_slope"],atol=2e-9,rtol=0.)


def test_resample_and_reject_false_equilibrium(model):
    fit = model[0]
    _,rows,meta = prepare_npemu(.55,core_points=65,native_samples=2049,response_points=33)
    assert len(rows)==33 and meta["response_points"]==33
    r = rows[18]
    q = fit.isentrope(r["n"],.08)
    for key in ("T","Ye","Ymu"):
        assert q[key]==pytest.approx(r[key],abs=1e-8)
    q["Ymu"] += 1e-4
    with pytest.raises(ValueError,match="inconsistent"):
        _constrained(fit,q)


@pytest.mark.parametrize("arg",[dict(density_fm3=.18),dict(density_fm3=.99),
                                dict(density_fm3=.55,core_points=257),
                                dict(density_fm3=.55,response_points=16),
                                dict(density_fm3=.55,native_samples=True)])
def test_unsupported_model(arg):
    with pytest.raises(ValueError):
        prepare_npemu(**arg)
