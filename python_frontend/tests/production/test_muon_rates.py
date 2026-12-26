"""Composition, phase-space and dimensional checks of the SFHo mobility."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

from compose_eos.artifact import digest
from compose_eos.rkte_lagrangian_star import ME, HC
from compose_eos.rkte_multilepton import MMU
from compose_eos.rkte_nc_transport import mu_spectrum
from compose_eos.rkte_spectral_urca import phase_density
from compose_eos.rkte_urca_shell import MREF
from compose_modes.beta_rates import sfho_modified_urca
from compose_modes.frozen_eos import prepare_sfho
from compose_modes.muon_rates import _effective_masses, _slope, npemu_mobility

_CAMPAIGNS = Path(__file__).resolve().parents[3]/"campaigns"


@pytest.fixture(scope="module")
def rows():
    path = _CAMPAIGNS/"RKTE_INTERNAL13_20261201/data/npemu_129_core.json"
    return [r for r in json.loads(path.read_bytes()) if .22 <= r["n"] <= .55]


def test_effective_mass_at_source_proton_fractions():
    source = _CAMPAIGNS/"RKTE_INTERNAL06_20261130/data/SFHo_core_slice.json"
    raw = source.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == (
        "bbfae7fc877199b5189b7ac8f62a977ef7867b367ed4cc5e061fb4d6928c7a5f")
    r = np.array([q for q in json.loads(raw)["rows"]
                  if q[0] == 1. and .03 <= q[2] <= .13 and q[1] == .33113112])
    assert len(r) == 11
    m = _effective_masses(r[:,1],r[:,2])
    np.testing.assert_allclose(m,r[:,9:11]*[939.56535,938.27201],rtol=3e-5,atol=0.)


def test_charge_order_and_velocity_ratio(rows):
    L,meta = npemu_mobility(rows)
    assert L.shape == (66,2,2)
    assert meta["mobility_sha256"] == digest(L.tolist())
    assert meta["frame"] == "proper_time" and meta["basis"] == ["Ye","Ymu"]
    assert min(meta["min_direct_deficit_mev"]) > 72.
    assert 0 < meta["max_kbt_over_kinetic"] < .06
    assert np.all(np.linalg.eigvalsh(L)>0)
    assert np.all(L[:,0,1]==0.) and np.all(L[:,1,0]==0.)
    # Below both direct thresholds the only channel-dependent factor in
    # the inherited neutron-spectator prefactor is the lepton speed.
    n,ye,ym = np.array([[q[k] for k in ("n","Ye","Ymu")] for q in rows]).T
    p = HC*np.cbrt(3*np.pi**2*n[:,None]*np.column_stack((ye,ym)))
    v = p/np.hypot(p,[ME,MMU])
    np.testing.assert_allclose(L[:,1,1]/L[:,0,0],v[:,1]/v[:,0],rtol=2e-15,atol=0.)
    json.dumps(meta,allow_nan=False)


def test_velocity_held_fixed_temperature_scaling(rows):
    q = rows[0]
    L,_ = npemu_mobility([q,dict(q,T=.5*q["T"]),dict(q,T=0.)])
    np.testing.assert_array_equal(L[0],L[1]*64)
    assert not L[2].any()


def test_both_spectral_derivatives(rows):
    assert MREF == pytest.approx(367*np.pi**6/1512,rel=2e-15)
    sample = [rows[0],rows[len(rows)//2],rows[-1]]
    L,_ = npemu_mobility(sample)
    for i,q in enumerate(sample):
        n,t,ye,ym = (q[k] for k in ("n","T","Ye","Ymu"))
        masses = _effective_masses(np.array([n]),np.array([ye+ym]))[0]
        da = t*1.e-4
        for j,(yl,ml) in enumerate(((ye,ME),(ym,MMU))):
            def integrand(energy):
                def branch(sign):
                    return mu_spectrum(n,t,ye+ym,yl,masses,ml,da,energy,sign,proton=False)[0]
                return (branch(1)-branch(-1))*phase_density(energy)/(n*da)

            net = quad(integrand,0.,80*t,epsabs=0.,epsrel=1.e-9)[0]
            assert L[i,j,j] == pytest.approx(net,rel=1.e-8,abs=0.)


def test_scalar_reduction_at_common_thermodynamic_state():
    # Use the old n,p,e equilibrium, rate, and proper temperature. Merely
    # deleting the muon row on a different isentrope changes the test.
    bg,_,_ = prepare_sfho(.55)
    n = .33113112
    h = bg.eos.enthalpy_at_density(n)
    t = .5*np.exp(-(.5*np.log1p(-2*bg.mass_geom_km/bg.radius_km)+bg.surface_h-h))
    y = float(bg.eos.base.Y(np.log(n)))
    H = bg.eos.base.props(np.array([n]))[7][0]
    m = _effective_masses(np.array([n]),np.array([y]))[0]
    expected = dict(sfho_modified_urca(bg,kbt_infinity_mev=.5)[0])[h]
    assert _slope(n,t,y,y,m,ME)*H == pytest.approx(expected,rel=4e-15,abs=0.)


@pytest.mark.parametrize("changes",[
    dict(n=.15),dict(n=.6),dict(T=-1.),dict(T=True),dict(T=4.95),dict(T=1.e-90),
    dict(Ye=np.nan),dict(Ymu=0.),dict(Ymu=.12),dict(Ye=.126,Ymu=.003),
])
def test_outside_domain(rows,changes):
    with pytest.raises(ValueError):
        npemu_mobility([dict(rows[0],**changes)])


@pytest.mark.parametrize("bad",[[],[{"n":.3}],None])
def test_malformed(bad):
    with pytest.raises(ValueError):
        npemu_mobility(bad)
