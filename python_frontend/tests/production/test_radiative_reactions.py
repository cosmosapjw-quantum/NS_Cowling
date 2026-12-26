"""Independent checks of the implicit step and the local pole diagnostics."""
from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest

from compose_cowling._run_io import digest, read_json
from validation.reference import radiative_reactions as gr

ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT/"artifacts/production/continuation_20261226/same_star.json"
RECORD = ROOT/"docs/production/radiative_reactions_20261226.json"


def test_implicit_stage_order_and_reverse_step():
    # For constant generators the two-stage rule has the [2/2] Pade matrix.
    m = np.array([[.1, .25j, 0, 0], [.2, .1, 1, 0], [0, 0, -.3, .2], [0, .3, 0, .4]])
    p = np.eye(4)+m@m/12
    step,back = gr._transfer(np.array([[m,m],[-m,-m]]))
    np.testing.assert_allclose(step,np.linalg.solve(p-.5*m,p+.5*m),atol=1e-14)
    np.testing.assert_allclose(step@back,np.eye(4),atol=1e-14)
    a = np.diag([0.,1.,2.,3.])
    # A linear generator with commuting coefficients, integrated to order 4.
    def error(h):
        m = np.asarray([h*(np.eye(4)+h*c*a) for c in gr._C])
        step, = gr._transfer(m[None])
        return np.linalg.norm(step-np.diag(np.exp(h+h*h*np.diag(a)/2)))
    assert 25 < error(.01)/error(.005) < 40


def test_coupled_pole_record():
    r = read_json(RECORD)
    base = read_json(BASE)["results"]["frozen_composition"]
    assert digest(BASE)==r["reference_sha256"] and digest(gr.__file__)==r["script_sha256"]
    assert r["status"]=="LOCAL_REACTIVE_POLES_CHECKED"
    for label in ("g1","g2"):
        m = gr.assess(r["levels"],base,label)
        assert m==r["modes"][label] and m["imag_rad_s"]<0
        assert m["real_shift"]==m["frozen_damping"]=="UNRESOLVED"
        assert all(q["rate_model"]["kbt_infinity_mev"]==.5 for q in r["levels"])


@pytest.mark.parametrize(("stage","field","value"),[
    (2,"stage_bound",1.),(1,"omega_imag_rad_s",0.),(2,"moment_spread_hz",.002),
    (0,"frequency_hz",99.),(0,"omega_imag_rad_s",-1.e-5),(2,"count",0)])
def test_reject_contamination(stage,field,value):
    original = read_json(RECORD)
    levels = deepcopy(original["levels"])
    levels[1]["branches"]["g1"][stage][field] = value
    with pytest.raises(ArithmeticError):
        gr.assess(levels,read_json(BASE)["results"]["frozen_composition"],"g1")
