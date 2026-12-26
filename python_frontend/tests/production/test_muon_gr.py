"""Point response, implicit step, and adversarial checks for npe-muon GR."""
import math

import numpy as np
import pytest

from compose_modes import same_star as ss
from validation.reference.check_muon_gr import _level, _prepare, assess
from validation.reference.radiative_reactions import _MaterialGrid


def test_inverse_weights_and_stage_rates():
    p = [[0.,0.,0.,0.,0.],[1.,2.,6.,3.,7.]]
    b,w = _MaterialGrid._spectrum(p,np.array([0.,.5,1.]),np.array([1.,.8,.6]))
    np.testing.assert_allclose(w,[[0,0],[.25,.75],[.25,.75]])
    np.testing.assert_allclose(b,[[0,0],[1.2,2.8],[1.8,4.2]])
    center,weights = _MaterialGrid._spectrum(p,1.,.6)
    np.testing.assert_array_equal(center,b[2])
    np.testing.assert_array_equal(weights,w[2])
    with pytest.raises(ArithmeticError):
        _MaterialGrid._spectrum([[0.,1.,-1.,1.,2.],[1.,1.,2.,3.,4.]],.5,.6)


def test_degenerate_poles_are_a_scalar_in_the_step_and_bound():
    grid = object.__new__(_MaterialGrid)
    grid.frozen = np.zeros((3,1,2,4,4))
    grid.change = np.zeros_like(grid.frozen)
    grid.frozen[0] = .002*np.eye(4)
    grid.change[0] = .003*np.eye(4)
    grid.fraction = .5
    grid.beta = np.array([[2.,1.]])
    grid.weights = None
    step = grid.advance(np.eye(4),.5-.003j)
    indicator = grid.stage_bound(.5,.01)
    grid.beta = np.repeat(grid.beta[...,None],2,axis=-1)
    grid.weights = np.array([[[.1,.9],[.7,.3]]])
    np.testing.assert_allclose(grid.advance(np.eye(4),.5-.003j),step,rtol=2e-15)
    assert grid.stage_bound(.5,.01)==pytest.approx(indicator,rel=2e-15)
    with pytest.raises(ArithmeticError,match="axis"):
        grid.stage_bound(.5,.5)


def test_actual_two_channel_disk():
    bg,gap,table,meta = _prepare(257)
    data,_ = _level(bg,gap,table,meta,0)
    assert data["branches"]["g1"][-1]["frequency_hz"]==pytest.approx(64.65087,abs=.001)
    assert data["branches"]["g2"][-1]["omega_imag_rad_s"]==pytest.approx(-.963606,abs=.0001)


def test_failure_holds_entire_comparison():
    anchor = dict(count=1,kinetic_overlap=dict(g1=.999,g2=.01),frequency_hz=64.65,
                  outgoing_mismatch=1e-12,svd_relative=1e-13)
    ref = dict(poles=dict(g1=anchor))
    levels = []
    for j in (0,1,2,2):
        samples = [dict(fraction=f,frequency_hz=64.65,omega_imag_rad_s=-.5*f,
                        disk_center_hz=64.65,radius_hz=1.,count=1,stage_bound=.12,
                        outgoing_mismatch=1e-9,svd_relative=1e-12,moment_rank_ratio=1e-10,
                        moment_spread_hz=1e-10,correction_hz=1e-11,roundoff_indicator_hz=1e-12)
                   for f in (0.,.5,1.)]
        levels.append(dict(controls=dict(ss._CONTROLS[j],chart="V"),branches=dict(g1=samples)))
    assert math.isclose(assess(levels,ref,"g1")["amplitude_time_s"],2.)
    levels[3]["branches"]["g1"][1]["stage_bound"] = 1.
    with pytest.raises(ArithmeticError,match="pole diagnostic"):
        assess(levels,ref,"g1")
