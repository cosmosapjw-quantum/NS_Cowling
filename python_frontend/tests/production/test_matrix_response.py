"""Matrix thermodynamics, rank-deficient kinetics and a real scalar replay."""
import math

import numpy as np
import pytest

from compose_modes import continue_matrix, continue_reactive, inverse_poles, prepare_sfho, recover_scalar
from compose_modes.matrix_response import inverse_change


H = np.array([[2.,.75],[.75,1.5]])
L = np.array([[8.,-2.],[-2.,2.]])
D = np.array([.2,-.3])


def test_direct_complex_solve_and_basis_change():
    assert not np.allclose(H@L,L@H)
    ce,mu = .2,1.7
    a,b = inverse_poles(ce,mu,H,D,L)
    assert np.all(a>0) and np.all(b>0)
    assert not np.allclose(b,np.sort(np.linalg.eigvals(L@H)))
    for T in (np.array([[1.,1.],[0.,1.]]),np.array([[0.,3.],[-.7,0.]])):
        t = np.linalg.inv(T)
        w,k = inverse_poles(ce,mu,t.T@H@t,T@D,T@L@T.T)
        np.testing.assert_allclose(a,w,rtol=1e-13)
        np.testing.assert_allclose(b,k,rtol=1e-13)
    for f in (1e-8,.2,4.,200.,4-.7j):
        s = -1j*math.tau*f/.68
        G = L@H
        y = np.linalg.solve(s*np.eye(2)+G,G@D)
        inv = 1/(ce+D@H@(D-y)/mu)
        actual = 1/ce-a.sum()+inverse_change(f,a,b,.68)
        assert actual==pytest.approx(inv,abs=5e-14)
        assert actual.imag>0


def test_turning_off_a_channel_can_leave_frozen_buoyancy():
    # With d_mu nonzero the direction orthogonal to the sole reaction
    # remains frozen. It has weight even as the remaining rate diverges.
    weights,b = inverse_poles(.2,1.7,H,D,np.diag([2.,0.]))
    assert b[0]==0. and b[1]>0 and min(weights)>0
    schur = H[1,1]-H[0,1]**2/H[0,0]
    assert weights[0]==pytest.approx(1/.2-1/(.2+schur*D[1]**2/1.7),abs=1e-14)
    assert inverse_change(1.e-9,weights,b).real==pytest.approx(weights[1])
    # A pure interlepton conversion preserves total charge fraction.
    exchange = np.array([[1.,-1.],[-1.,1.]])
    weights,b = inverse_poles(.2,1.7,H,D,exchange)
    assert b[0]==0. and weights[0]>0
    w,k = inverse_poles(.2,1.7,H,D,np.zeros((2,2)))
    assert inverse_change(7.,w,k)==0.


def test_exact_active_subspace_and_invisible_spectator():
    ce,mu,h,r,d = .23,1000.,435.,10.,.041
    cf = ce+h*d*d/mu
    for other in (0.,.01,1.,1e4):
        weights,b = inverse_poles(ce,mu,np.diag([h,599.]),[d,0.],np.diag([r/h,other]))
        active = int(np.argmax(weights))
        assert weights[1-active]==0.
        assert b[active]==pytest.approx(r*ce/cf,rel=2e-15)
        assert weights[active]==pytest.approx(h*d*d/(mu*ce*cf),rel=2e-15)
    w,k = inverse_poles(.2,1.,H,[0.,0.],L)
    assert np.all(w==0.) and inverse_change(1.,w,k)==0.


@pytest.mark.parametrize("bad",[
    (.2,1.,[[2,1],[.5,1]],D,L),(.2,1.,[[1.,1.],[1.,1.]],D,L),
    (.2,1.,H,D,[[0.,1.],[1.,0.]]),(.2,1.,H,D,[[1.,0.],[1.,1.]]),
    (.2,1.,H,D,[[-1e-17,0.],[0.,1.]]),(.2,0.,H,D,L),(.2,1.,H,[np.inf,.1],L),
    (.9,1.,H,[1.,3.],L),(.2,1.,H,[True,.1],L),(.2,1.,H,[.1],L)])
def test_material_contract_rejects_invalid_inputs(bad):
    with pytest.raises(ValueError):
        inverse_poles(*bad)


def test_solver_reduction_and_no_scalar_fallback(monkeypatch):
    from compose_modes import reactive
    bg,gap,_ = prepare_sfho(.55)
    args = dict(inverse_gap=gap,rate_s_inv=100.,steps=1)
    a = continue_reactive(bg,[95.,110.],**args)
    def forbidden(*args):
        pytest.fail("matrix code silently used the scalar constitutive law")
    monkeypatch.setattr(reactive,"_inverse_change",forbidden)
    b = recover_scalar(bg,[95.,110.],**args)
    assert a["status"]==b["status"]=="LOCAL_REACTION_PATH_CHECKED"
    assert a["seed_window"]==b["seed_window"]
    for key in ("real_hz","imag_hz"):
        assert abs(a["modes"][0][key]-b["modes"][0][key])<1e-10
    assert b["response"]["model"]=="constrained_scalar_embedding"
    for row in ([1.,1.,2.,1.],[1.,-1.,0.,1.],[1.,1.,0.,np.inf]):
        with pytest.raises(ValueError):
            continue_matrix(bg,[95.,110.],profile=[[0.,0.,0.,0.,0.],[1.,*row]])
