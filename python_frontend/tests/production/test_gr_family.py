"""Numerical and adversarial checks on the three-star inverse experiment."""
from copy import deepcopy
from types import SimpleNamespace

import numpy as np
import pytest

from compose_cowling._run_io import digest, read_json
from validation.reference import audit_shared_law as audit, check_shared_constraints as controls
from validation.reference import gr_family as g, shared_law as lp
from validation.reference.kernel_experiment import DOC

DATA = DOC/"gr_family_20261229"


@pytest.mark.parametrize("which", [0, 1])
def test_same_relative_limit_for_both_observables(which):
    logs = np.zeros((2, 5))
    logs[:, 4] = [-.03, .04]
    logs[which, 3] = np.log1p(.9999e-6)
    assert g.tol.lower_agreement(*logs, g.LIMIT)
    logs[which, 3] = np.log1p(1.01e-6)
    assert not g.tol.lower_agreement(*logs, g.LIMIT)
    # e^x-1 > x for nonzero x. A positive log exactly at the limit fails.
    logs[which, 3] = 1e-6
    assert not g.tol.lower_agreement(*logs, g.LIMIT)
    logs[which, 3] = np.nan
    with pytest.raises(ArithmeticError):
        g.tol.lower_agreement(*logs, g.LIMIT)


def test_endpoint_runner_rejects_decay_leakage():
    data = read_json(g.PARENT/"endpoint.json")
    trial = data["levels"][0]["trials"]["design"]
    w, = [q for q in data["linear"]["rows"]["16"]["curve"] if q["limit"] == g.LIMIT]
    minus, plus = [trial[k]["rows"] for k in g.SIGNS]
    ref = np.asarray([g.validate(minus[k], "A", k, 1.) for k in g.LABELS])
    g.tol.endpoint(trial, ref, w)
    plus["g2"]["omega_imag_rad_s"] = minus["g2"]["omega_imag_rad_s"]*(1+1.01e-6)
    with pytest.raises(ArithmeticError, match="finite endpoint mismatch"):
        g.tol.endpoint(trial, ref, w)


@pytest.mark.parametrize("nc,active", [(.55, 16), (.5, 14), (.525, 15)])
def test_fixed_physical_coordinate(nc, active):
    points = np.linspace(.16, nc, 1025)
    phi = g.tangent.basis(points, 16)
    assert np.all(phi[:, :active].max(axis=0) > 0)
    assert not phi[:, active:].any()
    assert np.allclose(g.tangent.basis(points[:42], 16), phi[:42])
    assert np.max(abs(phi@g.old_law())) <= 1.


def test_shared_geometry_has_independent_stage_rates_and_caches():
    grid = SimpleNamespace(size=3, beta=np.ones((1, 4)), parent=np.array([[0, 0, 1, 1]]))
    disk = SimpleNamespace(left=grid, right=grid, beta=np.ones(4), cache={1: 42}, k0=5)
    x = g.shifted(disk, np.array([1.03, .99, 1.02]))
    assert x.cache == {} and disk.cache == {1: 42} and x.k0 is None
    assert np.array_equal(x.right.beta, [[1.03, 1.03, .99, .99]])
    assert np.all(x.beta == 1.02)
    x.left.beta[0, 0] = 0.
    assert x.right.beta[0, 0] == 1.03 and grid.beta[0, 0] == 1.


def test_known_worst_star_and_dual_tampering():
    # u1+u2=0, |u1|<=1/2, worst of u1 and 2u1.
    blocks = (np.array([[1., 1.]]), np.array([[1., 0.]]), np.array([[1., 0.], [2., 0.]]))
    w = lp.solve(blocks, .5)
    assert w["lower"] == pytest.approx(.5)
    assert w["upper"] == pytest.approx(.5)
    for patch in (dict(alpha=[-1., 2.]), dict(z=[.1]), dict(u=[1., -1.]),
                  dict(upper=.6), dict(limit=.6)):
        with pytest.raises(ArithmeticError):
            lp.verify(blocks, .5, dict(w, **patch))


def test_zero_support_is_checked_per_star():
    b = read_json(DATA/"B_fine.json")["projection"]
    lp.system([(b, b)])
    b["decay"][0][-1] = 1e-10
    with pytest.raises(ArithmeticError, match="invalid shell"):
        lp.system([(b, b)])


def test_mode_and_repeat_tampering():
    r = read_json(DATA/"B_fine.json")
    m = r["modes"]["g5"]
    audit.check_mode("B", "g5", m)
    m["frozen"]["kinetic_overlap"]["g2"] = .8
    with pytest.raises(ArithmeticError, match="overlap"):
        audit.check_mode("B", "g5", m)
    sides = read_json(DATA/"A_ray.json")["trial"]["sides"]
    assert g.compare(sides, "A", repeat=True)["agrees"]
    sides["plus"]["rows"]["g4"]["repeat"]["hz"][1] += 1e-5
    with pytest.raises(ArithmeticError, match="repeat"):
        g.compare(sides, "A", repeat=True)


def test_mixed_sign_sectors_and_constraints():
    doc = read_json(DATA/"variants.json")
    cases = doc["results"]["ABC"]
    assert {k for k in cases if k.startswith("+")} == {"+++", "++-", "+-+", "+--"}
    controls.analyze(DATA, "ABC", cases)
    broken = deepcopy(cases)
    broken["+--"]["reserve"]["alpha"] = [0.]*6
    with pytest.raises(ArithmeticError, match="weights"):
        controls.analyze(DATA, "ABC", broken)


def test_recorded_scope_and_three_star_replay():
    report = read_json(DATA/"audit.json")
    assert report["inputs"] == audit.identity(DATA)
    assert report["completeness"] == "NOT_CERTIFIED"
    assert report["contour_poles"] == 110
    for key in g.STARS:
        for mesh in g.MESH:
            r = report["results"][key][mesh]
            assert r["original"]["agrees"] == (key == "A")
            assert r["AB"]["agrees"] == (key != "C")
            assert r["ABC"]["agrees"]
            assert abs(r["ABC"]["budget"]) < g.LIMIT
            assert r["ABC"]["g5"] > 1e-4
            replay = read_json(DATA/f"shared_{key}_{mesh}.json")
            for name, trial in replay["trials"].items():
                assert trial["comparison"] == g.compare(trial["sides"], key)
                if mesh == "ray":
                    assert trial["repeat"] == g.compare(trial["sides"], key, repeat=True)
    assert digest(g.PARENT/"endpoint.json") == read_json(DATA/"A_design.json")["inputs"]["endpoint.json"]
