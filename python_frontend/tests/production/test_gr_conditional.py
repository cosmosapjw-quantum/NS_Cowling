"""Adjoint, optimization and adversarial replay checks for the joined GR study."""
from copy import deepcopy

import numpy as np
import pytest

from compose_cowling._run_io import digest, read_json
from validation.reference import audit_gr_conditional as audit, conditional_decay as lp
from validation.reference import check_gr_tangent as tangent, gr_adjoint as adj
from validation.reference import check_gr_tolerance as tol
from validation.reference.kernel_experiment import DOC, bumps

DATA = DOC/"gr_conditional_20261228"


def test_ordered_complex_pullback_against_independent_transfer():
    rng = np.random.default_rng(31415)

    def draw(*shape):
        return rng.normal(size=shape)+1j*rng.normal(size=shape)
    m = .08*draw(5, 2, 4, 4)
    dm, v, u = draw(*m.shape), draw(4), draw(4)
    local, entrance = adj.transfer_pullback(m, dm, v, u)

    def forward(matrices):
        state = v
        for t in adj.gr.gr._transfer(matrices):
            state = t@state
        return u@state

    assert entrance@v == pytest.approx(forward(m), abs=1e-12)
    for index in np.ndindex(local.shape):
        diff = np.zeros_like(dm)
        diff[index] = 1e-6*dm[index]
        numeric = (forward(m+diff)-forward(m-diff))/2e-6
        assert abs(local[index]-numeric) < 2e-8


def test_parent_pullback_with_inactive_and_nonuniform_knots():
    a = np.array([[0., 0., 0., 0., 0.], [.3, 1., 1., 2., 7.],
                  [.6, 3., 2., 9., 12.], [1., .5, 0., 1., 0.]])
    h = np.array([[.01, .11], [.35, .58], [.6, .9]])
    grid = object.__new__(adj.ParentGrid)
    grid.fraction = 1.
    grid.beta, grid.weights = grid._spectrum(a, h, .7)
    rng = np.random.default_rng(14)
    grid.frozen, grid.change = rng.normal(size=(2, 3, 3, 2, 4, 4))*.01
    v = np.array([1., -2j, .5, 1j])
    u = np.array([0., 2j, 1., .5])
    w = 1.3-.1j
    gradient, _ = grid.pullback(w, v, u)
    assert gradient[0] == 0.
    for i in range(4):
        def value(s):
            t = a.copy()
            t[i, 3:] *= np.exp(s)
            grid.beta, grid.weights = adj.gr.JoinedGrid._spectrum(t, h, .7)
            return u@grid.advance(v, w)
        assert abs(gradient[i]-(value(1e-5)-value(-1e-5))/2e-5) < 2e-9
    grid.fraction = .5
    with pytest.raises(ArithmeticError):
        grid.pullback(w, v, u)


def test_basis_amplitude_and_existing_shapes():
    n = np.linspace(.08, .55, 5051)
    assert np.array_equal(tangent.basis(n, 8), bumps(n))
    for count in tangent.SHELLS:
        b = tangent.basis(n, count)
        assert (b[n <= .16] == 0).all()
        assert np.max(np.sum(b, axis=1)) <= 1
        assert (np.count_nonzero(b, axis=1) <= 1).all()


def test_conditional_bound_and_infeasible_witness():
    # With a fixed sum the target (1, -1) attains exactly two.
    rows = dict(budget=[1., 1.], frequency=[[1., 1.]]*5,
                decay=[[1., 1.]]*4+[[1., -1.]])
    w = lp.bound(rows)
    assert w["maximum"] == pytest.approx(2.)
    assert w["upper"] == pytest.approx(2.)
    with pytest.raises(ArithmeticError, match="infeasible"):
        lp.verify(rows, dict(w, u=[1., 1.]))
    with pytest.raises(ArithmeticError, match="dual"):
        lp.verify(rows, dict(w, upper=2.01))
    rows["frequency"][3] = [0., 1.]
    assert lp.bound(rows)["upper"] < 1e-10
    rows["budget"][0] = 0.
    with pytest.raises(ArithmeticError):
        lp.bound(rows)


@pytest.mark.parametrize("field", ["order", "stage", "branch", "count", "sign"])
def test_reject_misidentified_or_unresolved_pole(field):
    m = read_json(DATA/"high.json")["levels"][2]["modes"]["g5"]
    if field == "order":
        m["seed"]["signed_order"] = -4
    elif field == "stage":
        m["plus"][1]["stage_bound"] = 1.
    elif field == "branch":
        m["frozen"]["kinetic_overlap"]["g4"] = .8
    elif field == "count":
        m["minus"][0]["count"] = 2
    else:
        m["baseline"][2]["omega_imag_rad_s"] *= -1
    with pytest.raises(ArithmeticError):
        audit.identified(m, "g5")


def test_archive_controls_and_fixed_design():
    a = read_json(DATA/"audit.json")
    assert a["script"] == digest(audit.__file__)
    assert a["files"] == {f: digest(DATA/f) for f in audit.FILES}
    assert a["frozen_damping"] == "UNRESOLVED" and a["completeness"] == "NOT_CERTIFIED"
    signed = read_json(DATA/"high.json")
    for k in ("g4", "g5"):
        assert audit.check_transfer(signed["levels"], k) == a["transfer"][k]
    jets = read_json(DATA/"tangent.json")["levels"]
    reg = read_json(DATA/"pairs.json")
    check = read_json(DATA/"refinement.json")
    audit.check_design(jets[0]["projections"], reg["certificates"])
    assert check["witness"] == reg["certificates"]["16"]["full"]
    rank = audit.resolution(check["coarse"], jets)
    assert not rank["12"]["separated"] and rank["16"]["separated"]
    bad = deepcopy(reg["certificates"])
    bad["16"]["full"]["dual"][0] += .1
    with pytest.raises(ArithmeticError, match="dual"):
        audit.check_design(jets[0]["projections"], bad)


def test_reject_falsified_profile():
    jet = read_json(DATA/"tangent.json")["levels"][0]
    reg = read_json(DATA/"pairs.json")
    trial = reg["levels"][0]["trials"]["design"]
    signed = read_json(DATA/"high.json")["levels"][2]
    branches = read_json(audit.high.PRIOR)["levels"][2]["branches"]
    branches.update({k: m["baseline"] for k, m in signed["modes"].items()})
    ref = np.array([audit.pole(branches[k][-1], k, 1.) for k in audit.high.LABELS])
    _, table, meta, _ = audit.load_star("fine")
    args = ("design", jet, reg["certificates"]["12"]["full"]["u"],
            np.r_[0., meta["density_grid_fm3"]], np.asarray(table), ref)
    audit.check_trial(trial, *args)
    trial["minus"]["profile_sha256"] = trial["plus"]["profile_sha256"]
    with pytest.raises(ArithmeticError, match="profile"):
        audit.check_trial(trial, *args)


def test_reject_incomplete_or_displaced_repeats():
    data = read_json(DATA/"moments.json")
    studies = {}
    for name in ("pairs.json", "refinement.json"):
        doc = read_json(DATA/name)
        studies[str(doc["selected_shells"])] = {l["index"]: l["trials"] for l in doc["levels"]}
    assert audit.check_moments(data, studies)["poles"] == 36
    with pytest.raises(ArithmeticError, match="coverage"):
        audit.check_moments(dict(data, checks=data["checks"][:1]*6), studies)
    data["checks"][0]["plus"]["g5"]["hz"][1] += 1e-5
    with pytest.raises(ArithmeticError, match="32-node"):
        audit.check_moments(data, studies)


def test_relaxed_dual_and_exact_endpoints():
    stored = read_json(DATA/"endpoint.json")
    records = stored["linear"]
    # Historical producer, before the matched relative-tolerance check.
    assert records["inputs"]["check_gr_tolerance.py"] == (
        "57a7e186d1b6f49b522e6f98cdc53935d3c1ad667e221ac34c26f4116f0e25ae")
    assert digest(DATA/"endpoint.json") == (
        "5c64ba0b29363ad49650e4bdcad71c0397f5b12d88d002489eff5983776085e5")
    assert records["status"] == "LINEARIZED_ONLY"
    assert stored["inputs"] == audit.extra.identity(DATA)
    p = read_json(DATA/"tangent.json")["levels"][0]["projections"]
    for count, row in records["rows"].items():
        values = [row["exact"]]
        for limit, w in zip(tol.LIMITS, row["curve"], strict=True):
            assert limit == w["limit"]
            tol.verify(p[count], limit, w)
            values.append(w["split"])
        assert min(np.diff(values)) > -1e-9
        assert abs(values[-1]-row["decay_only"]) < 1e-9
    first = records["rows"]["16"]["curve"][0]
    with pytest.raises(ArithmeticError):
        tol.verify(p["16"], first["limit"], dict(first, frequency=[0.]*4))


def test_relaxed_finite_pair_identity():
    doc = read_json(DATA/"endpoint.json")
    assert doc["selected_shells"] == 16 and doc["limit"] == 1e-6
    w = next(x for x in doc["linear"]["rows"]["16"]["curve"] if x["limit"] == doc["limit"])
    assert [r["index"] for r in doc["levels"]] == [2, 3]
    for row in doc["levels"]:
        i = row["index"]
        trial = row["trials"]["design"]
        _, table, meta, _ = audit.load_star(audit.high.CASES[i][0])
        dx = tol.EPS*(tangent.basis(np.r_[0., meta["density_grid_fm3"]], 16)@w["u"])
        for side, sign in zip(audit.SIGNS, (-1., 1.), strict=True):
            profile = audit.high.scaled(np.asarray(table), 1+sign*dx)
            assert audit.digest_obj(profile) == trial[side]["profile_sha256"]
        branches = read_json(audit.high.PRIOR)["levels"][i]["branches"]
        modes = read_json(DATA/"high.json")["levels"][i]["modes"]
        branches.update({k: m["baseline"] for k, m in modes.items()})
        ref = np.array([audit.pole(branches[k][-1], k, 1.) for k in audit.high.LABELS])
        assert tol.endpoint(trial, ref, w) == row["comparison"]
        values = row["comparison"]
        assert max(abs(z) for key in ("log_frequency", "log_decay")
                   for z in values[key][:4]) < doc["limit"]
        assert .020 < np.expm1(values["log_decay"][4]) < .021
        budget = read_json(DATA/"tangent.json")["levels"]
        p = next(r for r in budget if r["index"] == i)["projections"]["16"]["budget"]
        assert abs(2*tol.EPS*np.dot(p, w["u"])) < (1e-13 if i == 2 else 1e-6)
