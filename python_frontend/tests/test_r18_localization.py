"""R18 provenance, missing-data semantics and numerical counterexamples."""
import csv
from collections import Counter
from decimal import Decimal
from hashlib import sha256
import json

import pytest

from scripts import audit_r18_localization as audit
from scripts import verify_r18_localization as independent


def test_strict_relative_threshold_and_invalid_inputs():
    d = Decimal
    mu = list(map(d, [0, 1, 2]))
    assert independent.drops([d(0), d(1), d("1.999999999999")], mu) == set()
    assert independent.drops([d(0), d(1), d("1.99999999999899")], mu) == {1}
    with pytest.raises(ValueError, match="nonpositive"):
        independent.drops(mu, [d(0), d(1), d(1)])


@pytest.mark.parametrize("fault", ["duplicate", "missing", "phase", "projected_dp_right", "i_nb"])
def test_reject_corrupt_ledger(tmp_path, fault):
    row = dict(eos_id="t", center_index=1, phase="", projected_dp_right=0.125, i_nb=4)
    expected = {("t", 1): dict(phase="", projected_dp_right=0.125, i_nb=4)}
    path = tmp_path / "bad.csv"
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=row)
        writer.writeheader()
        if fault == "duplicate":
            writer.writerows([row, row])
        elif fault != "missing":
            writer.writerow({**row, fault: "0"})
    with pytest.raises(ValueError):
        independent.compare_ledger(path, expected)


def test_never_overwrite_or_accept_changed_pin(tmp_path):
    with pytest.raises(FileExistsError):
        audit.run(tmp_path)
    with pytest.raises(ValueError, match="cohort"):
        audit.check_pins([["fabricated"]])


def test_full_r18_replay(tmp_path):
    out = tmp_path / "run"
    summary = audit.run(out)
    assert summary["verification"]["status"] == "VERIFIED"
    assert summary["verification"]["triples"] == 109542
    assert summary["verification"]["projected_decreases"] == 0
    assert summary["r16_ledger_sha256"] == "a4947a82c069bc6eb23bca91f695323bdb08c5e6fef7abb5b3d05f845c308de1"
    events = independent.records(out / "events.csv")
    assert len(events) == 447
    assert len({e["eos_id"] for e in events}) == 234
    assert Counter(e["mechanism"] for e in events) == {
        "euler_sign_flip": 252, "also_in_parent_q3": 72, "smooth_bridge_quadrature": 123}
    assert Counter(e["source_row"] for e in events if e["region"] == "crust") == {
        "37": 18, "191": 234, "276": 18, "283": 18, "285": 18, "290": 18}
    assert sum(float(e["n_b_fm3"]) < 0.000223213 for e in events) == 18
    assert sum(e["phase"] == "" for e in events) == 287
    assert Counter(e["parent_geometry"] for e in events if e["region"] == "crust") == {
        "0|0|0": 162, "": 90, "2|2|3": 54, "2|2|2": 18}
    assert summary["distinct_crust_triples"] == 18
    assert summary["drops_at_least_pct"] == {1: 125, 5: 25, 10: 18}
    for e in events:
        assert bool(e["phase"]) == bool(e["compo_row_sha256"]) == (e["core"] == "RG_SLY4")
        if e["region"] == "crust":
            assert e["parent_phase"] and e["parent_i_t"] and e["parent_i_nb"]
            assert (float(e["parent_q3_change_pct"]) > 0) == (e["mechanism"] == "euler_sign_flip")
        else:
            assert not e["parent_phase"] and e["method"] == "maxwell"
    cases = json.loads((out / "bridge_replay.json").read_text())
    assert len(cases) == 39
    assert max(c["max_abs_gl16_split_error_mev"] for c in cases) < 1e-12
    assert max(c["max_abs_gl16_unsplit_error_mev"] for c in cases) > 0.007
    assert all(c["abs_closure_defect_split_fit"] < 1e-12 for c in cases)
    assert {k: sum(len(c["offsets_from_left"][k]) for c in cases)
            for k in cases[0]["offsets_from_left"]} == {
                "stored": 123, "unsplit": 123, "split_fit_only": 123,
                "split_primitive_only": 0, "split_both": 0}

    # Validate checked-in evidence as well as a fresh run. A different libm
    # can affect the last bits of the fitted spline and its residuals.
    archive = audit.ROOT / "data/r18_localization"
    baseline = json.loads((archive / "summary.json").read_text())
    for file, digest in baseline["artifacts_sha256"].items():
        assert sha256((archive / file).read_bytes()).hexdigest() == digest
    rebuilt = json.loads((out / "summary.json").read_text())
    for key in ("artifacts_sha256", "bridge_maxima"):
        rebuilt.pop(key)
        baseline.pop(key)
    assert rebuilt == baseline
    for file in ("events.csv", "tables.json"):
        assert (archive / file).read_bytes() == (out / file).read_bytes()
    frozen = json.loads((archive / "bridge_replay.json").read_text())
    for a, b in zip(cases, frozen, strict=True):
        assert a.keys() == b.keys()
        for k, value in b.items():
            if isinstance(value, float):
                assert a[k] == pytest.approx(value, rel=0, abs=2e-12)
            else:
                assert a[k] == value
