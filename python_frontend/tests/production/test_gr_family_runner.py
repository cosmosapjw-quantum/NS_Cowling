"""Resume, concurrency, stale-input and failure semantics of the GR driver."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest

from compose_cowling._run_io import digest, read_json
from scripts import run_gr_family as runner
from validation.reference.kernel_experiment import DOC


def test_all_experiments_once():
    plan = [name for name, _ in runner.plan(Path("."))]
    assert len(plan) == len(set(plan)) == 27
    assert set(plan[:-1]) == set(runner.audit.RAW)
    assert plan[-1] == "audit.json"


def test_stop_and_resume_real_calibration(tmp_path, monkeypatch):
    archive = DOC/"gr_family_20261229"
    calls = []

    def create():
        calls.append(1)
        return runner.shared.fit(tmp_path, "A")

    def stop():
        raise InterruptedError("fixture")

    monkeypatch.setattr(runner, "plan", lambda d: [("fit_A.json", create), ("next.json", stop)])
    with pytest.raises(InterruptedError):
        runner.run(tmp_path)
    p = tmp_path/"fit_A.json"
    assert read_json(p) == read_json(archive/p.name)
    assert not (tmp_path/"next.json").exists()
    before = p.stat()
    monkeypatch.setattr(runner, "plan", lambda d: [("fit_A.json", create),
                                                   ("next.json", lambda: dict(status="ok"))])
    runner.run(tmp_path)
    saved = {f.name: (f.stat().st_ino, digest(f)) for f in tmp_path.glob("*.json")}
    runner.run(tmp_path)
    assert saved == {f.name: (f.stat().st_ino, digest(f)) for f in tmp_path.glob("*.json")}
    assert calls == [1] and p.stat().st_ino == before.st_ino
    monkeypatch.setattr(runner, "identity", lambda: "changed")
    with pytest.raises(ArithmeticError, match="stale"):
        runner.run(tmp_path)


def test_concurrent_single_writer_and_corruption(tmp_path):
    called = []

    def run(_):
        def make():
            called.append(1)
            return dict(q=4)
        return runner.checkpoint(tmp_path/"data.json", "model", make)
    with ThreadPoolExecutor(2) as workers:
        assert sorted(workers.map(run, range(2))) == ["created", "reused"]
    assert len(called) == 1
    (tmp_path/"data.json").write_text('{"q":5}')
    with pytest.raises(ArithmeticError, match="stale"):
        run(None)


def test_invalid_json_and_crash_before_link(tmp_path, monkeypatch):
    path = tmp_path/"data.json"
    with pytest.raises(ValueError):
        runner.checkpoint(path, "one", lambda: dict(value=float("nan")))
    assert not path.exists()
    with monkeypatch.context() as patch:
        def stop(*args):
            raise InterruptedError
        patch.setattr(runner.os, "link", stop)
        with pytest.raises(InterruptedError):
            runner.checkpoint(path, "one", lambda: dict(value=1))
    assert not path.exists()
    assert runner.checkpoint(path, "one", lambda: dict(value=2)) == "created"
    assert read_json(path)["value"] == 2
